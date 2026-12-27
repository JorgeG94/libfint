"""Emit one energy class as a kernel over lanes of ket primitives.

The three levels are factor.py's, arranged for speed:

  level 1  the bra loop runs over single primitives and each step handles VL
           ket primitives at once.  The Boys function is one table lookup
           per lane, everything else is SIMD.
  level 2  t[j] in factor.py is a sum of (ket monomial) x (a combination of
           the S).  Many t share the same such product, so the PRODUCTS are
           what is contracted, not the t: 386 of them for (LL|LL) against
           1080 terms and 399 accumulators.  Weights ride on the ket
           monomials.
  level 3  once per contracted quartet: the t, the components, and the
           rotation to the lab frame, with common subexpressions shared
           across all of it.
"""

from fractions import Fraction

from .derive import KIND_NTYPES
from .emit import lname, wrap, coef_term, mono_expr
from .linear import normalise, share

VL = 4

# Classes with more contracted products than this contract by rows, below.
ROWS_FROM = 40
# The once-per-quartet arithmetic goes into procedures of its own above the
# first number of statements, this many statements each.
SPLIT_FROM, SPLIT_EVERY = 1500, 800


class Rows:
    """The contraction arranged as small dense matrix products.

    Contracting product (ket monomial k, combination u) over the lanes and
    then summing the lanes costs a horizontal add per product, and has to
    accumulate in memory.  But the u that go with a ket monomial come in a
    dozen distinct sets for (LL|LL), and with the u in the right order each
    set is one or two runs.  So the u are transposed once per block, u
    running fastest, and every run is an axpy per ket primitive, SIMD over
    u: no horizontal add, and a cost that follows the number of ket
    primitives and not of blocks.

    runs: (first row, padded length, [ket monomials], offset into v)
    """

    def __init__(self, prod, nu):
        sets = {}
        for k, u in prod:
            sets.setdefault(k, []).append(u)
        groups = {}
        for k in sorted(sets):
            groups.setdefault(tuple(sorted(sets[k])), []).append(k)
        self.groups = sorted(groups.items(), key=lambda g: (-len(g[0]), g[0]))
        member = {u: tuple(u in g for g, _ in self.groups) for u in range(nu)}
        blocks = {}
        for u in range(nu):
            blocks.setdefault(member[u], []).append(u)
        order = [blocks[m] for m in sorted(blocks, reverse=True)]
        best = self._cost(order)
        improved = True
        while improved:
            improved = False
            for i in range(len(order)):
                for j in range(len(order)):
                    if i == j:
                        continue
                    trial = order[:i] + order[i + 1:]
                    trial.insert(j, order[i])
                    c = self._cost(trial)
                    if c < best:
                        best, order, improved = c, trial, True
        self.row = {u: i for i, u in enumerate(u for b in order for u in b)}
        self.nrow = VL * ((nu + VL - 1) // VL)
        self.runs, self.where, off = [], {}, 0
        for g, ks in self.groups:
            for lo, hi in self._runs(sorted(self.row[u] for u in g)):
                m = VL * ((hi - lo) // VL + 1)
                lo = min(lo, self.nrow - m)
                self.runs.append((lo, m, ks, off))
                for u in g:
                    if lo <= self.row[u] <= hi:
                        for n, k in enumerate(ks):
                            self.where[(k, u)] = off + n * m + self.row[u] - lo
                off += m * len(ks)
        self.nv = off

    @staticmethod
    def _runs(rows):
        """Cover the rows by intervals; a gap is worth crossing when that
        adds no more than the one register a new run would cost."""
        out = [[rows[0], rows[0]]]
        for r in rows[1:]:
            lo, hi = out[-1]
            if (r - lo) // VL <= (hi - lo) // VL + 1:
                out[-1][1] = r
            else:
                out.append([r, r])
        return out

    def _cost(self, order):
        row = {u: i for i, u in enumerate(u for b in order for u in b)}
        c = 0
        for g, ks in self.groups:
            for lo, hi in self._runs(sorted(row[u] for u in g)):
                c += len(ks) * (2 * ((hi - lo) // VL + 1) + 1)
        return c


class Plan:
    """What a class computes, in the order it computes it."""

    def __init__(self, f):
        self.f = f
        # level 1: distinct (g, bra type) weights and (n, zq power) factors
        self.gk, self.bz, self.s_def = {}, {}, []
        for g, n, kz, tt in f.s_list:
            gi = self.gk.setdefault((g, tt), len(self.gk))
            bi = self.bz.setdefault((n, kz), len(self.bz))
            self.s_def.append((gi, bi))
        # level 2: every component as {(constant monomial): {product: coef}}
        ns = len(f.s_list)
        u_index, u_forms = {}, []
        self.kt = {}
        prod = {}
        comps = []
        for terms in f.assembly:
            comp = {}
            for scale, cm, r in terms:
                rterms, tt = f.r_list[r]
                by = {}
                for (km, s), c in rterms:
                    by.setdefault(km, {})[s] = c * scale
                for km, form in by.items():
                    lead, key = normalise(form)
                    if key not in u_index:
                        u_index[key] = len(u_forms)
                        u_forms.append(dict(key))
                    ki = self.kt.setdefault((km, tt), len(self.kt))
                    p = prod.setdefault((ki, u_index[key]), len(prod))
                    d = comp.setdefault(cm, {})
                    d[p] = d.get(p, 0) + lead
            comps.append(comp)
        # Ket monomials that go with the same combinations side by side, so
        # that a run's are consecutive; products in that order.
        with_u = {}
        for ki, ui in prod:
            with_u.setdefault(ki, set()).add(ui)
        kis = sorted(with_u, key=lambda ki: (-len(with_u[ki]), sorted(with_u[ki]), ki))
        new = {ki: i for i, ki in enumerate(kis)}
        self.kt = {key: new[ki] for key, ki in sorted(self.kt.items(), key=lambda t: new[t[1]])}
        prod = {(new[ki], ui): p for (ki, ui), p in prod.items()}
        order = sorted(prod, key=lambda k: (k[0], k[1]))
        renum = {prod[k]: i for i, k in enumerate(order)}
        self.prod = order
        self.rows = Rows(order, len(u_forms)) if len(order) > ROWS_FROM else None
        if self.rows:
            # products are named by where the runs leave them
            self.nv = self.rows.nv
            renum = {prod[k]: self.rows.where[k] for k in order}
        else:
            self.nv = len(order)
        self.u_made = share(u_forms, ns)
        self.u_forms = u_forms
        # level 3: inner sums, their products with the constants, components
        w_index, w_forms = {}, []
        cw = {}
        forms = []
        for comp in comps:
            form = {}
            for cm, d in sorted(comp.items()):
                d = {renum[p]: c for p, c in d.items() if c != 0}
                if not d:
                    continue
                lead, key = normalise(d)
                if key not in w_index:
                    w_index[key] = len(w_forms)
                    w_forms.append(dict(key))
                q = cw.setdefault((cm, w_index[key]), len(cw))
                form[q] = form.get(q, 0) + lead
            forms.append(form)
        self.w_made = share(w_forms, self.nv)
        self.w_forms = w_forms
        self.cw = list(cw)
        self.c_made = share(forms, len(self.cw))
        self.c_forms = forms


EXP_POLY = "((1.0_dp + r*EXP_C(1)) + t2*(EXP_C(2) + r*EXP_C(3))) &\n" + \
           "                 + (t2*t2)*((EXP_C(4) + r*EXP_C(5)) + t2*(EXP_C(6) + r*EXP_C(7)) &\n" + \
           "                 + (t2*t2)*((EXP_C(8) + r*EXP_C(9)) + t2*(EXP_C(10) + r*EXP_C(11))))"


def boys_top(a, L):
    """ft(1:VL) = F_L(tt(1:VL))."""
    a(f"            ! F_{L} from the table, one lane at a time; the rest downward.  A")
    a("            ! block beyond the table altogether is common, and is all SIMD.")
    dfact = 1
    for m in range(1, L + 1):
        dfact *= 2 * m - 1
    lead = "SQRT_PI_2" if dfact == 1 else f"{dfact}.0_dp*SQRT_PI_2"
    if L:
        far = ["x = 0.5_dp/tt(i)", f"ft(i) = {lead}*sqrt(2.0_dp*x)*" + "*".join(["x"] * L)]
    else:
        far = [f"ft(i) = {lead}/sqrt(tt(i))"]
    a("            if (minval(tt) >= BOYS_TMAX) then")
    a("               !$omp simd private(x)")
    a("               do i = 1, VL")
    for t in far:
        a(" " * 18 + t)
    a("               end do")
    a("            else")
    a("               do i = 1, VL")
    a("                  if (tt(i) < BOYS_TMAX) then")
    a("                     n = int(4.0_dp*tt(i))")
    a("                     x = 8.0_dp*tt(i) - real(2*n + 1, dp)")
    a("                     x2 = x*x")
    c = [f"boys_tab({j},n,{L})" for j in range(8)]
    a(f"                     ft(i) = {c[0]} + x*{c[1]} + x2*({c[2]} + x*{c[3]}) &")
    a(f"                           + (x2*x2)*({c[4]} + x*{c[5]} + x2*({c[6]} + x*{c[7]}))")
    a("                  else")
    for t in far:
        a(" " * 21 + t)
    a("                  end if")
    a("               end do")
    a("            end if")


def boys_down(a, L):
    """Inside a lane loop: f0..f(L) from ft(i) and tt(i), by the downward
    recursion, stable at every T."""
    if L:
        a("               ! exp(-T): 2**(-k) exp(r), |r| <= ln(2)/2.  Adding 2**52 rounds,")
        a("               ! and leaves k in the low bits; see cint_rotaxis_lanes.")
        a("               r = min(tt(i), 700.0_dp)")
        a("               kbits = transfer(TWO_52 + r*INV_LN2, 1_int64)")
        a("               ak = transfer(kbits, 1.0_dp) - TWO_52")
        a("               r = (ak*LN2_HI - r) + ak*LN2_LO")
        a("               t2 = r*r")
        a("               e = " + EXP_POLY)
        a("               e = e*transfer(ishft(1023_int64 - kbits, 52), 1.0_dp)")
        a("               t2 = 2.0_dp*tt(i)")
        for m in range(L, 0, -1):
            div = "" if m == 1 else f"*(1.0_dp/{2*m-1}.0_dp)"
            a(f"               f{m-1} = (t2*f{m} + e){div}")


def linear_terms(form, name):
    return [coef_term(c, name(v)) for v, c in sorted(form.items())]


def emit_kernel_lanes(f):
    d = f.d
    k = d.kinds
    L = d.L
    pl = Plan(f)
    name = "rotaxis_" + lname(k)
    NS, NP, NG = len(f.s_list), len(pl.prod), len(pl.gk)
    NKT, NCM, NCOMP = len(pl.kt), len(f.cm_list), len(f.components)
    NTTB, NTTK = f.ntt_bra, f.ntt_ket
    nu = NS + len(pl.u_made)
    nv = pl.nv + len(pl.w_made)
    nc = len(pl.cw) + len(pl.c_made)
    o = []
    a = o.append
    a(f"   ! ({k[0]}{k[1]}|{k[2]}{k[3]})  L={L}: {NS} bra accumulators, {NP} contracted products, "
      f"{NCOMP} components")
    a(f"   subroutine {name}(nbra, ncb, bp, kab, nkb, nck, nket, kp, emin, kcd, gc, cutoff, ow, &")
    a(f"                      res, any)")
    a("      integer,  intent(in)  :: nbra, ncb, nkb, nck, nket")
    a(f"      real(dp), intent(in)  :: bp(nbra, 5), kab(nbra, {NTTB}, ncb)")
    a(f"      real(dp), intent(in)  :: kp(VL, nkb, 6), emin(nkb), kcd(VL, nkb, {NTTK}, nck)")
    a("      real(dp), intent(in)  :: gc(3), cutoff, ow")
    a(f"      real(dp), intent(out) :: res({NCOMP}, ncb, nck)")
    a("      logical,  intent(out) :: any")
    a(f"      real(dp) :: gk({NG}, ncb, nbra), s(VL, {NS}, ncb), " +
      (f"v({pl.nv}, ncb, nck)" if pl.rows else f"v(VL, {NP}, ncb, nck)"))
    if pl.rows:
        a(f"      real(dp) :: ut({pl.rows.nrow}, VL)")
    a(f"      real(dp) :: kt(VL, {NKT}, nck), u(VL, {nu}), vs({nv}), cw({nc}), cm({NCM})")
    a(f"      real(dp) :: tt(VL), ft(VL), w(VL), m2a(VL), zq(VL), r2(VL), bz(VL, {len(pl.bz)})")
    a("      real(dp) :: p, ip, za, zb, x, x2, Rs, Rc, cy")
    fs = [f"f{m}" for m in range(L + 1)]
    a("      real(dp) :: e, r, t2, ak, " + ", ".join(fs) + "".join(f", wa{m}" for m in range(1, L + 1)))
    kz = max(b[1] for b in pl.bz)
    if kz >= 2:
        a("      real(dp) :: " + ", ".join(f"zq{m}" for m in range(2, kz + 1)))
    a("      real(dp) :: iq, yc, yd, ax")
    a("      integer  :: kb, bq, cc, ck, i, n" + (", kr" if pl.rows else ""))
    if L:
        a("      integer(int64) :: kbits")
    a("      logical  :: hit" + (", first" if pl.rows else ""))
    a("")
    a("      Rs = gc(1); Rc = gc(2); cy = gc(3)")
    a("      any = .false.")
    a("      do bq = 1, nbra")
    a("         p = bp(bq,1); ip = bp(bq,2); za = bp(bq,3); zb = bp(bq,4)")
    a("         do cc = 1, ncb")
    for (g, tt), gi in pl.gk.items():
        e = mono_expr(["ip", "za", "zb", "ea"], g)
        a(f"            gk({gi+1},cc,bq) = kab(bq,{tt+1},cc)" + (f"*{e}" if e else ""))
    a("         end do")
    a("      end do")
    if pl.rows:
        a("      first = .true.")
        a("      ut = 0.0_dp")
    else:
        a("      v = 0.0_dp")
    a("      do kb = 1, nkb")
    a("         hit = .false.")
    a("         s = 0.0_dp")
    a("         !$omp simd")
    a("         do i = 1, VL")
    a("            r2(i) = kp(i,kb,5)*kp(i,kb,5) + cy*cy")
    a("         end do")
    a("         do bq = 1, nbra")
    a("            if (bp(bq,5) + emin(kb) > cutoff) cycle")
    a("            hit = .true.")
    a("            p = bp(bq,1); za = bp(bq,3)")
    a("            !$omp simd private(x)")
    a("            do i = 1, VL")
    a("               x = 1.0_dp/(p + kp(i,kb,1) + p*kp(i,kb,1)*ow)")
    a("               zq(i) = za - kp(i,kb,6)")
    a("               m2a(i) = p*kp(i,kb,1)*x")
    a("               tt(i) = m2a(i)*(r2(i) + zq(i)*zq(i))")
    a("               m2a(i) = -2.0_dp*m2a(i)")
    a("               w(i) = sqrt(x)")
    a("            end do")
    boys_top(a, L)
    priv = ["f%d" % m for m in range(L + 1)] + ["wa%d" % m for m in range(1, L + 1)]
    if L:
        priv += ["e", "r", "t2", "ak", "kbits"]
    priv += [f"zq{m}" for m in range(2, kz + 1)]
    o.extend(wrap_list("            !$omp simd private(", priv, ")"))
    a("            do i = 1, VL")
    a(f"               f{L} = ft(i)")
    boys_down(a, L)
    for m in range(1, L + 1):
        prev = "w(i)" if m == 1 else f"wa{m-1}"
        a(f"               wa{m} = {prev}*m2a(i)")
    for m in range(2, kz + 1):
        prev = "zq(i)" if m == 2 else f"zq{m-1}"
        a(f"               zq{m} = {prev}*zq(i)")
    for (n, z), bi in pl.bz.items():
        wn = "w(i)" if n == 0 else f"wa{n}"
        zz = "" if z == 0 else ("*zq(i)" if z == 1 else f"*zq{z}")
        a(f"               bz(i,{bi+1}) = {wn}*f{n}{zz}")
    a("            end do")
    a("            do cc = 1, ncb")
    a("               !$omp simd")
    a("               do i = 1, VL")
    for si, (gi, bi) in enumerate(pl.s_def):
        a(f"                  s(i,{si+1},cc) = s(i,{si+1},cc) + gk({gi+1},cc,bq)*bz(i,{bi+1})")
    a("               end do")
    a("            end do")
    a("         end do")
    a("         if (.not. hit) cycle")
    a("         any = .true.")
    a("         do ck = 1, nck")
    a("            !$omp simd private(iq, yc, yd, ax)")
    a("            do i = 1, VL")
    a("               iq = kp(i,kb,2); yc = kp(i,kb,3); yd = kp(i,kb,4); ax = kp(i,kb,5)")
    for (km, tt), ki in pl.kt.items():
        e = mono_expr(["iq", "yc", "yd", "ax"], f.km_list[km])
        a(f"               kt(i,{ki+1},ck) = kcd(i,kb,{tt+1},ck)" + (f"*{e}" if e else ""))
    a("            end do")
    a("         end do")
    a("         do cc = 1, ncb")
    # the shared sums of S; an S used bare is copied by reference, not value
    sname = lambda v: f"s(i,{v+1},cc)" if v < NS else f"u(i,{v-NS+1})"
    ulines, uname = [], []
    nextu = len(pl.u_made)
    for var, form in pl.u_made:
        ulines.extend(wrap(sname(var), linear_terms(form, sname), indent=" " * 15))
    if pl.rows:
        # every combination in its row, then transposed
        base = nextu
        nextu += pl.rows.nrow
        for ui, form in enumerate(pl.u_forms):
            ulines.extend(wrap(f"u(i,{base+pl.rows.row[ui]+1})", linear_terms(form, sname),
                               indent=" " * 15))
    else:
        for form in pl.u_forms:
            if len(form) == 1 and next(iter(form.values())) == 1:
                uname.append(sname(next(iter(form))))
            else:
                nextu += 1
                uname.append(f"u(i,{nextu})")
                ulines.extend(wrap(uname[-1], linear_terms(form, sname), indent=" " * 15))
    if ulines:
        a("            !$omp simd")
        a("            do i = 1, VL")
        o.extend(ulines)
        a("            end do")
    if pl.rows:
        a("            !$omp simd")
        a(f"            do n = 1, {pl.rows.nrow}")
        for i_ in range(1, VL + 1):
            a(f"               ut(n,{i_}) = u({i_},{base}+n)" if base else
              f"               ut(n,{i_}) = u({i_},n)")
        a("            end do")
        a("            do ck = 1, nck")
        a("               do i = 1, min(VL, nket - VL*(kb - 1))")
        a("                  if (first .and. i == 1) then")
        emit_runs(a, pl.rows, True)
        a("                  else")
        emit_runs(a, pl.rows, False)
        a("                  end if")
        a("               end do")
        a("            end do")
        a("         end do")
        a("         first = .false.")
    else:
        a("            do ck = 1, nck")
        a("               !$omp simd")
        a("               do i = 1, VL")
        for pi, (ki, ui) in enumerate(pl.prod):
            a(f"                  v(i,{pi+1},cc,ck) = v(i,{pi+1},cc,ck) + kt(i,{ki+1},ck)*{uname[ui]}")
        a("               end do")
        a("            end do")
        a("         end do")
    a("      end do")
    a("      if (.not. any) return")
    for ci, cmv in enumerate(f.cm_list):
        e = mono_expr(["Rs", "Rc", "cy"], cmv)
        a(f"      cm({ci+1}) = {e if e else '1.0_dp'}")
    a("      do ck = 1, nck")
    a("         do cc = 1, ncb")
    if pl.rows:
        a(f"            vs(1:{pl.nv}) = v(1:{pl.nv},cc,ck)")
    else:
        emit_lane_sum(a, NP)
    vname = lambda v: f"vs({v+1})"
    cname = lambda v: f"cw({v+1})"
    asm = [wrap(vname(var), linear_terms(form, vname), indent="") for var, form in pl.w_made]
    for ci, (cmi, wi) in enumerate(pl.cw):
        terms = linear_terms(pl.w_forms[wi], vname)
        body = " + ".join(terms).replace("+ -", "- ")
        if any(f.cm_list[cmi]):
            simple = len(terms) == 1 and body[0] != "-"
            terms = [f"cm({cmi+1})*" + (body if simple else f"({body})")]
        asm.append(wrap(cname(ci), terms, indent=""))
    asm += [wrap(cname(var), linear_terms(form, cname), indent="") for var, form in pl.c_made]
    split = len(asm) + NCOMP > SPLIT_FROM
    rname = (lambda n: f"res({n})") if split else (lambda n: f"res({n},cc,ck)")
    asm += [wrap(rname(ci + 1), linear_terms(form, cname) or ["0.0_dp"], indent="")
            for ci, form in enumerate(pl.c_forms)]
    parts = []
    if split:
        for n in range(0, len(asm), SPLIT_EVERY):
            pn = f"{name}_{len(parts)+1}"
            parts.append((pn, asm[n:n + SPLIT_EVERY]))
            a(f"            call {pn}(cm, vs, cw, res(:,cc,ck))")
    else:
        o.extend(" " * 12 + ln for st in asm for ln in st)
    a("         end do")
    a("      end do")
    a(f"   end subroutine {name}")
    for pn, stmts in parts:
        a("")
        a(f"   ! level 3 of {name}, in pieces: the compiler's time grows faster than")
        a("   ! linearly with the length of one procedure")
        a(f"   subroutine {pn}(cm, vs, cw, res)")
        a(f"      real(dp), intent(in)    :: cm({NCM})")
        a(f"      real(dp), intent(inout) :: vs({nv}), cw({nc}), res({NCOMP})")
        o.extend(" " * 6 + ln for st in stmts for ln in st)
        a(f"   end subroutine {pn}")
    text = "\n".join(o).replace("u(VL, %d)" % nu, "u(VL, %d)" % max(nextu, 1))
    return text + "\n", pl


def emit_runs(a, rows, first):
    for lo, m, ks, off in rows.runs:
        ind = " " * 21
        k0, n = ks[0], len(ks)
        assert ks == list(range(k0, k0 + n))
        at = f"{off}+n" if n == 1 else f"{off}+{m}*(kr-1)+n"
        kt = f"kt(i,{k0+1},ck)" if n == 1 else f"kt(i,{k0}+kr,ck)"
        ut = f"ut({lo}+n,i)" if lo else "ut(n,i)"
        if n > 1:
            a(f"{ind}do kr = 1, {n}")
            ind += "   "
        a(f"{ind}!$omp simd")
        a(f"{ind}do n = 1, {m}")
        old = "" if first else f"v({at},cc,ck) + "
        a(f"{ind}   v({at},cc,ck) = {old}{kt}*{ut}")
        a(f"{ind}end do")
        if n > 1:
            a(" " * 21 + "end do")


def emit_lane_sum(a, np):
    a("            ! the lanes beyond nket carry zero weight, so a single ket")
    a("            ! primitive needs no sum")
    a("            if (nket == 1) then")
    a(f"               vs(1:{np}) = v(1,1:{np},cc,ck)")
    a("            else")
    a(f"               do n = 1, {np}")
    a("                  vs(n) = (v(1,n,cc,ck) + v(2,n,cc,ck)) + (v(3,n,cc,ck) + v(4,n,cc,ck))")
    a("               end do")
    a("            end if")


def wrap_list(head, names, tail):
    out, cur = [], head
    for i, n in enumerate(names):
        tok = n + (", " if i < len(names) - 1 else tail)
        if len(cur) + len(tok) > 96:
            out.append(cur.rstrip() + " &")
            cur = " " * (len(head) - len(head.lstrip())) + "!$omp    "
        cur += tok
    out.append(cur)
    return out
