"""The two-electron gradient of a shell quartet, contracted with its density,
on all four centres in one pass.

With G(ab,cd) the quartet's block of the two-particle density, what is wanted
is sum G d(ab|cd)/dR for R = A, B, C, D.  Because the density is there from
the start, everything that depends on one pair only is applied to IT, once,
instead of to the integrals:

  transfer   (r-A)^a (r-B)^b is a polynomial in r-A whose coefficients depend
             on A-B alone, so a pair's index (a b) of G becomes an index e
             over monomials (r-A)^e, once per contracted quartet.  The same
             is done to what d/dB lowers, sum_b b_i G(a, b-1_i).
  bra        under one bra primitive the monomials become Hermite Gaussians
             on P: h(t,f).  This is where the contraction coefficients enter.
  integrals  v(t,f) = (t| f), a Hermite Gaussian on P against the monomial
             (r-C)^f on the ket primitive:
                v(t, 0)       = R(t)
                v(t, f + 1_j) = QC_j v(t,f) + (f_j v(t,f-1_j) - v(t+1_j,f))/2q
  gradient   with E = sum h v and T_i = sum h(t,f) v(t+1_i,f), the derivative
             with respect to P,
                d/dB_i =  b/p T_i + 2ab/p (A-B)_i E + sum y_i(t,f) v(t,f)
                d/dD_i = -d/q T_i + 2cd/q (C-D)_i E
                         + sum h(t,f) [d/q f_i v(t,f-1_i)] - (what d/dD lowers)
                d/dA = T - d/dB,   d/dC = -T - d/dD
             with y_i(t) = 2b (t_i+1) h(t+1_i) - (what d/dB lowers).

B and D are the centres differentiated because the canonical order gives them
the lower angular momentum, so there is less to lower, and nothing for an s.

The kernels depend on the bra through its total angular momentum only.
Components are in libcint's order.
"""

import re

from hgp.cart import cart_components, cart_index
from hgp.kinds import KIND_LMAX, KIND_NTYPE, kind_blocks, kind_ncomp

LANES = 4            # VL of cint_rotaxis_lanes
CHUNK = 160          # lines per SIMD loop
MAX_LINE = 110


def inc(t, i, n=1):
    return tuple(t[j] + n if j == i else t[j] for j in range(3))


def upto(l):
    return [c for x in range(l + 1) for c in cart_components(x)]


class Pair:
    """The columns a pair's index becomes, and how to get them.

    main[tp] = {e: column}, low[tp] = {(i, e): column}, tp a type pair."""

    def __init__(self, ka, kb):
        self.kinds = (ka, kb)
        self.L = KIND_LMAX[ka] + KIND_LMAX[kb]
        self.ncomp = kind_ncomp(ka)*kind_ncomp(kb)
        self.main, self.low = [], []
        self.lines = []        # (destination, [(factor, direction or None, source)])
        self.nx = 0
        blocks = sorted(((a, b) for b in kind_blocks(kb) for a in kind_blocks(ka)),
                        key=lambda x: x[0][1] + KIND_NTYPE[ka]*x[1][1])
        ncol = 0
        for (la, _, _, _), (lb, _, _, _) in blocks:
            m = {}
            for l in range(la, la + lb + 1):
                for e in cart_components(l):
                    ncol += 1
                    m[e] = ncol
            self.main.append(m)
        self.nmain = ncol
        for (la, _, _, _), (lb, _, _, _) in blocks:
            m = {}
            for i in range(3 if lb else 0):
                for l in range(la, la + lb):
                    for e in cart_components(l):
                        ncol += 1
                        m[(i, e)] = ncol
            self.low.append(m)
        self.ncol = ncol
        for tp, ((la, _, oa, _), (lb, _, ob, _)) in enumerate(blocks):
            g = {(a, b): 1 + oa + cart_index(*a) + kind_ncomp(ka)*(ob + cart_index(*b))
                 for a in cart_components(la) for b in cart_components(lb)}
            self._reduce({k: [(1, None, ("g", n))] for k, n in g.items()}, self.main[tp])
            for i in range(3 if lb else 0):
                self._reduce({(a, inc(b, i, -1)): [(b[i], None, ("g", n))]
                              for (a, b), n in g.items() if b[i]},
                             {e: c for (j, e), c in self.low[tp].items() if j == i})

    def _reduce(self, level, cols):
        """Polynomials in (r-A)^a (r-B)^b to ones in (r-A)^e, a power of r-B
        at a time: r-B = (r-A) + (A-B)."""
        while any(sum(b) for _, b in level):
            nxt = {}
            for (a, b), terms in level.items():
                if sum(b) == 0:
                    nxt.setdefault((a, b), []).extend(terms)
                    continue
                if len(terms) == 1 and terms[0][1] is None:
                    f, _, s = terms[0]
                else:
                    self.nx += 1
                    f, s = 1, ("x", self.nx)
                    self.lines.append((s, terms))
                i = next(i for i in range(3) if b[i])
                b1 = inc(b, i, -1)
                nxt.setdefault((inc(a, i), b1), []).append((f, None, s))
                nxt.setdefault((a, b1), []).append((f, i, s))
            level = nxt
        for (a, _), terms in level.items():
            self.lines.append((("c", cols[a]), terms))


def wrap(head, pieces):
    """head followed by pieces, which carry their own operators."""
    out, cur = [], head
    for p in pieces:
        if len(cur) + len(p) > MAX_LINE:
            out.append(cur + " &")
            cur = " "*18 + p
        else:
            cur += p
    out.append(cur)
    return "\n".join(out)


def simd_chunks(lines, indent, head):
    o = []
    for n in range(0, len(lines), CHUNK):
        o += [indent + "!$omp simd", indent + head]
        o += [indent + "   " + s for s in lines[n:n + CHUNK]]
        o.append(indent + "end do")
    return o


def emit_transfer(p):
    """g(n, components) to c(n, columns), rows only along for the ride."""
    name = "to_mono_" + "".join(p.kinds)
    o = ["", f"   subroutine {name}(n, r, g, c)",
         "      integer,  intent(in)  :: n",
         f"      real(dp), intent(in)  :: r(3), g(n, {p.ncomp})",
         f"      real(dp), intent(out) :: c(n, {p.ncol})"]
    if p.nx:
        o.append(f"      real(dp) :: x({LANES}, {p.nx})")
    o += ["      real(dp) :: r1, r2, r3", "      integer  :: i, j",
          "      r1 = r(1); r2 = r(2); r3 = r(3)",
          f"      do j = 0, n - 1, {LANES}"]
    ref = lambda s: f"{s[0]}(i,{s[1]})" if s[0] == "x" else f"{s[0]}(i+j,{s[1]})"
    lines = []
    for d, terms in p.lines:
        ps = [("" if k == 0 else " + ") + (f"{f}.0_dp*" if f > 1 else "")
              + (f"r{i+1}*" if i is not None else "") + ref(s)
              for k, (f, i, s) in enumerate(terms)]
        lines.append(wrap(f"{ref(d)} = ", ps))
    o += simd_chunks(lines, "         ", f"do i = 1, {LANES}")
    o += ["      end do", f"   end subroutine {name}"]
    return o


def hermite_lines(src, tmp):
    """Lines that take a polynomial, src = {e: expression}, to its Hermite
    coefficients {t: expression}, a direction at a time.  The coefficient of
    Hermite t in the n-th power of x - A is ex<n><t>."""
    lines, cur = [], dict(src)
    count = [0]
    for i in (2, 1, 0):
        new = {}
        for e in cur:
            for t in range(e[i] + 1):
                new.setdefault(tuple(t if j == i else e[j] for j in range(3)), []).append(e)
        out = {}
        for t in sorted(new, key=lambda t: (sum(t), t)):
            es = sorted(new[t])
            ps = []
            for e in es:
                c = "" if e[i] == 0 else f"e{'xyz'[i]}{e[i]}{t[i]}*"
                ps.append(("" if not ps else " + ") + c + cur[e])
            if ps[0].find("*") < 0 and len(ps) == 1:
                out[t] = cur[es[0]]
                continue
            count[0] += 1
            out[t] = f"{tmp}{count[0]}"
            lines.append((out[t], ps))
        cur = out
    return lines, cur


def emit_bra(p):
    """Under VL bra primitives: monomials to Hermite Gaussians on P, for
    every ket column; and y."""
    k = "".join(p.kinds)
    L = p.L
    ts, t1 = upto(L), upto(L - 1)
    nt, n1 = len(ts), max(1, len(t1))
    haslow = any(p.low)
    o = ["", f"   subroutine bra_{k}(ld, nk, nmain, ncb, g, w, bb, h, y)",
         "      integer,  intent(in)  :: ld, nk, nmain, ncb",
         f"      real(dp), intent(in)  :: g(ld, {p.ncol}, ncb), w(VL, {len(p.main)}, ncb), bb(VL, 8)",
         f"      real(dp), intent(out) :: h(VL, {nt}, nk), y(VL, {n1}, 3, nmain)"]
    def folded(cols, name, keep):
        """name(i, n) = sum over types and contractions of w g."""
        ls1, ls2 = [], []
        for n, e in enumerate(keep):
            ps = [f"w(i,{tp+1},CC)*g(j,{c[e]},CC)" for tp, c in enumerate(cols) if e in c]
            ls1.append(wrap(f"{name}(i,{n+1}) = ", [(" + " if q else "") + s.replace("CC", "1")
                                                    for q, s in enumerate(ps)]))
            ls2.append(wrap(f"{name}(i,{n+1}) = {name}(i,{n+1})", [" + " + s.replace("CC", "cc") for s in ps]))
        return ls1, ls2

    main = sorted({e for m in p.main for e in m}, key=ts.index)
    low = sorted({e for m in p.low for e in m}, key=lambda x: (x[0], ts.index(x[1])))
    ncoef = {(n, t) for n in range(1, L + 1) for t in range(n + 1)}
    dec = [f"e{d}{n}{t}" for d in "xyz" for n, t in sorted(ncoef)]
    if dec:
        o.append(f"      real(dp) :: c(VL, {len(main)}), e(VL, {len(dec)})" + (f", z(VL, {len(low)})" if low else ""))
        eslot = {s: n + 1 for n, s in enumerate(dec)}
        o.append("      real(dp) :: hp, pa")
    o.append("      integer  :: i, j, cc")
    if L:
        o += ["      !$omp simd private(hp, pa)", "      do i = 1, VL", "         hp = bb(i,2)"]
        for q, d in enumerate("xyz"):
            o.append(f"         pa = bb(i,{3+q})")
            for n in range(1, L + 1):
                for t in range(n + 1):
                    prev = lambda nn, tt: ("1.0_dp" if nn == 0 else f"e(i,{eslot[f'e{d}{nn}{tt}']})") \
                        if 0 <= tt <= nn else None
                    ps = []
                    if prev(n - 1, t - 1):
                        ps.append("hp" if n == 1 else "hp*" + prev(n - 1, t - 1))
                    if prev(n - 1, t):
                        ps.append("pa" if n == 1 else "pa*" + prev(n - 1, t))
                    if prev(n - 1, t + 1):
                        ps.append((f"{t+1}.0_dp*" if t else "") + prev(n - 1, t + 1))
                    o.append(f"         e(i,{eslot[f'e{d}{n}{t}']}) = " + " + ".join(ps))
        o.append("      end do")
    sub = lambda s: re.sub(r"\be([xyz])(\d)(\d)\b", lambda m: f"e(i,{eslot[m.group(0)]})", s)

    def fold(cols, name, keep):
        f1, f2 = folded(cols, name, keep)
        o.append("         !$omp simd")
        o.append("         do i = 1, VL")
        o.extend("            " + s for s in f1)
        o.append("         end do")
        o.append("         do cc = 2, ncb")
        o.append("            !$omp simd")
        o.append("            do i = 1, VL")
        o.extend("               " + s for s in f2)
        o.append("            end do")
        o.append("         end do")

    if L == 0:
        o += ["      do j = 1, nk", "         !$omp simd", "         do i = 1, VL",
              "            h(i,1,j) = w(i,1,1)*g(j,1,1)", "         end do",
              "         do cc = 2, ncb", "            !$omp simd", "            do i = 1, VL",
              "               h(i,1,j) = h(i,1,j) + w(i,1,cc)*g(j,1,cc)", "            end do",
              "         end do", "      end do", "      y(:,:,:,:) = 0.0_dp",
              f"   end subroutine bra_{k}"]
        return o

    # h
    lines, res = hermite_lines({e: f"c(i,{n+1})" for n, e in enumerate(main)}, "s")
    ns = len(lines)
    lowlines, lowres = [], {}
    for i in range(3 if haslow else 0):
        src = {e: f"z(i,{n+1})" for n, (q, e) in enumerate(low) if q == i}
        ll, r = hermite_lines(src, f"q{i}_")
        lowlines += ll
        lowres[i] = r
    names = [f"s{n+1}" for n in range(ns)] + [d for d, _ in lowlines]
    if names:
        o.insert(o.index("      integer  :: i, j, cc"),
                 wrap("      real(dp) :: ", [("" if n == 0 else ", ") + s for n, s in enumerate(names)]))
    o.append("      do j = 1, nk")
    fold(p.main, "c", main)
    priv = names[:ns]
    o.append("         !$omp simd" + (" private(" + omp_list(priv) + ")" if priv else ""))
    o.append("         do i = 1, VL")
    for d, ps in lines:
        o.append("            " + sub(wrap(f"{d} = ", ps)))
    for n, t in enumerate(ts):
        o.append(f"            h(i,{n+1},j) = {res[t]}" if t in res else f"            h(i,{n+1},j) = 0.0_dp")
    o += ["         end do", "      end do"]
    # y
    o.append("      do j = 1, nmain")
    if haslow:
        fold(p.low, "z", low)
    priv = names[ns:]
    o.append("         !$omp simd" + (" private(" + omp_list(priv) + ")" if priv else ""))
    o.append("         do i = 1, VL")
    for d, ps in lowlines:
        o.append("            " + sub(wrap(f"{d} = ", ps)))
    for i in range(3):
        for n, t in enumerate(t1):
            f = t[i] + 1
            s = f"y(i,{n+1},{i+1},j) = " + (f"{f}.0_dp*" if f > 1 else "") + f"bb(i,7)*h(i,{ts.index(inc(t, i))+1},j)"
            if haslow and t in lowres[i]:
                s += f" - {lowres[i][t]}"
            o.append("            " + s)
    o += ["         end do", "      end do", f"   end subroutine bra_{k}"]
    return o


def omp_list(names):
    out, cur = "", 0
    for n, s in enumerate(names):
        if cur + len(s) > 80:
            out += "&\n         !$omp& "
            cur = 0
        out += s + (", " if n < len(names) - 1 else "")
        cur += len(s) + 2
    return out


class Inner:
    """v(t,f) and the sums over it, for a bra of angular momentum lb."""

    def __init__(self, lb, pair):
        self.lb, self.pair = lb, pair
        self.ts, self.t1 = upto(lb), upto(lb - 1)
        self.slot, self.expr = {}, []
        main = sorted({f for m in pair.main for f in m}, key=upto(pair.L).index)
        for f in main:
            for t in upto(lb + 1):
                self.v(t, f)
        for m in pair.low:
            for _, f in m:
                for t in self.ts:
                    self.v(t, f)

    def r(self, t, m):
        key = ("r", t, m)
        if key in self.slot:
            return self.slot[key]
        if sum(t) == 0:
            terms = None
        else:
            i = min((i for i in range(3) if t[i]), key=lambda i: (t[i] > 1, t[i], i))
            t1 = inc(t, i, -1)
            terms = [(1, f"x{i+1}", self.r(t1, m + 1))]
            if t1[i]:
                terms.append((t1[i], None, self.r(inc(t1, i, -1), m + 1)))
        self.slot[key] = len(self.slot) + 1
        self.expr.append((self.slot[key], key, terms))
        return self.slot[key]

    def v(self, t, f):
        if sum(f) == 0:
            return self.r(t, 0)
        key = ("v", t, f)
        if key in self.slot:
            return self.slot[key]
        i = min((i for i in range(3) if f[i]), key=lambda i: (f[i] > 1, f[i], i))
        f1 = inc(f, i, -1)
        a = self.v(t, f1)
        b = self.v(inc(t, i), f1)
        terms = [(1, f"kp(i,{3+i},kb)", a), (-1, "kp(i,2,kb)", b)]
        if f1[i]:
            terms.append((f1[i], "kp(i,2,kb)", self.v(t, inc(f1, i, -1))))
        self.slot[key] = len(self.slot) + 1
        self.expr.append((self.slot[key], key, terms))
        return self.slot[key]

    def sums(self, tp):
        """{accumulator: [(coefficient, density element, v slot)]}, in an
        order that walks h once."""
        p, main, low = self.pair, self.pair.main[tp], self.pair.low[tp]
        out = []
        for f, c in main.items():
            for n, t in enumerate(self.ts):
                h = f"h(i,{n+1},{c})"
                for i in range(3):
                    out.append((f"t{i+1}", 1, h, self.v(inc(t, i), f)))
                out.append(("e", 1, h, self.v(t, f)))
                for i in range(3):
                    if f[i]:
                        out.append((f"g{i+1}", f[i], h, self.v(t, inc(f, i, -1))))
            for n, t in enumerate(self.t1):
                for i in range(3):
                    out.append((f"y{i+1}", 1, f"y(i,{n+1},{i+1},{c})", self.v(t, f)))
        for (i, f), c in low.items():
            for n, t in enumerate(self.ts):
                out.append((f"l{i+1}", 1, f"h(i,{n+1},{c})", self.v(t, f)))
        return out


def emit_inner(lb, pair, boys_top, boys_down):
    k = "".join(pair.kinds)
    q = Inner(lb, pair)
    L = lb + pair.L + 1
    name = f"grad4_{lb}{k}"
    nt, n1, ntk = len(q.ts), max(1, len(q.t1)), len(pair.main)
    body, subs, calls = [], [], []

    # the integrals
    lines, base = [], {}
    for n, key, terms in q.expr:
        if terms is None:
            base[key[2]] = n
            continue
        ps = []
        for f, s, d in terms:
            f, neg = abs(f), f < 0
            ps.append((" - " if neg else " + " if ps else "") + (f"{f}.0_dp*" if f > 1 else "")
                      + (s + "*" if s else "") + f"v(i,{d})")
        lines.append(wrap(f"v(i,{n}) = ", ps))
    nv = len(q.slot)
    for n in range(0, len(lines), CHUNK):
        chunk = lines[n:n + CHUNK]
        sname = f"{name}_v{len(calls)+1}"
        calls.append(f"call {sname}(kp(:,:,kb), xp, v)")
        uses_x = any("x1*" in s or "x2*" in s or "x3*" in s for s in chunk)
        subs += ["", f"   subroutine {sname}(kp, xp, v)",
                 "      real(dp), intent(in)    :: kp(VL, 10), xp(VL, 3)",
                 f"      real(dp), intent(inout) :: v(VL, {nv})",
                 "      real(dp) :: x1, x2, x3", "      integer  :: i",
                 "      !$omp simd private(x1, x2, x3)", "      do i = 1, VL",
                 "         x1 = xp(i,1); x2 = xp(i,2); x3 = xp(i,3)"]
        subs += ["         " + s.replace(",kb)", ")") for s in chunk]
        subs += ["      end do", f"   end subroutine {sname}"]

    # the sums
    ACC = [a + str(i) for a in "tygl" for i in (1, 2, 3)] + ["e"]
    dots = []
    for tp in range(ntk):
        items = q.sums(tp)
        used = [a for a in ACC if any(x[0] == a for x in items)]
        pend, ls = {}, []
        def flush(a):
            ls.append(wrap(f"{a} = {a} + (", [(" + " if n else "") + s for n, s in enumerate(pend.pop(a))]
                           + [")"]))
        for a, f, h, v in items:
            pend.setdefault(a, []).append((f"{f}.0_dp*" if f > 1 else "") + f"{h}*v(i,{v})")
            if len(pend[a]) == 4:
                flush(a)
        for a in list(pend):
            flush(a)
        cs = []
        for n in range(0, len(ls), CHUNK):
            chunk = ls[n:n + CHUNK]
            us = [a for a in used if any(s.startswith(a + " =") for s in chunk)]
            sname = f"{name}_s{tp+1}{'abcdefghijklmnopqrstuvwxyz'[n//CHUNK]}" if n//CHUNK < 26 \
                else f"{name}_s{tp+1}z{n//CHUNK}"
            cs.append(f"call {sname}(h, y, v, s)")
            subs += ["", f"   subroutine {sname}(h, y, v, s)",
                     f"      real(dp), intent(in)    :: h(VL, {nt}, {pair.ncol}), y(VL, {n1}, 3, {pair.nmain})",
                     f"      real(dp), intent(in)    :: v(VL, {nv})",
                     "      real(dp), intent(inout) :: s(VL, 13)",
                     "      real(dp) :: " + ", ".join(us), "      integer  :: i",
                     "      !$omp simd private(" + ", ".join(us) + ")", "      do i = 1, VL"]
            subs += [f"         {a} = 0.0_dp" for a in us]
            subs += ["         " + s for s in chunk]
            subs += [f"         s(i,{ACC.index(a)+1}) = s(i,{ACC.index(a)+1}) + {a}" for a in us]
            subs += ["      end do", f"   end subroutine {sname}"]
        dots.append((cs, used))

    o = []
    a = o.append
    a("")
    a(f"   ! (L={lb}|{pair.kinds[0]}{pair.kinds[1]}): {nv} intermediates, "
      f"{sum(len(q.sums(tp)) for tp in range(ntk))} products")
    a(f"   subroutine {name}(nkb, bb, emin, h, y, kp, ke, kw, ow, cutoff, acc)")
    a("      integer,  intent(in)    :: nkb")
    a(f"      real(dp), intent(in)    :: bb(VL, 8), emin, h(VL, {nt}, {pair.ncol}), y(VL, {n1}, 3, {pair.nmain})")
    a(f"      real(dp), intent(in)    :: kp(VL, 10, nkb), ke(nkb), kw(VL, {ntk}, nkb), ow, cutoff")
    a("      real(dp), intent(inout) :: acc(VL, 17)")
    a(f"      real(dp) :: v(VL, {nv}), xp(VL, 3), al(VL), tt(VL), ft(VL), rt(VL), s(VL, 13)")
    a("      real(dp) :: x, x2, w, t, e, r, t2, ak, " + ", ".join(f"f{m}" for m in range(L + 1)))
    a("      integer  :: kb, i, n")
    a("      integer(int64) :: kbits")
    a("")
    a("      do kb = 1, nkb")
    a("            if (emin + ke(kb) > cutoff) cycle")
    a("            !$omp simd private(x)")
    a("            do i = 1, VL")
    a("               ! ow = 1/omega**2, or 0 for the full Coulomb operator")
    a("               x = 1.0_dp/(bb(i,1) + kp(i,1,kb) + bb(i,1)*kp(i,1,kb)*ow)")
    a("               al(i) = bb(i,1)*kp(i,1,kb)*x")
    for d in range(3):
        a(f"               xp(i,{d+1}) = bb(i,{3+d}) - kp(i,{6+d},kb)")
    a("               tt(i) = al(i)*(xp(i,1)*xp(i,1) + xp(i,2)*xp(i,2) + xp(i,3)*xp(i,3))")
    a("               rt(i) = sqrt(x)")
    a("            end do")
    boys_top(a, L)
    priv = ["w"] + [f"f{m}" for m in range(L + 1)] + ["e", "r", "t2", "ak", "kbits"]
    a("            !$omp simd private(" + ", ".join(priv) + ")")
    a("            do i = 1, VL")
    a(f"               f{L} = ft(i)")
    boys_down(a, L)
    a("               w = rt(i)")
    for m in range(L + 1):
        if m:
            a("               w = -2.0_dp*al(i)*w")
        if m in base:
            a(f"               v(i,{base[m]}) = w*f{m}")
    a("            end do")
    for c in calls:
        a("            " + c)
    for tp, (cs, used) in enumerate(dots):
        a("            s = 0.0_dp")
        for c in cs:
            a("            " + c)
        s = lambda n: f"s(i,{ACC.index(n)+1})"
        a("            !$omp simd private(w, t)")
        a("            do i = 1, VL")
        a(f"               w = kw(i,{tp+1},kb)")
        a(f"               t = w*{s('e')}")
        a("               acc(i,16) = acc(i,16) + bb(i,8)*t")
        a("               acc(i,17) = acc(i,17) + kp(i,10,kb)*t")
        for i in (1, 2, 3):
            a(f"               t = w*{s(f't{i}')}")
            a(f"               acc(i,{i}) = acc(i,{i}) + t")
            a(f"               acc(i,{i+3}) = acc(i,{i+3}) + bb(i,6)*t")
            a(f"               acc(i,{i+6}) = acc(i,{i+6}) + kp(i,9,kb)*t")
            if f"y{i}" in used:
                a(f"               acc(i,{i+9}) = acc(i,{i+9}) + w*{s(f'y{i}')}")
            dd = []
            if f"g{i}" in used:
                dd.append(f"kp(i,9,kb)*{s(f'g{i}')}")
            if f"l{i}" in used:
                dd.append(("- " if dd else "-") + s(f"l{i}"))
            if dd:
                a(f"               acc(i,{i+12}) = acc(i,{i+12}) + w*({' '.join(dd)})")
        a("            end do")
    a("      end do")
    a(f"   end subroutine {name}")
    return o + subs
