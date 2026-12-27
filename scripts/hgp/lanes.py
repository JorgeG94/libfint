"""Emit one energy class of the HGP path as a kernel over lanes of ket
primitives.

The recurrences are recur.py's; what is different is how they are laid out:

  vertical    VL ket primitives side by side under one bra primitive, so
              every line of the recurrence is SIMD.  The direction that is
              stepped down is chosen to share intermediates, and the
              combination [e|f]^(m) - (rho/p) [e|f]^(m+1) is an intermediate
              of its own, since up to three lines want it.
  contraction the targets are a rectangle, every e by every f.  A type pair
              of an L shell takes only the rows (bra) or columns (ket) its
              own transfer reads.
  horizontal  the ket transfer runs once over all rows, whatever bra type or
              component they are; then the block is transposed and the bra
              transfer runs over all ket components.  Both are SIMD over the
              index that is only along for the ride.
"""

from rotaxis_mmd.lanes import boys_top, boys_down

from .cart import cart_components, cart_index
from .kinds import KIND_LMAX, KIND_NTYPE, KIND_RANK, kind_blocks, kind_ncomp

LANES = 4            # cint_rotaxis_lanes has the same number as VL
MAX_LINE = 110
VRR_CHUNK = 200      # lines of vertical recurrence per procedure
HRR_CHUNK = 16       # lines per SIMD loop of a transfer


def class_lanes(kinds):
    """(dd|dd) has one primitive per pair in practically every basis, and
    lanes that carry nothing only push its intermediates out of L1."""
    return 1 if "".join(kinds) == "dddd" else LANES


def pad(n):
    return LANES * ((n + LANES - 1) // LANES)


def _step(t, i, n):
    return tuple(t[j] - n if j == i else t[j] for j in range(3))


class Vertical:
    """The vertical recurrence as {node: [(coefficient symbol, node)]}, a
    node being (e, f, m) or, with a fourth element, the scaled difference
    ('bra' or 'ket') the lines two steps up share."""

    def __init__(self, targets, ket_first):
        self.ket_first = ket_first
        self.expr = {}
        self.order = []
        for e, f in targets:
            self.node((e, f, 0))
        self.cost = sum(len(x) for x in self.expr.values())

    def node(self, key):
        if key in self.expr:
            return key
        if len(key) == 4:
            e, f, m, side = key
            terms = [("", self.node((e, f, m))),
                     ("-r" + side, self.node((e, f, m + 1)))]
        else:
            terms = self._line(*key)
        self.expr[key] = terms
        self.order.append(key)
        return key

    def _line(self, e, f, m):
        if sum(e) + sum(f) == 0:
            return []
        bra = sum(f) == 0 or (sum(e) > 0 and not self.ket_first)
        up, other = (e, f) if bra else (f, e)
        side, P, W = ("bra", "PA", "WP") if bra else ("ket", "QC", "WQ")
        i = min((i for i in range(3) if up[i]),
                key=lambda i: ((up[i] > 1) + (other[i] > 0), up[i], other[i], i))

        def at(u, o, mm, *tag):
            return self.node(((u, o) if bra else (o, u)) + (mm,) + tag)

        u1 = _step(up, i, 1)
        terms = [(f"{P}{i}", at(u1, other, m)), (f"{W}{i}", at(u1, other, m + 1))]
        if up[i] > 1:
            terms.append((f"h{side}{up[i]-1}", at(_step(up, i, 2), other, m, side)))
        if other[i]:
            terms.append((f"hpq{other[i]}", at(u1, _step(other, i, 1), m + 1)))
        return terms


class Transfer:
    """One pair's horizontal recurrence: columns in, columns out."""

    def __init__(self, ka, kb, order):
        self.types = []         # (first l, last l, first column) per type pair
        self.lines = []         # (destination, source, direction, source)
        blocks = [(a, b) for b in kind_blocks(kb) for a in kind_blocks(ka)]
        blocks.sort(key=lambda x: x[0][1] + KIND_NTYPE[ka]*x[1][1])
        ncol, self.nx = 0, 0
        out = {}
        for (la, _, oa, _), (lb, _, ob, _) in blocks:
            self.types.append((la, la + lb, ncol))
            col = {}
            for l in range(la, la + lb + 1):
                for c in cart_components(l):
                    ncol += 1
                    col[c] = ncol
            memo = {}
            finals = {}
            for b in cart_components(lb, order):
                for a in cart_components(la, order):
                    finals[(a, b)] = 1 + oa + cart_index(*a, order=order) \
                        + kind_ncomp(ka)*(ob + cart_index(*b, order=order))

            def node(a, b):
                if (a, b) in memo:
                    return memo[(a, b)]
                if sum(b) == 0:
                    r = ("c", col[a])
                else:
                    i = next(i for i in range(3) if b[i])
                    b1 = _step(b, i, 1)
                    s1, s2 = node(_step(a, i, -1), b1), node(a, b1)
                    if (a, b) in finals:
                        r = ("g", finals[(a, b)])
                    else:
                        self.nx += 1
                        r = ("x", self.nx)
                    self.lines.append((r, s1, i, s2))
                memo[(a, b)] = r
                return r

            for (a, b), n in finals.items():
                r = node(a, b)
                if r != ("g", n):
                    self.lines.append((("g", n), r, None, None))
                out[n] = r
        self.ncol = ncol
        self.nout = len(out)
        # a pair with an s has nothing to transfer
        self.trivial = all(out[n] == ("c", n) for n in out)


class LanePlan:
    def __init__(self, kinds, order="lexicographic"):
        self.kinds = kinds
        self.order = order
        self.bra = Transfer(kinds[0], kinds[1], order)
        self.ket = Transfer(kinds[2], kinds[3], order)
        self.ecomp = [c for l in range(min(t[0] for t in self.bra.types),
                                       max(t[1] for t in self.bra.types) + 1)
                      for c in cart_components(l)]
        self.fcomp = [c for l in range(min(t[0] for t in self.ket.types),
                                       max(t[1] for t in self.ket.types) + 1)
                      for c in cart_components(l)]
        targets = [(e, f) for f in self.fcomp for e in self.ecomp]
        self.v = min((Vertical(targets, kf) for kf in (True, False)), key=lambda v: v.cost)
        # targets first, as the rectangle the contraction runs over
        self.slot = {(e, f, 0): i for i, (e, f) in enumerate(targets)}
        for k in self.v.order:
            self.slot.setdefault(k, len(self.slot))

    def rows(self, tr, comps):
        """(first row, first component, count) per type pair."""
        ls = [sum(c) for c in comps]
        return [(first, ls.index(lo), sum(lo <= l <= hi for l in ls))
                for lo, hi, first in tr.types]

    def summary(self):
        return (f"{''.join(self.kinds)}: vrr={len(self.v.order)} "
                f"carried={len(self.ecomp)}x{len(self.fcomp)} "
                f"hrr={len(self.ket.lines)}*{self.bra.ncol}+{len(self.bra.lines)}*{self.ket.nout} "
                f"comps={self.bra.nout*self.ket.nout}")


def emit_vertical(pl, name, sym):
    """The procedures of the vertical recurrence, over g and t."""
    lines = []
    for k in pl.v.order:
        terms = pl.v.expr[k]
        if not terms:
            continue
        lhs = f"         t(i,{pl.slot[k]+1}) = "
        cur, first = lhs, True
        for c, dep in terms:
            t = f"t(i,{pl.slot[dep]+1})"
            minus = c.startswith("-")
            c = c.lstrip("-")
            piece = f"g(i,{sym[c]+1})*{t}" if c else t
            piece = ("" if first else " - " if minus else " + ") + piece
            if len(cur) + len(piece) > MAX_LINE:
                lines_ = cur + " &\n" + " " * 18
                cur = lines_ + piece.lstrip() if "\n" not in cur else cur + piece
            else:
                cur += piece
            first = False
        lines.append(cur)
    out, calls = [], []
    for n in range(0, len(lines), VRR_CHUNK):
        sub = f"{name}_v{len(calls)+1}"
        calls.append(sub)
        out += ["", f"   subroutine {sub}(g, t)",
                f"      real(dp), intent(in)    :: g(VL, {len(sym)})",
                f"      real(dp), intent(inout) :: t(VL, {len(pl.slot)})",
                "      integer :: i",
                "      !$omp simd",
                "      do i = 1, VL"]
        out += lines[n:n + VRR_CHUNK]
        out += ["      end do", f"   end subroutine {sub}"]
    return calls, out


def emit_transfer(tr, sub, what):
    o = ["", f"   ! {what}: columns c to columns g, along vector r",
         f"   subroutine {sub}(n, r, c, g)",
         "      integer,  intent(in)  :: n",
         f"      real(dp), intent(in)  :: r(3), c(n, {tr.ncol})",
         f"      real(dp), intent(out) :: g(n, {tr.nout})",
         *([f"      real(dp) :: x(n, {tr.nx})"] if tr.nx else []),
         "      real(dp) :: r1, r2, r3",
         "      integer  :: i, j",
         "      r1 = r(1); r2 = r(2); r3 = r(3)"]
    ref = lambda s: f"{s[0]}(i,{s[1]})"
    for n in range(0, len(tr.lines), HRR_CHUNK):
        o += [f"      do j = 0, n - 1, {LANES}", "         !$omp simd",
              f"         do i = j + 1, j + {LANES}"]
        for d, s1, i, s2 in tr.lines[n:n + HRR_CHUNK]:
            o.append(f"            {ref(d)} = {ref(s1)}" + (f" + r{i+1}*{ref(s2)}" if s2 else ""))
        o += ["         end do", "      end do"]
    o.append(f"   end subroutine {sub}")
    return o


def emit_kernel(pl):
    k = pl.kinds
    L = sum(KIND_LMAX[x] for x in k)
    name = "hgp_" + "".join(k)
    ntb, ntk = len(pl.bra.types), len(pl.ket.types)
    NE, NF = len(pl.ecomp), len(pl.fcomp)
    NR, NQ = pl.bra.ncol, pl.ket.ncol
    LDR, LDC = pad(NR), pad(pl.ket.nout)
    vl = class_lanes(k)
    # the symbols the vertical recurrence uses, as columns of g
    used = {c.lstrip("-") for x in pl.v.expr.values() for c, _ in x} - {""}
    sym = {c: i for i, c in enumerate(sorted(used))}
    calls, vert = emit_vertical(pl, name, sym)
    base = [(m, pl.slot[((0, 0, 0), (0, 0, 0), m)]) for m in range(L + 1)
            if ((0, 0, 0), (0, 0, 0), m) in pl.slot]
    g = lambda c: f"g(i,{sym[c]+1})"
    o = []
    a = o.append
    a(f"   ! ({k[0]}{k[1]}|{k[2]}{k[3]})  {pl.summary()}")
    a(f"   subroutine {name}(nbra, ncb, bp, kab, nkb, nck, kp, emin, kcd, ab, cd, cutoff, ow, sph, &")
    a("                       res, any)")
    a("      integer,  intent(in)  :: nbra, ncb, nkb, nck")
    a(f"      real(dp), intent(in)  :: bp(nbra, 6), kab(nbra, {ntb}, ncb)")
    a(f"      real(dp), intent(in)  :: kp(VL, nkb, 8), emin(nkb), kcd(VL, nkb, {ntk}, nck)")
    a("      real(dp), intent(in)  :: ab(3), cd(3), cutoff, ow")
    a("      logical,  intent(in)  :: sph")
    a(f"      real(dp), intent(out) :: res({LDC*pl.bra.nout}, ncb, nck)")
    a("      logical,  intent(out) :: any")
    a(f"      real(dp) :: g(VL, {max(1, len(sym))}), t({vl*len(pl.slot)}), cb({vl*NR}, {NF}, ncb)")
    a(f"      real(dp) :: c({LDR}, {NQ}, ncb, nck), gk({LDR}, {pl.ket.nout}), w({LDC*NR})")
    a("      real(dp) :: tt(VL), ft(VL), b(VL), rt(VL)")
    a("      real(dp) :: p, x, x2, y, q0, q1, q2")
    a("      real(dp) :: e, r, t2, ak, " + ", ".join(f"f{m}" for m in range(L + 1)))
    a("      integer  :: kb, bq, cc, ck, i, n, m, ldc")
    if L:
        a("      integer(int64) :: kbits")
    a("      logical  :: hit")
    a("")
    a("      any = .false.")
    a("      do kb = 1, nkb")
    a("         hit = .false.")
    a("         do bq = 1, nbra")
    a("            if (bp(bq,6) + emin(kb) > cutoff) cycle")
    a("            p = bp(bq,1)")
    a("            !$omp simd private(x, y, q0, q1, q2)")
    a("            do i = 1, VL")
    a("               x = 1.0_dp/(p + kp(i,kb,1) + p*kp(i,kb,1)*ow)")
    for d in range(3):
        a(f"               q{d} = bp(bq,{3+d}) - kp(i,kb,{6+d})")
    a("               y = kp(i,kb,1)*x")
    a("               tt(i) = p*y*(q0*q0 + q1*q1 + q2*q2)")
    for d in range(3):
        if f"PA{d}" in sym:
            a(f"               {g(f'PA{d}')} = bp(bq,{3+d})")
        if f"WP{d}" in sym:
            a(f"               {g(f'WP{d}')} = -y*q{d}")
    if "rbra" in sym:
        a(f"               {g('rbra')} = y")
    for n in range(1, 9):
        if f"hbra{n}" in sym:
            a(f"               {g(f'hbra{n}')} = " + (f"{n}.0_dp*" if n > 1 else "") + "bp(bq,2)")
    a("               y = p*x")
    for d in range(3):
        if f"QC{d}" in sym:
            a(f"               {g(f'QC{d}')} = kp(i,kb,{3+d})")
        if f"WQ{d}" in sym:
            a(f"               {g(f'WQ{d}')} = y*q{d}")
    if "rket" in sym:
        a(f"               {g('rket')} = y")
    for n in range(1, 9):
        if f"hket{n}" in sym:
            a(f"               {g(f'hket{n}')} = " + (f"{n}.0_dp*" if n > 1 else "") + "kp(i,kb,2)")
    for n in range(1, 9):
        if f"hpq{n}" in sym:
            a(f"               {g(f'hpq{n}')} = {n*0.5}_dp*x")
    a("               rt(i) = sqrt(x)")
    a("            end do")
    boys_top(a, L)
    priv = [f"f{m}" for m in range(L + 1)] + (["e", "r", "t2", "ak", "kbits"] if L else [])
    a("            !$omp simd private(" + ", ".join(priv) + ")")
    a("            do i = 1, VL")
    a(f"               f{L} = ft(i)")
    boys_down(a, L)
    for m, s in base:
        a(f"               t({vl*s}+i) = rt(i)*f{m}")
    a("            end do")
    for sub in calls:
        a(f"            call {sub}(g, t)")
    a("            do cc = 1, ncb")
    for tb, (row, e0, n) in enumerate(pl.rows(pl.bra, pl.ecomp)):
        a(f"               x = kab(bq,{tb+1},cc)")
        for first in (True, False):
            a("               if (.not. hit) then" if first else "               else")
            a(f"                  do m = 1, {NF}")
            a("                     !$omp simd")
            a(f"                     do n = 1, {vl*n}")
            lhs = f"cb({vl*row}+n,m,cc)"
            a(f"                        {lhs} = " + ("" if first else f"{lhs} + ") +
              f"x*t({vl*e0}+{vl*NE}*(m-1)+n)")
            a("                     end do")
            a("                  end do")
        a("               end if")
    a("            end do")
    a("            hit = .true.")
    a("         end do")
    a("         if (.not. hit) cycle")
    a("         do ck = 1, nck")
    a("            do cc = 1, ncb")
    for tk, (col, f0, n) in enumerate(pl.rows(pl.ket, pl.fcomp)):
        for i in range(1, vl + 1):
            a(f"               b({i}) = kcd({i},kb,{tk+1},ck)")
        for first in (True, False):
            a("               if (.not. any) then" if first else "               else")
            a(f"                  do m = 1, {n}")
            a("                     !$omp simd")
            a(f"                     do n = 1, {NR}")
            lhs = f"c(n,{col}+m,cc,ck)"
            head = f"                        {lhs} = " + ("" if first else f"{lhs} + ")
            tms = [f"b({i})*cb({vl}*n-{vl-i},{f0}+m,cc)" for i in range(1, vl + 1)]
            if vl == 1:
                a(head + f"b(1)*cb(n,{f0}+m,cc)")
            else:
                a(head + " + ".join(tms[:2]) + " &")
                a("                              + " + " + ".join(tms[2:]))
            a("                     end do")
            a("                  end do")
        a("               end if")
    a("            end do")
    a("         end do")
    a("         any = .true.")
    a("      end do")
    a("      if (.not. any) return")
    a("")
    a("      ! once per contracted quartet")
    if LDR > NR:
        a(f"      c({NR+1}:,:,:,:) = 0.0_dp")
    ncl, nd = kind_ncomp(k[2]), kind_ncomp(k[3])
    na, nb = kind_ncomp(k[0]), kind_ncomp(k[1])
    a("      do ck = 1, nck")
    a("         do cc = 1, ncb")
    blk = "c(:,:,cc,ck)" if pl.ket.trivial else "gk"
    if not pl.ket.trivial:
        a(f"            call {name}_k({LDR}, cd, c(:,:,cc,ck), gk)")
    n3 = [ncl, nd]
    if "d" in k[2:]:
        a(f"            n = {ncl*nd}")
        a("            if (sph) then")
        if k[2] == "d":
            a(f"               call d_to_sph({blk}, {LDR}, {nd})")
            n3[0] = 5
        if k[3] == "d":
            a(f"               call d_to_sph({blk}, {LDR*n3[0]}, 1)")
            n3[1] = 5
        a(f"               n = {n3[0]*n3[1]}")
        a("            end if")
        a(f"            ldc = {LANES}*((n + {LANES-1})/{LANES})")
    else:
        a(f"            n = {ncl*nd}; ldc = {LDC}")
    dst = "res(:,cc,ck)" if pl.bra.trivial else "w"
    a(f"            call flip({blk}, {LDR}, {NR}, n, ldc, {dst})")
    if not pl.bra.trivial:
        a(f"            call {name}_b(ldc, ab, w, res(:,cc,ck))")
    if "d" in k[:2]:
        a("            if (sph) then")
        if k[0] == "d":
            a(f"               call d_to_sph(res(:,cc,ck), ldc, {nb})")
        if k[1] == "d":
            a(f"               call d_to_sph(res(:,cc,ck), ldc*{5 if k[0] == 'd' else na}, 1)")
        a("            end if")
    a("         end do")
    a("      end do")
    a(f"   end subroutine {name}")
    o += vert
    if not pl.ket.trivial:
        o += emit_transfer(pl.ket, name + "_k", "the ket transfer")
    if not pl.bra.trivial:
        o += emit_transfer(pl.bra, name + "_b", "the bra transfer")
    return "\n".join(o)


def emit_class_file(pl):
    name = "hgp_" + "".join(pl.kinds)
    vl = class_lanes(pl.kinds)
    use = "int64, BOYS_TMAX, boys_tab, SQRT_PI_2, INV_LN2, LN2_HI, LN2_LO, TWO_52, EXP_C"
    o = ["! GENERATED by scripts/hgp -- do not edit.",
         f"! {pl.summary()}",
         f"module {name}_m",
         "   use cint_const, only: dp",
         "   use cint_rotaxis_lanes, only: " + ("VL, " if vl == LANES else "") + "&",
         "      " + use,
         "   use cint_hgp_steps, only: d_to_sph, flip",
         "   implicit none",
         "   private",
         f"   public :: {name}"]
    if vl != LANES:
        o.append(f"   integer, parameter :: VL = {vl}")
    o += ["contains", emit_kernel(pl), f"end module {name}_m"]
    return "\n".join(o) + "\n"
