"""Evaluate the recurrence graph numerically and compare against an
independent McMurchie-Davidson reference.  Catches an algebra error in the
recurrences before any of it reaches Fortran."""

import math
import random

from .cart import cart_components
from .kinds import kind_blocks
from .lanes import LanePlan


def boys(m, t):
    if t < 1.0e-14:
        return 1.0 / (2 * m + 1)
    if t < 25.0:
        term = 1.0 / (2 * m + 1)
        s = term
        k = 1
        while True:
            term *= (2 * t) / (2 * m + 2 * k + 1)
            s += term
            if term < 1e-18 * s:
                break
            k += 1
        return math.exp(-t) * s
    # downward from the asymptotic F_0
    f = 0.5 * math.sqrt(math.pi / t) * math.erf(math.sqrt(t))
    e = math.exp(-t)
    for i in range(1, m + 1):
        f = ((2 * i - 1) * f - e) / (2 * t)
    return f


def evaluate(g, order, geom):
    a, A, b, B, c, C, d, D, L = geom
    p, q = a + b, c + d
    P = [(a * A[i] + b * B[i]) / p for i in range(3)]
    Q = [(c * C[i] + d * D[i]) / q for i in range(3)]
    pq = p + q
    rho = p * q / pq
    W = [(p * P[i] + q * Q[i]) / pq for i in range(3)]
    sym = {}
    for i in range(3):
        sym[f'PA{i}'] = P[i] - A[i]
        sym[f'WP{i}'] = W[i] - P[i]
        sym[f'QC{i}'] = Q[i] - C[i]
        sym[f'WQ{i}'] = W[i] - Q[i]
        sym[f'AB{i}'] = A[i] - B[i]
        sym[f'CD{i}'] = C[i] - D[i]
    sym['oo2p'] = 0.5 / p
    sym['oo2q'] = 0.5 / q
    sym['oo2pq'] = 0.5 / pq
    sym['rp'] = rho / p
    sym['rq'] = rho / q
    rab2 = sum((A[i] - B[i]) ** 2 for i in range(3))
    rcd2 = sum((C[i] - D[i]) ** 2 for i in range(3))
    t = rho * sum((P[i] - Q[i]) ** 2 for i in range(3))
    pref = (2.0 * math.pi ** 2.5 / (p * q * math.sqrt(pq))
            * math.exp(-a * b / p * rab2) * math.exp(-c * d / q * rcd2))
    val = {}
    for k in order:
        e = g.expr.get(k)
        if k[0] == 'c':
            # A contracted vertical result, ('c', e, f, buf) -- NOT a base.
            # It carries no expression because the kernel reads it out of the
            # contracted buffer; with one primitive per shell the contraction
            # is the identity, so it is just the m = 0 vertical value.  k[3]
            # is the buffer index here, not a Boys order, and treating it as
            # one silently returns boys(0, t) for every component of a class
            # -- which agrees with the reference at (ss|ss) and nowhere else.
            val[k] = val[('v', k[1], k[2], 0)]
        elif e is None:
            val[k] = pref * boys(k[3], t)          # a base ('v', 0, 0, m)
        else:
            acc = 0.0
            for coef, syms, dep in e:
                x = float(coef)
                for s in syms:
                    x *= sym[s]
                acc += x * val[dep]
            val[k] = acc
    return val


# ---- the reference: McMurchie-Davidson in the lab frame -----------------

def e_coef(i, j, tt, xpa, xpb, half, kab, cache):
    key = (i, j, tt)
    if key in cache:
        return cache[key]
    if tt < 0 or tt > i + j:
        v = 0.0
    elif i == 0 and j == 0:
        v = kab
    elif i > 0:
        v = (half * e_coef(i - 1, j, tt - 1, xpa, xpb, half, kab, cache)
             + xpa * e_coef(i - 1, j, tt, xpa, xpb, half, kab, cache)
             + (tt + 1) * e_coef(i - 1, j, tt + 1, xpa, xpb, half, kab, cache))
    else:
        v = (half * e_coef(i, j - 1, tt - 1, xpa, xpb, half, kab, cache)
             + xpb * e_coef(i, j - 1, tt, xpa, xpb, half, kab, cache)
             + (tt + 1) * e_coef(i, j - 1, tt + 1, xpa, xpb, half, kab, cache))
    cache[key] = v
    return v


def r_int(n, t, u, v, alpha, R, cache):
    key = (n, t, u, v)
    if key in cache:
        return cache[key]
    if t == u == v == 0:
        val = (-2.0 * alpha) ** n * boys(n, alpha * sum(x * x for x in R))
    elif t > 0:
        val = R[0] * r_int(n + 1, t - 1, u, v, alpha, R, cache)
        if t > 1:
            val += (t - 1) * r_int(n + 1, t - 2, u, v, alpha, R, cache)
    elif u > 0:
        val = R[1] * r_int(n + 1, t, u - 1, v, alpha, R, cache)
        if u > 1:
            val += (u - 1) * r_int(n + 1, t, u - 2, v, alpha, R, cache)
    else:
        val = R[2] * r_int(n + 1, t, u, v - 1, alpha, R, cache)
        if v > 1:
            val += (v - 1) * r_int(n + 1, t, u, v - 2, alpha, R, cache)
    cache[key] = val
    return val


def reference(ca, cb, cc, cd, geom):
    a, A, b, B, c, C, d, D, _ = geom
    p, q = a + b, c + d
    P = [(a * A[i] + b * B[i]) / p for i in range(3)]
    Q = [(c * C[i] + d * D[i]) / q for i in range(3)]
    alpha = p * q / (p + q)
    R = [P[i] - Q[i] for i in range(3)]
    eb, ek, rc = [], [], {}
    for i in range(3):
        cb_ = {}
        kab = math.exp(-a * b / p * (A[i] - B[i]) ** 2)
        eb.append([e_coef(ca[i], cb[i], t, P[i] - A[i], P[i] - B[i],
                          0.5 / p, kab, cb_) for t in range(ca[i] + cb[i] + 1)])
        ck_ = {}
        kcd = math.exp(-c * d / q * (C[i] - D[i]) ** 2)
        ek.append([e_coef(cc[i], cd[i], t, Q[i] - C[i], Q[i] - D[i],
                          0.5 / q, kcd, ck_) for t in range(cc[i] + cd[i] + 1)])
    total = 0.0
    for t1, x1 in enumerate(eb[0]):
        for u1, y1 in enumerate(eb[1]):
            for v1, z1 in enumerate(eb[2]):
                for t2, x2 in enumerate(ek[0]):
                    for u2, y2 in enumerate(ek[1]):
                        for v2, z2 in enumerate(ek[2]):
                            sgn = (-1.0) ** (t2 + u2 + v2)
                            total += (x1 * y1 * z1 * x2 * y2 * z2 * sgn
                                      * r_int(0, t1 + t2, u1 + u2, v1 + v2,
                                              alpha, R, rc))
    return total * 2.0 * math.pi ** 2.5 / (p * q * math.sqrt(p + q))


def evaluate_plan(pl, geom):
    """The components of a LanePlan at one primitive per shell and unit
    weights: exactly the steps lanes.py emits, in the order it emits them."""
    a, A, b, B, c, C, d, D, _ = geom
    p, q = a + b, c + d
    P = [(a * A[i] + b * B[i]) / p for i in range(3)]
    Q = [(c * C[i] + d * D[i]) / q for i in range(3)]
    pq = p + q
    rho = p * q / pq
    sym = {"": 1.0, "rbra": rho / p, "rket": rho / q}
    for i in range(3):
        sym[f'PA{i}'] = P[i] - A[i]
        sym[f'WP{i}'] = -q / pq * (P[i] - Q[i])
        sym[f'QC{i}'] = Q[i] - C[i]
        sym[f'WQ{i}'] = p / pq * (P[i] - Q[i])
    for n in range(1, 9):
        sym[f'hbra{n}'], sym[f'hket{n}'], sym[f'hpq{n}'] = 0.5 * n / p, 0.5 * n / q, 0.5 * n / pq
    t = rho * sum((P[i] - Q[i]) ** 2 for i in range(3))
    pref = (2.0 * math.pi ** 2.5 / (p * q * math.sqrt(pq))
            * math.exp(-a * b / p * sum((A[i] - B[i]) ** 2 for i in range(3)))
            * math.exp(-c * d / q * sum((C[i] - D[i]) ** 2 for i in range(3))))
    v = {}
    for k in pl.v.order:
        terms = pl.v.expr[k]
        v[k] = sum((-1.0 if co[:1] == "-" else 1.0) * sym[co.lstrip("-")] * v[dep]
                   for co, dep in terms) if terms else pref * boys(k[2], t)

    def transfer(tr, col, r):
        val = {("c", n): x for n, x in col.items()}
        for dst, s1, i, s2 in tr.lines:
            val[dst] = val[s1] + (r[i] * val[s2] if s2 else 0.0)
        return {n: val[("c" if tr.trivial else "g", n)] for n in range(1, tr.nout + 1)}

    rows = [(row + n + 1, pl.ecomp[e0 + n]) for row, e0, m in pl.rows(pl.bra, pl.ecomp)
            for n in range(m)]
    cols = [(col + n + 1, pl.fcomp[f0 + n]) for col, f0, m in pl.rows(pl.ket, pl.fcomp)
            for n in range(m)]
    half = {r: transfer(pl.ket, {c_: v[(e, f, 0)] for c_, f in cols},
                        [C[i] - D[i] for i in range(3)]) for r, e in rows}
    out = {}
    for n in range(1, pl.ket.nout + 1):
        for m, x in transfer(pl.bra, {r: half[r][n] for r, _ in rows},
                             [A[i] - B[i] for i in range(3)]).items():
            out[(m, n)] = x
    return out


def pair_components(ka, kb):
    """Exponents of a pair's components in output order, a fastest."""
    ca = [c for l, _, _, _ in kind_blocks(ka) for c in cart_components(l)]
    cb = [c for l, _, _, _ in kind_blocks(kb) for c in cart_components(l)]
    return [(x, y) for y in cb for x in ca]


def check(classes, seed=7):
    rng = random.Random(seed)
    worst, ncmp = 0.0, 0
    for cls in classes:
        pl = LanePlan(cls)
        bra, ket = pair_components(*cls[:2]), pair_components(*cls[2:])
        for _ in range(2):
            geom = (rng.uniform(0.3, 3.0), [rng.uniform(-1.5, 1.5) for _ in range(3)],
                    rng.uniform(0.3, 3.0), [rng.uniform(-1.5, 1.5) for _ in range(3)],
                    rng.uniform(0.3, 3.0), [rng.uniform(-1.5, 1.5) for _ in range(3)],
                    rng.uniform(0.3, 3.0), [rng.uniform(-1.5, 1.5) for _ in range(3)],
                    None)
            val = evaluate_plan(pl, geom)
            scale = max(abs(x) for x in val.values())
            for (m, n), x in val.items():
                ref = reference(*bra[m - 1], *ket[n - 1], geom)
                worst = max(worst, abs(x - ref) / max(scale, 1e-30))
                ncmp += 1
        print(f"  ({cls[0]}{cls[1]}|{cls[2]}{cls[3]})  worst so far {worst:.2e}  ({ncmp} values)")
    return worst


def evaluate_grad(g, order, geom, a_exp, la, lb, lc, ld):
    """Evaluate a gradient graph.  The two contracted sets are the single
    primitive quartet's vertical values, plain and times 2a -- which is
    what the contraction does when there is one primitive."""
    from .recur import vrr_targets
    vord = g.order([g.vrr(ce, cf, 0) for ce, cf in vrr_targets(la + 1, lb, lc, ld)])
    val = evaluate(g, vord, geom)
    a, A, b, B, c, C, d, D, _ = geom
    p, q = a + b, c + d
    P = [(a * A[i] + b * B[i]) / p for i in range(3)]
    Q = [(c * C[i] + d * D[i]) / q for i in range(3)]
    sym = {}
    for i in range(3):
        sym[f'AB{i}'] = A[i] - B[i]
        sym[f'CD{i}'] = C[i] - D[i]
    for k in order:
        if k in val:
            continue
        if k[0] == 'c':
            val[k] = val[('v', k[1], k[2], 0)] * (2.0 * a_exp if k[3] == 1 else 1.0)
            continue
        acc = 0.0
        for coef, syms, dep in g.expr[k]:
            x = float(coef)
            for s in syms:
                x *= sym[s]
            acc += x * val[dep]
        val[k] = acc
    return val


def check_grad(classes, seed=17):
    """d/dA from the gradient graph against a finite difference of the
    McMurchie-Davidson reference."""
    import random
    from .recur import grad_build
    rng = random.Random(seed)
    worst, ncmp = 0.0, 0
    h = 1e-6
    for cls in classes:
        la, lb, lc, ld = cls
        g, targets = grad_build(*cls)
        order = g.order([k for _, k in targets])
        ea = rng.uniform(0.4, 1.8)
        B = [rng.uniform(-1.4, 1.4) for _ in range(3)]
        Cc = [rng.uniform(-1.4, 1.4) for _ in range(3)]
        Dd = [rng.uniform(-1.4, 1.4) for _ in range(3)]
        eb, ec, ed = rng.uniform(.4, 2.), rng.uniform(.4, 2.), rng.uniform(.4, 2.)
        A0 = [0.1, -0.2, 0.3]
        def gm(A):
            return (ea, list(A), eb, B, ec, Cc, ed, Dd, sum(cls) + 1)
        val = evaluate_grad(g, order, gm(A0), ea, la, lb, lc, ld)
        scale = max(abs(val[k]) for _, k in targets)
        for (ca, cb, cc, cd, axis), k in targets:
            i = "xyz".index(axis)
            Ap = list(A0); Ap[i] += h
            Am = list(A0); Am[i] -= h
            fd = (reference(ca, cb, cc, cd, gm(Ap))
                  - reference(ca, cb, cc, cd, gm(Am))) / (2 * h)
            rel = abs(val[k] - fd) / max(scale, 1e-30)
            worst = max(worst, rel)
            ncmp += 1
        print(f"  {cls}  worst so far {worst:.2e}  ({ncmp} values)")
    return worst


# ---- CI entry point ----------------------------------------------------

ENERGY_CLASSES = ["ssss", "psss", "ppss", "pppp", "dsss", "dspp", "dpps", "ddpp",
                  "ddds", "dddd", "Lsss", "LpLs", "LLLL", "dLps", "dLLs"]
GRAD_CLASSES = [(0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 1),
                (2, 0, 1, 0), (2, 1, 1, 1)]

# The energy path is exact algebra against exact algebra, so it holds to
# rounding.  The gradient path is compared with a central finite difference,
# which is limited by the step rather than by the recurrence.
ENERGY_TOL = 1e-11
GRAD_TOL = 1e-7


def main():
    print("HGP energy recurrences vs McMurchie-Davidson:")
    we = check(ENERGY_CLASSES)
    print("HGP gradient recurrences vs central finite difference:")
    wg = check_grad(GRAD_CLASSES)
    print()
    ok = True
    for name, worst, tol in (("energy", we, ENERGY_TOL), ("gradient", wg, GRAD_TOL)):
        verdict = "ok" if worst <= tol else "FAIL"
        if worst > tol:
            ok = False
        print(f"{name:9s} worst relative {worst:.2e}  tolerance {tol:.0e}  {verdict}")
    return 0 if ok else 1


if __name__ == "__main__":
    import sys as _sys
    _sys.exit(main())
