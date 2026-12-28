# Obara–Saika with the Head-Gordon–Pople split

A third route to the four-centre Coulomb integrals, beside Rys quadrature
and the rotated-axis McMurchie–Davidson kernels. It is the path for any
quartet with a d shell, where the rotated-axis factorisation stops paying.

Like the rotated-axis kernels, none of this is written by hand.
`scripts/hgp/` carries the recurrences, emits one Fortran module per class
into `src/hgp/`, and — before any Fortran exists —
`scripts/hgp/check_numeric.py` evaluates exactly the steps the emitter
writes out and compares them against an independent McMurchie–Davidson
reference. That check agrees to 3e-15 over 5040 values, (dd|dd) included.

## 1. The two recurrences

Write a primitive quartet with exponents a, b on the bra and c, d on the
ket, p = a + b, q = c + d, P and Q the Gaussian product centres,
rho = pq/(p+q), and W = (pP + qQ)/(p+q).

**Vertical (Obara–Saika).** Build integrals with every unit of angular
momentum on A and C, denoted [e0|f0], from the auxiliary series
[00|00]^(m) = pref · F_m(T), T = rho|P−Q|²:

    [(e+1_i)0|f0]^(m) = (P−A)_i [e0|f0]^(m) + (W−P)_i [e0|f0]^(m+1)
                      + (e_i/2p) ( [(e−1_i)0|f0]^(m) − (rho/p)[(e−1_i)0|f0]^(m+1) )
                      + (f_i/2(p+q)) [e0|(f−1_i)0]^(m+1)

and the mirror form incrementing f with (Q−C), (W−Q), 1/2q and rho/q.

**Horizontal (Head-Gordon–Pople).** Move momentum onto B and D:

    (a(b+1_i)|cd) = ((a+1_i)b|cd) + (A−B)_i (ab|cd)
    (ab|c(d+1_i)) = (ab|(c+1_i)d) + (C−D)_i (ab|cd)

## 2. Why the split is the point

The horizontal recurrence contains no exponent. It therefore commutes with
the contraction, and HGP runs it *after*: the vertical recurrence and the
contraction happen per primitive quartet, the transfers once per contracted
quartet. What crosses the contraction is only the [e0|f0] set, which is far
smaller than the final component count once momentum is spread over four
centres.

That number is the one that decided this. The rotated-axis attempt at d
carried a ket accumulator per distinct polynomial and reached 4351 of them
for (dd|dd), expanded into 96k terms; the table lookups that produced were
what lost to Rys.

| class | rotated-axis carried | HGP carries | components |
|---|---|---|---|
| pppp | 143 | 81 | 81 |
| LdLd | 1384 | 256 | 576 |
| ppdd | 1050 | 279 | 324 |
| dddd | 4351 | 961 | 1296 |

## 3. Nothing is expanded

The generator emits the recurrence, not its solution. Each intermediate is
a node computed once from earlier nodes, so common subexpressions are
shared by construction and the emitted code is straight-line arithmetic
whose length is the node count: 2498 vertical and 158 transfer lines for
(dd|dd), against the 96k expanded terms the other approach produced for
the same class.

Three choices in `scripts/hgp/lanes.py` keep the vertical part short:

* **The direction stepped down** is the one that shares most: an axis with
  exponent 1 and nothing on the other side needs two terms, where one with
  exponent 2 needs four and one shared with the other pair five.
* **Ket first or bra first**, whichever is cheaper for the class. Building
  up the ket last-in-first-out saves a quarter of (dd|LL) and costs a
  little on (dd|ds).
* **[e|f]^(m) − (rho/p) [e|f]^(m+1) is a node of its own**, since up to
  three lines want the same one.

(dd|dd) goes from 8122 terms to 6755, (dd|LL) from 2200 to about 1470.

## 3b. Everything is SIMD over something

* **Vertical:** four ket primitives side by side under one bra primitive.
  The Boys function is one table lookup per lane and a SIMD downward
  recursion, shared with the rotated-axis kernels. (dd|dd) is the exception
  and runs one lane: its pairs have a single primitive in practically every
  basis, and empty lanes only push the intermediates out of the L1 cache.
* **Transfers:** the ket transfer does the same thing to every [e0| row, so
  the rows are the SIMD index, those of both coefficient types of an L
  shell and all in one pass. Then the block is transposed, once, and the
  bra transfer runs over all ket components. Written out component by
  component these were 6254 scalar lines of (dd|dd) and most of its time.
* **Cartesian to spherical:** the same, folded in between: the ket's d
  shells are transformed before the bra transfer, which then has less to do.

The vertical lines are split over procedures of 200 each, because an
optimiser's cost per procedure grows faster than its length. The 55 files
are 1.6 MB and compile in under a minute on four cores.

## 4. Shell kinds

A slot is a kind — s, p, L or d — exactly as in the rotated-axis
generator, an L shell being one four-component slot carrying s and p on
shared exponents with a coefficient column for each. The vertical
recurrence is shared across an L shell's two angular momenta, and only the
transfers and the contraction weights differ per coefficient type, so an
(LL|LL) class runs one vertical recurrence, contracts the rows and columns
each type pair needs, and transfers them all together.

Classes are canonical with the **higher** kind first in each pair, since
that is the direction the transfers run. This is the reverse of the
rotated-axis convention, where the kinds ascend.

## 5. Contraction, and why it is staged

The contraction coefficients multiply in at the contraction rather than
riding in the primitive weight, which is what lets one vertical recurrence
serve every contraction column and every coefficient type. But *how* they
multiply in decides whether the path is usable at all on a generally
contracted basis.

Done flat — touching every (bra column, ket column) pair at every primitive
quartet — the accumulation costs the product of the two contraction counts
per quartet. On cc-pVDZ carbon, whose s shell is 9 primitives into 3
contractions and whose p shell is 4 into 2, an (ss|ss) means 81
accumulations of the whole target vector at each of 6561 primitive
quartets. It is invisible on a segmented basis, where both counts are one.

Staged, it is a sum instead of a product: sum the bra columns into a buffer
inside the primitive loop, then fold the ket columns in once per ket
primitive.

    inside the bra loop:   cb(ef, bcol)       += c_i c_j (bcol) · [e0|f0]
    once per ket primitive: c(ef, bcol, kcol) += c_k c_l (kcol) · cb(ef, bcol)

This is what libcint's `cint_prim_to_ctr` staging does, and it is the
single change that took this path from losing to winning on a generally
contracted basis. The geometric part — 2π^{5/2} exp(−μR_AB²) exp(−νR_CD²)
/ (p q √(p+q)) — rides in the pair tables and is shared throughout.

## 6. Numerics

The Boys function is the rotated-axis kernels' table (`ROT_AXIS_MMD.md`
§7): the highest order from a polynomial, the rest by downward recursion.

## 7. The driver

It is written to cost less than a light kernel, which is a few hundred
nanoseconds: no allocation, no libm call per primitive pair (exp is a SIMD
polynomial), no division per output element, and the normalisation folded
into the pair weights. `cint_pair_lanes` has the parts the rotated-axis
driver shares.

## 7a. The attenuated operator

`erf(omega r)/r`, `env(PTR_RANGE_OMEGA) > 0`, needs no other kernels: the reduced
exponent `pq/(p+q)` becomes `pq/(p + q + pq/omega^2)` and the prefactor's
`1/sqrt(p+q)` changes the same way, so replacing `1/(p+q)` wherever it stands is
all there is to it. The rotated-axis energies do the same. The short-range
operator, omega < 0, goes to Rys, and so do both signs in the gradients of §7b.

## 7b. Gradients

For a gradient contracted with a density, use `doc/GRAD4.md`'s path instead: it
covers d and is several times faster. What follows is the integrals themselves.

`int2e_ip1_hgp_cart/sph` (module `cint_hgp_grad_2e`) compute d/dA in
libcint's `int2e_ip1` sign and layout.

d/dA raises the bra with a factor of the bra exponent and lowers it with
the old power, so a gradient is a combination of ordinary targets. What is
particular to HGP is *where the exponent can be applied*: the transfers
run once per contracted quartet and the exponent varies per primitive, so
they cannot see it. It is folded in at the contraction instead, the last
stage that still has it, giving a second contracted set weighted by 2a.
The raised term reads that set, the lowered term reads the plain one, and
the transfers run over both unchanged -- so the horizontal half of a
derivative needs no new algebra, only a tag saying which set a node reads.
This is why Head-Gordon and Pople's paper is framed around derivatives.

Verified twice, as the energy path was: `scripts/hgp/check_numeric.py`
checks the gradient graph against a finite difference of the
McMurchie-Davidson reference before any Fortran exists (183 values through
(ds|ps), worst 5.0e-10, which is central-difference accuracy), and
`hgp_grad_check` holds the built path to libfint's own `int2e_ip1`:
1,354,578 values, worst scaled difference 5.9e-14.

**The d gradient classes work, and are not shipped.** Generated -- all 256
ordered ones, 793k lines, 29 MB -- `hgp_grad_check` passes over 3,972,501
values at 3.9e-13, and they are what makes a gradient hybrid worth
routing. On a water cluster with a d shell
on every oxygen, 384 functions, four threads (LTO off, so compare within
the run):

| path | s per gradient build | ratio to Rys |
|---|---|---|
| Rys | 47.66 | 1.00x |
| rotated-axis, d on Rys | 32.95 | 1.45x |
| HGP, covering d | 37.44 | 1.27x |
| hybrid | 31.52 | 1.51x |

The hybrid is ahead of either path alone, which it was not before these
classes existed -- rotated-axis for s, p and L, HGP for anything touching
d. The margin over plain rotated-axis is small here because this basis has
one uncontracted d per oxygen; the energy evidence says it widens with a
properly polarised, contracted basis.

**The build cost is why they are not committed.** 793k lines compiles, but
the link-time optimisation step runs out of memory even on a 251 GB
machine and needs `-DWITH_FORTRAN_LTO=OFF`. CI runners are 4 CPU and
16 GB, across roughly ten lanes, and a clean build of the shipped tree
already takes three minutes there. Committing 29 MB of generated Fortran
that cannot link under the project's default options is not a trade worth
making for a 1.51x against 1.45x.

So the committed gradient set is s, p and L on both paths, and
`scripts/hgp/generate.py --lmax 2 --grad` reproduces the d experiment.
Making it shippable is a real piece of work -- emitting the d classes in a
form that links under LTO, or making the set a build option that does not
put the source in the repo -- and it should be done before the hybrid is
routed at d.

Cost, against the rotated-axis gradients for the same classes, in
arithmetic terms:

| class | rotated-axis | HGP |
|---|---|---|
| pppp | 2,431 | 1,080 |
| ppdd | 35,626 | 5,916 |
| ddpp | 37,346 | 5,922 |
| dddd | (not generated) | 28,696 |

The rotated-axis gradients win at s, p and L -- measured 3.19x Rys in a
contracted gradient build -- and blow up once d appears, for the reason
§2 gives for the energies. HGP is the path for d gradients, by about a
factor of six in emitted arithmetic.

**Both gradient paths decline to permute.** The energy drivers reorder a
quartet into a canonical class because the integral is symmetric under
those swaps; d/dA names one centre, so the caller's slot 0 stays slot 0
and every *ordered* combination of kinds needs its own kernel: 81 for s, p
and L rather than 21. Their `supported` predicates ask the dispatcher
rather than testing an angular-momentum bound, because which classes exist
depends on what the generator was last run over.

## 8. Status

* Coulomb (ab|cd) only, Cartesian and spherical, contracted and generally
  contracted, L shells. No range separation, no 3-centre.
* All 55 canonical classes through d are generated and pass `hgp_check`
  against the Rys path: 1,324,167 values, worst scaled difference 4.8e-14,
  tolerance 1e-12. It is a different algorithm, so it cannot be
  bit-identical.
* Public ABI: `libcint_2e_hgp_cart/sph` with the `libcint_2e_*` argument
  list (the optimizer argument is accepted and ignored) and
  `libcint_hgp_supported(shls, bas, nbas)`. No state between calls, so it
  is safe under an OpenMP loop over quartets. Which path a quartet takes is
  the caller's decision, not libfint's.

## 9. Which path for which quartet

HGP up to d, with the shell pairs from a table, and Rys above.

`libcint_pairs_init` computes what the kernels need of every shell pair once,
and `libcint_2e_hgp_pairs_cart/sph` read it from there. Without a table each
quartet prepares its own two pairs, and at s, p and L the rotated axis is then
level with HGP for contracted shells and slower for single-primitive ones.

With d it is not close. The rotated-axis kernels must multiply out the
rotation of every component once per quartet, and that grows with the
product of all four shells, while the HGP transfers grow with the pairs.
Both generated the same way, µs per quartet, triglycine in 6-31G*:

| class | rotated-axis | HGP |
|---|---|---|
| (ds\|Ls) | 0.93 | 0.71 |
| (dL\|LL) | 4.07 | 2.04 |
| (dL\|dL) | 6.73 | 3.05 |
| (dd\|LL) | 7.33 | 2.97 |
| (dd\|dL) | 12.3 | 4.55 |
| (dd\|dd) | 26.5 | 6.13 |

## 10. Timings

`test/fock_bench` builds a Fock matrix over all the paths, Schwarz
screened, same density and same screening for each, so the only variable is
which routine evaluates the quartet. Water clusters, STO-3G, optionally with
a d shell on every oxygen. One thread of a 2.8 GHz Xeon, gfortran 13, the
default Release build (SSE2 only), seconds and ratio to Rys:

| waters | d | functions | Rys | rot-axis | HGP | hybrid |
|---|---|---|---|---|---|---|
| 8 | no | 56 | 0.534 | 0.147 (3.6x) | 0.170 (3.2x) | 0.147 (3.6x) |
| 8 | yes | 96 | 1.219 | 0.832 (1.5x) | 0.441 (2.8x) | 0.422 (2.9x) |
| 24 | yes | 288 | 25.25 | 17.13 (1.5x) | 9.53 (2.7x) | 9.13 (2.8x) |

The last path takes HGP with the table. One thread of another machine, 12
waters, seconds: 0.213 against 0.238 for the hybrid without d, 0.544 against
0.609 with it. In metalquicha's Fock builds it takes 15 to 34% off.

With `-march=native` (AVX2 and FMA) the hybrid on the second row takes
0.302 s, 4.1x Rys. The kernels are the one part of the library that gains
much from that flag. It changes the last bits of the Rys path, so it is the
caller's choice.

**Take any per-quartet harness with salt.** An earlier one rated the
rotated-axis path at parity where a threaded Fock build measured 1.75x, and
missed that contraction must be staged (§5), because every basis it had was
segmented. A Fock build over a contracted basis is the verdict.
