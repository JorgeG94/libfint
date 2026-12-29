# libfint

This is a Fortran port of Qiming Sun's [libcint](https://github.com/sunqm/libcint).
The intention of the port is exploring the Fortran language for performance
oriented, friendly API design for general electronic integrals over Gaussian
functions used in Quantum Chemistry programs. The code was validated against
the C version and a CI workflow is performed to evaluate drift from the
original package.

Additional intentions are meant to provide more mature libraries to be tested
with the [LFortran](https://github.com/lfortran/lfortran) compiler, simpler
integration into the [Fortran Package Manager](https://github.com/fortran-lang/fpm)
and just me being stubborn and curious.

If using libfint please also cite libcint since it is a derivative work.
Libfint will become the main integral engine for
[mqc](https://github.com/JorgeG94/metalquicha) and if you are developing
versatile quantum chemistry codes in Fortran and wish to stick to an all
Fortran environment, you can use libfint.

## Validation

Bit-identical, not "equivalent to within tolerance".  The suite walks every
entry point of both libraries over a shared basis set and compares every
double:

```
574 entry points, 2,751,264 values compared against libcint, 0 over tolerance
```

There is no tolerance at any Rys-root count. One difference is documented
rather than hidden, and it is visible in the check's own output: 228 values in
the r-polynomial families differ in the last bit, because the C folds a
coefficient into the product where the generator materialises the product and
scales afterwards. And
`int3c1e_ip1_r6_origk` differs by rather more against an unpatched libcint,
because the C reads a `g` block it never writes -- that one is a bug in the C,
and the patch is offered upstream.

A further difference is deliberate, and only with `WITH_F12`. The Slater-geminal
quadrature comes from a table that ends at `rho R^2 = 19683`. libcint keeps
reading the last entry beyond it, so its `int2e_stg` and `int2e_yp` stop
decaying between tight, distant charge distributions. libfint rescales the
quadrature instead, and `stg_roots_check` holds it there to closed forms. Up to
the end of the table the two are bit-identical.

## Status

620 of libcint's 635 entry points are ported -- the 15 that are not are ones
libcint itself refuses -- along with all 222 optimizers, plus `int2c2e_ipip2`,
which libcint does not have.

Performance is 1.03x to 1.18x libcint's, measured per entry point on an idle
machine. `doc/PERFORMANCE.md` has the table, the method, and a long list of
things that were tried and did not work, which is the more useful half.

## Two more routes for s, p, L and d shells

`int2e_rotaxis_cart/sph` (module `cint_rotaxis_2e`) and `int2e_hgp_cart/sph`
(module `cint_hgp_2e`) compute the same four-centre Coulomb integrals as
`int2e_cart`/`int2e_sph`, through the same shell-quartet interface, without
Rys quadrature. The first is rotated-axis McMurchie--Davidson, for s, p and L
shells; the second Obara--Saika with the Head-Gordon--Pople split, for d as
well. An L shell is one four-component slot. In a Fock build they are
two to three times faster than the Rys path (`doc/HGP.md` §10).

A loop over many quartets should use the second with a table of shell pairs,
which is the fastest route up to d. `libcint_pairs_init` makes it once per
geometry, all threads read it, and `libcint_2e_hgp_pairs_cart/sph` take it as
their last argument:

```fortran
type(libcint_pairs_t) :: pairs
call libcint_pairs_init(pairs, atm, natm, bas, nbas, env)
ret = libcint_2e_hgp_pairs_sph(buf, shls, atm, natm, bas, nbas, env, pairs)
```

Both are generated (`scripts/rotaxis_mmd/`, `scripts/hgp/`;
`doc/ROT_AXIS_MMD.md`, `doc/HGP.md`). They are different algorithms and so
cannot be bit-identical to anything: `rotaxis_check` and `hgp_check` hold them
to the Rys path at 1e-12 scaled, and measure 5e-14.

For a gradient, `libcint_2e_grad4_cart/sph` take a quartet's block of the
two-particle density and return its contraction with the derivatives on all
four centres. A Hartree-Fock gradient is four to eight times faster with it than
through `int2e_ip1` (`doc/GRAD4.md`), 1.4 to 2.2 times in quartets above d,
which go through Rys quadrature. They too take a
table of the shell pairs as an optional last argument, a
`libcint_grad4_pairs_t` from `libcint_grad4_pairs_init`.

With a table, the calls for integrals and gradients also take a `cutoff`:
primitive integrals estimated to be below `exp(-cutoff)` are left out. A caller
who knows the density a quartet meets can pass `ln(density/threshold)`, which
saves most with long contractions such as STO-3G.

## Effective core potentials of a whole molecule

`libcint_ecp_cart/sph` and their derivatives (`libcint_ecp_ipnuc_*` and so on)
do one shell pair at a time. For a molecule, make a `libcint_ecp_mol_t` once per
geometry with `libcint_ecp_mol_init` and call

| routine | what it adds to its result |
|---|---|
| `libcint_ecp_mol_matrix` | the matrix |
| `libcint_ecp_mol_gradient` | the gradient of its sum with a density |
| `libcint_ecp_mol_hessian` | the second derivatives of that sum |
| `libcint_ecp_mol_deriv_matrices` | the derivatives of the matrix, for response equations |
| `libcint_ecp_mol_row_derivatives` | the same for one potential and the row function only, in less memory |

Shell pairs share their functions and radial grids there, which is 30 to 165
times faster for the matrix of molecules of 36 to 254 functions. The local term
is analytic and the projected one a matrix product (`cint_ecp_mol` has the
equations). The work divides into `libcint_ecp_mol_parts(mol)` parts for threads
or processes. `ecp_mol_check` holds it to the shell pairs at 1e-11.

## Integrals libcint does not have, or has only in part

| module procedure | what it is |
|---|---|
| `libcint_4c1e_cart/sph` | four shells at one point, `int4c1e`; libcint's is off by default and loses 1e-8 of a `(gg\|gg)` block |
| `libcint_4c1e_ip1_cart/sph` | its derivative on the first centre |
| `libcint_1e_points_cart/sph` | a sum over many points of `exp(-a r^2)` times a multipole potential, charge to octupole, or of plain Gaussians: a model core potential, or damped multipoles |
| `libcint_1e_points_pot_cart/sph` | from a density block, the potential and its derivatives at each point, damped the same way |
| `libcint_1e_points_grad_cart/sph` | from a density block, the gradient on both shells and on each point |
| `libcint_1e_moments_cart/sph` | moments about any centre in real scaled solid harmonics, every order up to the one asked for |
| `libcint_1e_ovlp_quad_cart/sph`, `libcint_1e_kin_quad_cart/sph` | overlap and kinetic energy in quadruple precision |

## Building

With fpm:

```
fpm build
fpm test
```

With CMake:

```
cmake -S . -B build && cmake --build build -j
```

Requires a Fortran 2008 compiler (gfortran 11+ or ifx). Nothing else -- no
LAPACK, no BLAS, no C. The undefined symbols in `libfint.a` are `erf`, `erfc`,
`exp`, `lgamma`, `log` and `pow`, and that is the whole list.

The Wheeler quadrature needs a tridiagonal eigensolver, and libfint carries a
translation of the one libcint carries -- LAPACK's DSTEMR, which libcint
vendored and which its build always uses. `-DWITH_EXTERNAL_LAPACK=ON` swaps in
a system `dstemr` instead, for callers who already link LAPACK and would
rather have a vendor implementation. It is faster and it is not
bit-identical.

## Verifying the claim

libfint contains no C. Checking it against libcint therefore means fetching
libcint, which the build does for you -- from `sunqm/libcint` master, not a
fork and not a pin:

```
scripts/fetch_libcint.sh
cmake -S . -B build -DLIBFINT_BUILD_TESTS=ON && cmake --build build -j
cd build && ctest
```

Floating rather than pinned is deliberate. A pin would make this a regression
test on libfint; upstream's master makes it a drift detector, and a red run
says which kind of drift:

| failure | meaning |
|---|---|
| `catalogue_check` | upstream changed a kernel and the Fortran generator has not been told |
| `integral_coverage` | upstream added an integral; copy its description into `scripts/gen_f90_all.cl` |
| build | upstream changed its build or its headers |

Pass a ref to reproduce an older run: `scripts/fetch_libcint.sh v6.1.3`.

The catalogue is generated against whichever libcint was fetched rather than
committed, so it always compares the intersection of the two libraries -- and
`integral_coverage` is what tells you about the difference.

## Relationship to libcint

This is a derivative work under the Apache 2.0 license, which libcint grants
explicitly. It tracks a specific upstream version rather than diverging: when
libcint adds an integral, the description is copied into the Fortran
generator and the suite re-run.

libfint carried one deliberate difference from libcint up to 6.1.3: a missing
`G1E_D_I(g76, ...)` in `src/cint3c1e_a.c`, a real bug in the C that libfint
had fixed. libcint fixed it too in 6.2.0 (sunqm/libcint#132), so the two now
agree there as everywhere else.

## License

Apache 2.0, the same as libcint. See `LICENSE` and `NOTICE`.
