# The two-electron gradient, contracted with the density

`int2e_grad4_cart/sph` (module `cint_grad4_2e`; `libcint_2e_grad4_cart/sph` in
the public interface) take a shell quartet's block of the two-particle density
and return

    grad(:, x) = sum_{ijkl} Gamma_ijkl d(ij|kl)/dR_x        x = i, j, k, l

for all four centres at once. s, p, L and d shells, any contraction, spherical
or Cartesian, and the attenuated operator `erf(omega r)/r`.

## 1. Why not tune int2e_ip1

A gradient built on `int2e_ip1` calls it three times per quartet, on permuted
shells, and gets the fourth centre from translational invariance. Each call
starts from the exponents again, transforms three blocks of integrals, and
hands them back to be summed against the density and thrown away. d/dA also
names a centre, so every ordered combination of kinds needs its own kernel:
81 for s, p and L, 256 with d. The d set came to 793k lines and would not
link (`doc/HGP.md` §7b).

If the density is there from the start, nothing needs to be transformed but
the density, and the four centres are symmetric again, so the 55 canonical
classes are enough. They share kernels, because a kernel sees the bra only
through its total angular momentum: 31 files, 43k lines, through (dd|dd).

## 2. The method

McMurchie and Davidson, J. Comput. Phys. 26, 218 (1978), run backwards.

**Once per contracted quartet.** `(r-A)^a (r-B)^b` is a polynomial in `r-A`
whose coefficients depend on `A-B` alone. Its transpose takes a pair's index
`(a b)` of the density to an index `e` over monomials `(r-A)^e`; the same is
done to what differentiation lowers, `sum_b b_i Gamma(a, b-1_i)`. For the ket
too.

**Per bra primitive.** Monomials in `r-A` become Hermite Gaussians on P, which
gives `h(t,f)`. The bra's contraction coefficients go in here.

**Per primitive quartet.** The integrals of a Hermite Gaussian on P with a ket
monomial `(r-C)^f`, from the Hermite Coulomb integrals `R(t)`:

    v(t, 0)       = R(t)
    v(t, f + 1_j) = QC_j v(t,f) + (f_j v(t, f-1_j) - v(t+1_j, f))/2q

and then, with `E = sum h v` and `T_i = sum h(t,f) v(t+1_i, f)`,

    d/dB_i =  b/p T_i + 2ab/p (A-B)_i E + sum y_i(t,f) v(t,f)
    d/dD_i = -d/q T_i + 2cd/q (C-D)_i E + sum h(t,f) d/q f_i v(t, f-1_i) - (lowered)
    d/dA   =  T - d/dB
    d/dC   = -T - d/dD

`T` is the derivative with respect to P, `y_i(t) = 2b (t_i+1) h(t+1_i)` less
the lowered part. B and D are the centres differentiated because the canonical
order gives them the lower angular momentum: there is less to lower, and for
an s nothing.

**The attenuated operator** needs one more product: `1/(p+q)` becomes
`1/(p + q + pq/omega^2)`, in the reduced exponent and in the prefactor.

Primitives run four at a time in lanes, over whichever pair leaves fewer
blocks.

**The shell pairs** can be prepared once for the whole molecule
(`grad4_pairs_init`, `libcint_grad4_pairs_init`): exponents, prefactors and
contraction coefficients of every pair, already in lanes, for use as a bra or a
ket. Without a table a quartet makes the data of its own two pairs.

## 3. Checks

`grad4_check` contracts `int2e_ip1` on four permuted quartets with the same
random density, the fourth centre included, over the reference bases, the
adversarial systems and the packed L-shell basis, the last at omega = 0, 0.3
and 5 as well, without a shell-pair table, with one and with an empty one:
992,160 values, worst scaled difference 2.7e-14.

## 4. What it gives

A Hartree-Fock gradient in metalquicha, triglycine, one core, gfortran 13. The
times are the whole gradient, one-electron part included.

| basis | `int2e_ip1`, `hybrid` paths | this |
|---|---|---|
| 6-31G* | 30.6 s | 4.0 s |
| 6-311G** | 81.4 s | 11.6 s |
| cc-pVDZ | 78.1 s | 17.2 s |

A generally contracted ket has the densities of its contractions added up
before the kernel, which then runs once and not once for each; in cc-pVDZ that
is worth about a fifth.

`scripts/grad4/generate.py` writes `src/grad4` and `cint_grad4_kernels.f90`;
`emit.py` has the derivation next to the code that emits it.
