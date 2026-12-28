!
! What the drivers of the two alternate two-electron paths, rotated-axis and
! HGP, share: a quartet's shells and the primitive pairs of two of them.
!
module cint_pair_lanes
   use cint_const, only: dp
   use cint_bas, only: ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, KAPPA_OF, PTR_EXP, PTR_COEFF, &
                       PTR_COORD, ATM_SLOTS, BAS_SLOTS, KAPPA_SP_SHELL
   use cint_g1e, only: cint_common_fac_sp
   use cint_envs, only: PTR_EXPCUTOFF, EXPCUTOFF, MIN_EXPCUTOFF
   use cint_rotaxis_lanes, only: int64, VL, INV_LN2, LN2_HI, LN2_LO, TWO_52, EXP_C
   implicit none
   private

   public :: shell_t, load_shells, zero_block, prim_pairs, sort_pairs, pair_weights

   ! Kind ranks, as both sets of generated kernels have them.
   integer, parameter, public :: KIND_S = 0, KIND_P = 1, KIND_L = 2, KIND_D = 3

   ! Components of a shell, by kind rank s, p, L, d.
   integer, parameter, public :: NF_KIND(0:3) = [1, 3, 4, 6]

   ! sqrt(2 pi^(5/2))
   real(dp), parameter :: SQRT_TWO_PI_52 = 5.914967172795612_dp

   ! One shell of the quartet, as the driver sees it.  `rank` is the kind
   ! rank the kernels are ordered by; `ntype` the number of coefficient
   ! column blocks (2 for an L shell: s columns then p columns); `fac` the
   ! normalisation libcint keeps out of env, per type.
   type shell_t
      integer  :: nprim, nctr, pe, pc, rank, ntype
      real(dp) :: r(3), fac(0:1)
   end type shell_t

contains

   ! The four shells and the cutoff on a primitive pair's exponent.
   subroutine load_shells(shls, atm, bas, env, lmax, sh, cutoff)
      integer,  intent(in)  :: shls(0:3), lmax
      integer,  intent(in)    :: atm(0:*), bas(0:*)
      real(dp), intent(in)    :: env(0:*)
      type(shell_t), intent(out) :: sh(0:3)
      real(dp), intent(out) :: cutoff
      integer :: x, b, pr

      do x = 0, 3
         b = BAS_SLOTS*shls(x)
         sh(x)%nprim = bas(b + NPRIM_OF)
         sh(x)%nctr  = bas(b + NCTR_OF)
         sh(x)%pe    = bas(b + PTR_EXP)
         sh(x)%pc    = bas(b + PTR_COEFF)
         pr = atm(ATM_SLOTS*bas(b + ATOM_OF) + PTR_COORD)
         sh(x)%r = env(pr:pr+2)
         sh(x)%ntype = 1
         if (bas(b + KAPPA_OF) == KAPPA_SP_SHELL) then
            ! s and p on shared exponents: coefficient columns 0..nctr-1 are
            ! the s, nctr..2nctr-1 the p, and the output is [s p p p] per
            ! contraction, spherical or not.
            sh(x)%ntype = 2
            sh(x)%rank = KIND_L
            sh(x)%fac = [cint_common_fac_sp(0), cint_common_fac_sp(1)]
         else
            if (bas(b + ANG_OF) > lmax) error stop "libfint: angular momentum beyond the generated kernels"
            select case (bas(b + ANG_OF))
            case (0); sh(x)%rank = KIND_S
            case (1); sh(x)%rank = KIND_P
            case (2); sh(x)%rank = KIND_D
            end select
            sh(x)%fac = cint_common_fac_sp(bas(b + ANG_OF))
         end if
      end do

      if (env(PTR_EXPCUTOFF) == 0.0_dp) then
         cutoff = EXPCUTOFF
      else
         cutoff = max(MIN_EXPCUTOFF, env(PTR_EXPCUTOFF)) + 1.0_dp
      end if
   end subroutine load_shells

   ! The block of a quartet that was screened out.
   subroutine zero_block(out, dims, sh, sph)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in) :: dims(0:3)
      type(shell_t), intent(in) :: sh(0:3)
      logical,  intent(in) :: sph
      integer :: x, dim(0:3), j, k, l, o

      do x = 0, 3
         dim(x) = NF_KIND(sh(x)%rank)*sh(x)%nctr
         if (sph .and. sh(x)%rank == KIND_D) dim(x) = 5*sh(x)%nctr
      end do
      do l = 0, dim(3) - 1
         do k = 0, dim(2) - 1
            do j = 0, dim(1) - 1
               o = dims(0)*(j + dims(1)*(k + dims(2)*l))
               out(o:o + dim(0) - 1) = 0.0_dp
            end do
         end do
      end do
   end subroutine zero_block

   ! The primitive pairs of two shells that survive the cutoff: exponents,
   ! exp(-mu R^2)/p, and which primitives they came from.  Every array has
   ! VL elements more than there are pairs.
   !
   ! exp is a polynomial rather than libm's so that the loop is SIMD.  A
   ! contracted quartet takes one per primitive pair, and through libm that
   ! was a fifth of an (ss|LL).
   subroutine prim_pairs(sa, sb, env, r2, cutoff, n, ja, jb, a, b, rp, eab, w)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)  :: r2, cutoff
      integer,  intent(out) :: n, ja(*), jb(*)
      real(dp), intent(out) :: a(*), b(*), rp(*), eab(*), w(*)
      real(dp) :: xa, xb, x, r, t, e, ak
      integer  :: ia, ib, i, j
      integer(int64) :: kbits

      n = 0
      do ib = 0, sb%nprim - 1
         xb = env(sb%pe + ib)
         do ia = 0, sa%nprim - 1
            xa = env(sa%pe + ia)
            ja(n+1) = ia; jb(n+1) = ib
            a(n+1) = xa; b(n+1) = xb
            ! mu R^2 <= cutoff, without the division; no branch, because
            ! which pairs go is close to random
            if (xa*xb*r2 <= cutoff*(xa + xb)) n = n + 1
         end do
      end do
      ! whole lane blocks: the elements past n are filled, and ignored
      do i = n + 1, VL*((n + VL - 1)/VL)
         a(i) = 1.0_dp; b(i) = 1.0_dp
      end do
      do j = 0, n - 1, VL
         !$omp simd private(x, r, t, e, ak, kbits)
         do i = j + 1, j + VL
            rp(i) = 1.0_dp/(a(i) + b(i))
            x = min(a(i)*b(i)*rp(i)*r2, 700.0_dp)
            eab(i) = x
            kbits = transfer(TWO_52 + x*INV_LN2, 1_int64)
            ak = transfer(kbits, 1.0_dp) - TWO_52
            r = (ak*LN2_HI - x) + ak*LN2_LO
            t = r*r
            e = ((1.0_dp + r*EXP_C(1)) + t*(EXP_C(2) + r*EXP_C(3))) &
              + (t*t)*((EXP_C(4) + r*EXP_C(5)) + t*(EXP_C(6) + r*EXP_C(7)) &
              + (t*t)*((EXP_C(8) + r*EXP_C(9)) + t*(EXP_C(10) + r*EXP_C(11))))
            w(i) = rp(i)*e*transfer(ishft(1023_int64 - kbits, 52), 1.0_dp)
         end do
      end do
   end subroutine prim_pairs

   ! The pairs of prim_pairs in the order of their size, the largest first, and
   ! eab = -ln(size) in place of mu R^2.  The product of two pairs' sizes
   ! estimates the largest integral their primitives give, or with `nabla` the
   ! largest derivative: weights, 2 pi^(5/2)/sqrt(p + q) shared between the two
   ! as (4pq)^(-1/4), and for every power of r - A the pair's extent about A.
   subroutine sort_pairs(sa, sb, env, r2, nabla, n, ja, jb, a, b, rp, eab, w)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)    :: env(0:*), r2
      logical,  intent(in)    :: nabla
      integer,  intent(in)    :: n
      integer,  intent(inout) :: ja(*), jb(*)
      real(dp), intent(inout) :: a(*), b(*), rp(*), eab(*), w(*)
      real(dp) :: k(n, 0:sa%ntype*sb%ntype - 1, sa%nctr*sb%nctr), e(n), x, xa, xb
      integer  :: order(n), i, j, m, ta, tb, la, lb

      call pair_weights(sa, sb, env, n, ja, jb, w, n, k)
      do i = 1, n
         xa = max(b(i)*rp(i)*sqrt(r2), sqrt(0.5_dp*rp(i)))
         xb = max(a(i)*rp(i)*sqrt(r2), sqrt(0.5_dp*rp(i)))
         x = 0.0_dp
         do tb = 0, sb%ntype - 1
            lb = power(sb, tb)
            do ta = 0, sa%ntype - 1
               la = power(sa, ta)
               x = max(x, maxval(abs(k(i, ta + sa%ntype*tb, :)))*xa**la*xb**lb)
            end do
         end do
         if (nabla) x = x*2.0_dp*max(a(i)*xa, b(i)*xb)
         e(i) = -log(max(x*SQRT_TWO_PI_52*sqrt(sqrt(0.5_dp*rp(i))), 1.0e-300_dp))
      end do
      do i = 1, n
         m = i
         do j = i - 1, 1, -1
            if (e(order(j)) <= e(i)) exit
            order(j + 1) = order(j)
            m = j
         end do
         order(m) = i
      end do
      ja(:n) = ja(order)
      jb(:n) = jb(order)
      a(:n) = a(order)
      b(:n) = b(order)
      rp(:n) = rp(order)
      eab(:n) = e(order)
      w(:n) = w(order)
   contains
      pure integer function power(s, t)
         type(shell_t), intent(in) :: s
         integer, intent(in) :: t
         power = s%rank
         if (s%rank == KIND_L) power = t
         if (s%rank == KIND_D) power = 2
      end function power
   end subroutine sort_pairs

   ! k(pair, ta + ntype_a*tb, ci + nctr_a*cj) = w c_a(ta,ci) c_b(tb,cj), with
   ! the shells' normalisation in it.
   pure subroutine pair_weights(sa, sb, env, n, ja, jb, w, ld, k)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)    :: env(0:*)
      integer,  intent(in)  :: n, ja(n), jb(n), ld
      real(dp), intent(in)  :: w(n)
      real(dp), intent(inout) :: k(ld, 0:sa%ntype*sb%ntype - 1, 0:sa%nctr*sb%nctr - 1)
      integer  :: ci, cj, ta, tb, i, pa, pb
      real(dp) :: f
      do cj = 0, sb%nctr - 1
         do ci = 0, sa%nctr - 1
            do tb = 0, sb%ntype - 1
               pb = sb%pc + (tb*sb%nctr + cj)*sb%nprim
               do ta = 0, sa%ntype - 1
                  pa = sa%pc + (ta*sa%nctr + ci)*sa%nprim
                  f = sa%fac(ta)*sb%fac(tb)
                  do i = 1, n
                     k(i, ta + sa%ntype*tb, ci + sa%nctr*cj) = f*w(i)*env(pa + ja(i))*env(pb + jb(i))
                  end do
               end do
            end do
         end do
      end do
   end subroutine pair_weights

end module cint_pair_lanes
