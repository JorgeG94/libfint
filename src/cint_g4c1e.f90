!
! The G tensor of the four-centre overlap, (ij|delta(r1-r2)|kl).
!
! Not a port of libcint's g4c1e.c, which transfers angular momentum between
! centres and loses 1e-8 of a (gg|gg) block to cancellation.  Here each index
! is raised on its own centre by the Obara-Saika overlap recursion (J. Chem.
! Phys. 84, 3963 (1986), eq. A2, extended to four Gaussians): with P the
! centre of all four and p the sum of their exponents,
!
!    S(a+1) = (P-A) S(a) + 1/2p [ a S(a-1) + b S(b-1) + c S(c-1) + d S(d-1) ]
!
module cint_g4c1e
   use cint_const, only: dp
   use cint_envs
   use cint_g2e,   only: cint_init_int2e_envvars
   implicit none
   private

   public :: cint_init_int4c1e_envvars, cint_g0_4c1e

   real(dp), parameter :: PI = 3.1415926535897932384626433832795029_dp

contains

   ! The two-electron setup, with one root and room for just the (i,k,l,j)
   ! block, since nothing is transferred.
   subroutine cint_init_int4c1e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)
      type(cint_env_vars), intent(inout) :: envs
      integer,  intent(in) :: ng(0:), shls(0:), natm, nbas
      integer,  target :: atm(0:), bas(0:)
      real(dp), target :: env(0:)

      call cint_init_int2e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)

      envs%nrys_roots = 1
      envs%rys_order  = 1
      envs%g_stride_i = 1
      envs%g_stride_k = envs%li_ceil + 1
      envs%g_stride_l = envs%g_stride_k * (envs%lk_ceil + 1)
      envs%g_stride_j = envs%g_stride_l * (envs%ll_ceil + 1)
      envs%g_size     = envs%g_stride_j * (envs%lj_ceil + 1)

      ! pi^(3/2) in place of the Coulomb 2 pi^(5/2)
      envs%common_factor = envs%common_factor / (2.0_dp * PI)
      envs%omega   = 0.0_dp
      envs%g0_kind = G0_DELTA
   end subroutine cint_init_int4c1e_envvars

   function cint_g0_4c1e(g, rij, rkl, cutoff, envs) result(ok)
      real(dp), intent(inout), contiguous :: g(0:)
      real(dp), intent(in)    :: rij(0:2), rkl(0:2)
      real(dp), intent(in)    :: cutoff
      type(cint_env_vars), intent(in) :: envs
      integer :: ok
      real(dp) :: aij, akl, p, e, s0(0:2), rp
      integer  :: d

      ok = 0
      aij = envs%ai + envs%aj
      akl = envs%ak + envs%al
      p = aij + akl
      e = aij * akl / p * ((rij(0)-rkl(0))**2 + (rij(1)-rkl(1))**2 + (rij(2)-rkl(2))**2)
      if (e > cutoff) return

      if (envs%g_size == 1) then
         g(0) = 1.0_dp
         g(1) = 1.0_dp
         g(2) = envs%fac * exp(-e) / (p * sqrt(p))
         ok = 1
         return
      end if

      s0 = [1.0_dp, 1.0_dp, envs%fac * exp(-e) / (p * sqrt(p))]
      do d = 0, 2
         rp = (aij * rij(d) + akl * rkl(d)) / p
         call raise_all(g(d*envs%g_size:(d+1)*envs%g_size-1), envs%li_ceil, envs%lk_ceil, &
                        envs%ll_ceil, envs%lj_ceil, s0(d), 0.5_dp / p, rp - envs%ri(d), &
                        rp - envs%rk(d), rp - envs%rl(d), rp - envs%rj(d))
      end do
      ok = 1
   end function cint_g0_4c1e

   ! One Cartesian direction.  b is 1/2p; pi_, pk, pl, pj are P less each centre.
   pure subroutine raise_all(s, li, lk, ll, lj, s0, b, pi_, pk, pl, pj)
      integer,  intent(in)    :: li, lk, ll, lj
      real(dp), intent(inout) :: s(0:li, 0:lk, 0:ll, 0:lj)
      real(dp), intent(in)    :: s0, b, pi_, pk, pl, pj
      integer :: i, k, l, j

      s(0,0,0,0) = s0
      if (li > 0) s(1,0,0,0) = pi_ * s0
      do i = 1, li - 1
         s(i+1,0,0,0) = pi_ * s(i,0,0,0) + i*b * s(i-1,0,0,0)
      end do

      do k = 0, lk - 1
         call raise(li, b, s(:,k+1,0,0), s(:,k,0,0), pk)
         if (k > 0) call add(li, s(:,k+1,0,0), s(:,k-1,0,0), k*b)
      end do

      do l = 0, ll - 1
         do k = 0, lk
            call raise(li, b, s(:,k,l+1,0), s(:,k,l,0), pl)
            if (k > 0) call add(li, s(:,k,l+1,0), s(:,k-1,l,0), k*b)
            if (l > 0) call add(li, s(:,k,l+1,0), s(:,k,l-1,0), l*b)
         end do
      end do

      do j = 0, lj - 1
         do l = 0, ll
            do k = 0, lk
               call raise(li, b, s(:,k,l,j+1), s(:,k,l,j), pj)
               if (k > 0) call add(li, s(:,k,l,j+1), s(:,k-1,l,j), k*b)
               if (l > 0) call add(li, s(:,k,l,j+1), s(:,k,l-1,j), l*b)
               if (j > 0) call add(li, s(:,k,l,j+1), s(:,k,l,j-1), j*b)
            end do
         end do
      end do
   end subroutine raise_all

   ! the (P-A) and 1/2p i terms of one raise
   pure subroutine raise(n, b, up, x, px)
      integer,  intent(in)    :: n
      real(dp), intent(in)    :: b
      real(dp), intent(inout) :: up(0:n)
      real(dp), intent(in)    :: x(0:n), px
      integer :: m
      up(0) = px * x(0)
      do m = 1, n
         up(m) = px * x(m) + m*b * x(m-1)
      end do
   end subroutine raise

   pure subroutine add(n, up, x, c)
      integer,  intent(in)    :: n
      real(dp), intent(inout) :: up(0:n)
      real(dp), intent(in)    :: x(0:n), c
      integer :: m
      do m = 0, n
         up(m) = up(m) + c * x(m)
      end do
   end subroutine add

end module cint_g4c1e
