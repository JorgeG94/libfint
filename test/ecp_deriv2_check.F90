!
! The second derivatives of the scalar ECP integrals.
!
! Against six-point finite differences of the first derivatives, which
! ecp_deriv_check holds to PySCF, for s to g functions with a segmented and a
! general contraction; the two atoms' potentials against their sum; and the
! public and C entry points against each other.
!
program ecp_deriv2_check
   use iso_c_binding, only: c_ptr, c_int, c_loc, c_null_ptr
   use cint_const, only: dp
   use cint_ecp_num, only: RADI_POWER, AS_ECPBAS_OFFSET, AS_NECPBAS, AS_RINV_ORIG_ATOM
   use libcint_fortran, only: libcint_ecp_ipnuc_cart, libcint_ecp_ipnuc_sph, &
                              libcint_ecp_ipipnuc_cart, libcint_ecp_ipipnuc_sph, &
                              libcint_ecp_ipnucip_cart, libcint_ecp_ipnucip_sph, &
                              libcint_ecp_ipiprinv_cart, libcint_ecp_ipiprinv_sph, &
                              libcint_ecp_iprinvip_cart, libcint_ecp_iprinvip_sph
   implicit none

   interface
      function c_ipipnuc_cart(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_ipipnuc_cart")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_ipipnuc_cart
      function c_ipipnuc_sph(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_ipipnuc_sph")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_ipipnuc_sph
      function c_ipnucip_cart(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_ipnucip_cart")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_ipnucip_cart
      function c_ipnucip_sph(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_ipnucip_sph")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_ipnucip_sph
      function c_ipiprinv_cart(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_ipiprinv_cart")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_ipiprinv_cart
      function c_ipiprinv_sph(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_ipiprinv_sph")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_ipiprinv_sph
      function c_iprinvip_cart(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_iprinvip_cart")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_iprinvip_cart
      function c_iprinvip_sph(out, dims, shls, atm, natm, bas, nbas, env, opt, cache) &
         result(ret) bind(C, name="ECPscalar_iprinvip_sph")
         import :: c_ptr, c_int
         type(c_ptr), value :: out, dims, shls, atm, bas, env, opt, cache
         integer(c_int), value :: natm, nbas
         integer(c_int) :: ret
      end function c_iprinvip_sph
   end interface

   ! Two ECP atoms, then one atom for each side of the integral.
   integer(c_int), parameter :: NATM = 4, LMAX = 4, NBAS = 2*(LMAX + 1), NECP = 6
   integer, parameter :: NMAX = 30*30
   real(dp), parameter :: H = 0.01_dp, TOL_FD = 2.0e-10_dp, TOL_SAME = 1.0e-13_dp
   integer(c_int), target :: atm(0:6*NATM - 1), bas(0:8*(NBAS + NECP) - 1), shls(2)
   real(dp), target :: env(0:299), out(9*NMAX)
   real(dp) :: ref(9*NMAX), two(9*NMAX), scale, worst(3)
   integer :: li, lj, a, b, n, k, atom, bad

   call set_up()
   worst = 0.0_dp
   bad = 0
   do lj = 0, LMAX
      do li = 0, LMAX
         shls = [li, LMAX + 1 + lj]
         do k = 1, 8
            n = block_size(li, mod(k, 2) == 1)*block_size(lj, mod(k, 2) == 1)
            env(AS_RINV_ORIG_ATOM) = 0
            call run(k, 1)
            two = out
            call run(k, 2)
            call hold(3, maxval(abs(out(1:9*n) - two(1:9*n))), maxval(abs(two(1:9*n))), 0.0_dp, "C entry")
            if (k > 4) then
               env(AS_RINV_ORIG_ATOM) = 1
               call run(k, 1)
               two = two + out
               call run(k - 4, 1)
               call hold(2, maxval(abs(out(1:9*n) - two(1:9*n))), maxval(abs(out(1:9*n))), TOL_SAME, "sum of atoms")
               cycle
            end if
            two = out
            do b = 1, 3
               call difference(k, b)
               do a = 1, 3
                  associate (r => ref((a - 1)*n + 1:a*n), t => two((3*(a - 1) + b - 1)*n + 1:(3*(a - 1) + b)*n))
                     scale = maxval(abs(two(1:9*n)))
                     call hold(1, maxval(abs(r - t)), scale, TOL_FD, "finite difference")
                  end associate
               end do
            end do
         end do
      end do
   end do
   print '(a,3es9.1)', ' largest relative difference: finite differences, sum of atoms, C entry:', worst
   if (bad > 0) error stop 'ecp_deriv2_check: FAILED'
   print '(a)', ' ecp_deriv2_check: OK'

contains

   subroutine set_up()
      integer :: i, l, o, np, nc, m
      real(dp), parameter :: X(3, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, -1.6_dp, 2.2_dp, &
                                                -0.7_dp, 0.9_dp, 1.1_dp, 1.3_dp, 0.6_dp, -0.8_dp], [3, 4])
      integer, parameter :: ECP_ATOM(NECP) = [0, 0, 0, 1, 1, 1], ECP_L(NECP) = [-1, 0, 2, -1, 1, 3]
      atm = 0; bas = 0; env = 0.0_dp
      o = 20
      do i = 0, NATM - 1
         atm(6*i + 1) = o
         env(o:o + 2) = X(:, i + 1)
         o = o + 3
      end do
      do i = 0, 1
         do l = 0, LMAX
            np = merge(2, 1, l < 3)
            nc = merge(2, 1, l == 1)
            m = 8*(i*(LMAX + 1) + l)
            bas(m:m + 6) = [2 + i, l, np, nc, 0, o, o + np]
            env(o:o + np - 1) = [(0.35_dp + 0.1_dp*l + 0.05_dp*i + 1.1_dp*(np - k), k=1, np)]
            o = o + np
            env(o:o + np*nc - 1) = [(1.0_dp - 0.35_dp*k + 0.1_dp*k*k, k=1, np*nc)]
            o = o + np*nc
         end do
      end do
      do i = 1, NECP
         m = 8*(NBAS + i - 1)
         bas(m:m + 6) = [ECP_ATOM(i), ECP_L(i), 2, 0, 0, o, o + 2]
         bas(m + RADI_POWER) = 2 - mod(i, 2)
         env(o:o + 3) = [0.9_dp + 0.2_dp*i, 2.7_dp, -1.4_dp, 3.0_dp + i]
         o = o + 4
      end do
      env(AS_ECPBAS_OFFSET) = NBAS
      env(AS_NECPBAS) = NECP
   end subroutine set_up

   pure integer function block_size(l, cart)
      integer, intent(in) :: l
      logical, intent(in) :: cart
      block_size = merge((l + 1)*(l + 2)/2, 2*l + 1, cart)*merge(2, 1, l == 1)
   end function block_size

   ! ref = minus the derivative of the first-derivative integrals with respect
   ! to direction b of the centre that the second nabla acts on.
   subroutine difference(k, b)
      integer, intent(in) :: k, b
      real(dp), parameter :: W(3) = [45.0_dp, -9.0_dp, 1.0_dp]/60.0_dp
      real(dp) :: x0
      real(dp), target :: g(9*NMAX)
      integer :: s, o, ret
      o = atm(6*merge(3, 2, k == 3 .or. k == 4) + 1) + b - 1
      x0 = env(o)
      ref = 0.0_dp
      do s = -3, 3
         if (s == 0) cycle
         env(o) = x0 + s*H
         if (mod(k, 2) == 1) then
            ret = libcint_ecp_ipnuc_cart(g, shls, atm, NATM, bas, NBAS, env)
         else
            ret = libcint_ecp_ipnuc_sph(g, shls, atm, NATM, bas, NBAS, env)
         end if
         if (ret == 0) error stop 'ecp_deriv2_check: screened'
         ref(1:3*n) = ref(1:3*n) - W(abs(s))*sign(1, s)/H*g(1:3*n)
      end do
      env(o) = x0
   end subroutine difference

   subroutine hold(which, diff, size, tol, what)
      integer, intent(in) :: which
      real(dp), intent(in) :: diff, size, tol
      character(len=*), intent(in) :: what
      if (diff <= tol*size .and. size > 0.0_dp) then
         worst(which) = max(worst(which), diff/size)
      else
         bad = bad + 1
         print '(a,a,3(a,i0),2(a,es9.2))', ' ', what, ': integral ', k, ', l = ', li, ' ', lj, &
            ', difference', diff, ' of', size
      end if
   end subroutine hold

   ! Integral k through the Fortran (layer 1) or the C (layer 2) entry point.
   subroutine run(k, layer)
      integer, intent(in) :: k, layer
      integer(c_int) :: ret
      out = 0.0_dp
      ret = 0
      select case (k)
      case (1)
         if (layer == 1) then
            ret = libcint_ecp_ipipnuc_cart(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_ipipnuc_cart(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (2)
         if (layer == 1) then
            ret = libcint_ecp_ipipnuc_sph(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_ipipnuc_sph(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (3)
         if (layer == 1) then
            ret = libcint_ecp_ipnucip_cart(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_ipnucip_cart(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (4)
         if (layer == 1) then
            ret = libcint_ecp_ipnucip_sph(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_ipnucip_sph(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (5)
         if (layer == 1) then
            ret = libcint_ecp_ipiprinv_cart(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_ipiprinv_cart(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (6)
         if (layer == 1) then
            ret = libcint_ecp_ipiprinv_sph(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_ipiprinv_sph(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (7)
         if (layer == 1) then
            ret = libcint_ecp_iprinvip_cart(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_iprinvip_cart(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      case (8)
         if (layer == 1) then
            ret = libcint_ecp_iprinvip_sph(out, shls, atm, NATM, bas, NBAS, env)
         else
            ret = c_iprinvip_sph(c_loc(out), c_null_ptr, c_loc(shls), c_loc(atm), NATM, c_loc(bas), &
                          NBAS, c_loc(env), c_null_ptr, c_null_ptr)
         end if
      end select
      if (ret == 0) error stop 'ecp_deriv2_check: no value'
   end subroutine run

end program ecp_deriv2_check
