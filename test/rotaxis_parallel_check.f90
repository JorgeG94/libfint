!
! (pp|pp) and its derivatives with AB and CD parallel up to a small angle:
! the rotated-axis path against the Rys path.
!
! The local x axis is the part of CD perpendicular to AB, which cancellation
! spoils as the angle shrinks.  Molecules such as benzene are full of these.
!
program rotaxis_parallel_check
   use iso_c_binding, only: c_int
   use cint_const, only: dp
   use libcint_fortran, only: libcint_2e_cart, libcint_2e_rotaxis_cart, &
                              libcint_2e_ip1_cart, libcint_2e_ip1_rotaxis_cart
   implicit none

   integer, parameter :: O = 20
   integer(c_int) :: atm(6, 4), bas(8, 4), ret
   integer(c_int), parameter :: SHLS(4) = [0, 1, 2, 3]
   real(dp) :: env(O + 20), rys(243), rot(243), angle, e(2)
   integer  :: i, k, bad

   atm = 0; bas = 0; env = 0.0_dp; bad = 0
   env(O+1:O+9) = [0.1_dp, -0.2_dp, 0.3_dp, 1.5_dp, 1.7_dp, -0.4_dp, 0.6_dp, -1.1_dp, 2.0_dp]
   do i = 1, 4
      atm(1:2, i) = [1, O + 3*(i - 1)]
      bas(1:4, i) = [i - 1, 1, 1, 1]
      bas(6:7, i) = [O + 10 + 2*i, O + 11 + 2*i]
      env(O + 11 + 2*i:O + 12 + 2*i) = [0.7_dp + 0.2_dp*i, 1.0_dp]
   end do
   do k = 0, 17
      angle = merge(0.0_dp, 10.0_dp**(-k), k == 17)
      env(O+10:O+12) = env(O+7:O+9) + 0.9_dp*(env(O+4:O+6) - env(O+1:O+3)) + angle*[0.4_dp, 0.7_dp, -0.6_dp]
      ret = libcint_2e_cart(rys, SHLS, atm, 4, bas, 4, env)
      ret = libcint_2e_rotaxis_cart(rot, SHLS, atm, 4, bas, 4, env)
      e(1) = maxval(abs(rot(:81) - rys(:81)))/maxval(abs(rys(:81)))
      ret = libcint_2e_ip1_cart(rys, SHLS, atm, 4, bas, 4, env)
      ret = libcint_2e_ip1_rotaxis_cart(rot, SHLS, atm, 4, bas, 4, env)
      e(2) = maxval(abs(rot - rys))/maxval(abs(rys))
      print '(a,es8.1,2(a,es8.1))', ' angle', angle, '  integrals', e(1), '  derivatives', e(2)
      if (.not. all(e <= 1.0e-12_dp)) bad = bad + 1
   end do
   if (bad > 0) error stop 'rotaxis_parallel_check: FAILED'
   print '(a)', ' rotaxis_parallel_check: OK'
end program rotaxis_parallel_check
