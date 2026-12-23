!
! The Slater-geminal quadrature against closed forms, on both sides of the
! end of its table.
!
! No libcint here, and there cannot be: past T = 19683 the C clamps T, so its
! integrals stop decaying with distance.  f12_check holds everything below
! that to the C bit for bit; this holds the part above it to the analytic
! answer.  For large T the rule integrates over what is in effect the half
! line, and with s = sqrt(T*U) and E = sqrt(pi) exp(U - 2 s) / 2
!
!    int t^-2 f = E / sqrt(U)
!    int      f = E / sqrt(T)
!    int t^2  f = E (1 + 2 s) / (2 T^(3/2))
!    int t^4  f = E (3 + 6 s + 4 s^2) / (4 T^(5/2))
!
! where f = exp(-T t^2 + U - U/t^2).
!
! The bar is on the error against the undecayed integral, E at s = 0, since
! that is what reaches an integral: the table itself is only good to an
! absolute error, and its relative one grows as the value falls away.  Inside
! the table, for T > 1000, that error reaches 1e-9 in the fourth moment; past
! the end it has to be no worse.
!
program stg_roots_check
   use cint_const, only: dp
   use cint_envs, only: MXRYSROOTS
   use cint_stg_quad, only: cint_stg_roots
   implicit none

   integer, parameter :: N_TABLE = 13   ! the most roots the table holds
   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: TS(9) = [1.0e4_dp, 1.9682e4_dp, 1.9683e4_dp, 2.0e4_dp, 5.0e4_dp, &
                                   3.0e5_dp, 1.0e6_dp, 1.0e8_dp, 1.0e11_dp]
   real(dp), parameter :: US(8) = [2.0e-7_dp, 1.0e-6_dp, 1.0e-5_dp, 1.0e-4_dp, 1.0e-3_dp, &
                                   1.0e-2_dp, 1.0_dp, 9.0e2_dp]
   real(dp), parameter :: BAR = 1.0e-9_dp

   real(dp) :: rr(0:MXRYSROOTS-1), ww(0:MXRYSROOTS-1), exact(0:3), bare(0:3)
   real(dp) :: t, u, s, got, err, worst
   integer :: it, iu, n, k, ncmp, nbad

   ncmp = 0; nbad = 0; worst = 0.0_dp
   do it = 1, size(TS)
   do iu = 1, size(US)
      t = TS(it)
      u = US(iu)
      s = sqrt(t*u)
      bare = 0.5_dp*sqrt(PI) * [1.0_dp/sqrt(u), 1.0_dp/sqrt(t), 0.5_dp/t**1.5_dp, 0.75_dp/t**2.5_dp]
      exact = bare * exp(u - 2.0_dp*s) &
              * [1.0_dp, 1.0_dp, 1.0_dp + 2.0_dp*s, 1.0_dp + 2.0_dp*s + 4.0_dp*s*s/3.0_dp]
      do n = 1, N_TABLE
         call cint_stg_roots(n, t, u, rr, ww)
         ! n roots integrate the first 2n powers.
         do k = 0, min(3, 2*n - 1)
            got = sum(ww(0:n-1) * rr(0:n-1)**k)
            err = abs(got - exact(k)) / bare(k)
            ncmp = ncmp + 1
            worst = max(worst, err)
            if (.not. err < BAR) then
               nbad = nbad + 1
               if (nbad <= 10) print '(a,i3,2es12.4,i3,3es16.8)', '  n, T, U, k: ', n, t, u, k, got, exact(k), err
            end if
         end do
      end do
   end do
   end do

   print '(a,i8,a,es10.2)', 'stg_roots_check: ', ncmp, ' moments, worst error ', worst
   if (nbad > 0) then
      print '(i8,a)', nbad, ' beyond the bar'
      error stop 1
   end if
end program stg_roots_check
