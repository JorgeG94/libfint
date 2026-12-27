!
! The ECP integrals of steep functions away from the ECP, against closed forms.
!
! For s functions and a local potential exp(-c r^2) the integral is that of
! three Gaussians, with p = a + b + c:
!
!    < a | exp(-c r^2) | b > = (pi/p)^(3/2) exp(-[a b (A - B)^2 + c (a A^2 + b B^2)]/p)
!
! and the derivative with respect to A follows from it.
!
! The radial integrand holds an exponential of order (a A + b B)^2/(a + b),
! here up to 2e4, that a prefactor cancels.  The points where it was above
! 460 used to be left out, which are all the points that count.
!
! With the projector on s, and distances R and S of the two functions from the
! ECP, the integral is, with u = 2 a R and v = 2 b S,
!
!    4 pi exp(-a R^2 - b S^2) sqrt(pi/p)/(4 u v) (exp((u + v)^2/(4 p)) - exp((u - v)^2/(4 p)))
!
program ecp_steep_check
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, &
                       PTR_EXP, PTR_COEFF, PTR_COORD
   use cint_ecp_num, only: RADI_POWER, AS_ECPBAS_OFFSET, AS_NECPBAS
   use cint_ecp_drv, only: ecp_scalar_cart
   use cint_ecp_deriv, only: ecp_ipnuc_cart
   use cint_envs, only: PTR_ENV_START
   implicit none

   real(dp), parameter :: PI = acos(-1.0_dp)
   real(dp), parameter :: EXPS(6) = [1.0_dp, 25.0_dp, 90.0_dp, 1.0e3_dp, 3.0e4_dp, 2.0e6_dp]
   real(dp), parameter :: C = 0.3_dp, S_FAC = 0.282094791773878143_dp
   real(dp), parameter :: RA(3) = [1.0_dp, -2.0_dp, 2.2_dp], SHIFT(3) = [0.01_dp, 0.02_dp, -0.01_dp]
   real(dp) :: env(0:PTR_ENV_START + 31), ref, dref(3), got(0:0), dgot(0:2), a, b, p, rb(3), u, v, eps
   integer  :: atm(0:3*ATM_SLOTS - 1), bas(0:3*BAS_SLOTS - 1), o, i, j, near, bad, hv

   bad = 0
   do near = 0, 1
      ! Both functions on one centre, then on two centres close to each other.
      rb = RA + near*SHIFT
      do i = 1, size(EXPS)
         do j = 1, size(EXPS)
            a = EXPS(i); b = EXPS(j); p = a + b + C
            call set_up()
            ref = S_FAC**2*(PI/p)**1.5_dp*exp(-(a*b*sum((RA - rb)**2) + C*(a*sum(RA**2) + b*sum(rb**2)))/p)
            if (ref < 1.0e-30_dp) cycle
            ! exp of two large numbers that nearly cancel carries their rounding,
            ! in the closed form as much as in the quadrature.
            eps = 1.0e-15_dp*max(a, b)*sum(RA**2)
            dref = 2*a/p*(b*(RA - rb) + C*RA)*ref
            got = 0.0_dp
            hv = ecp_scalar_cart(got, [0, 1], atm, 3, bas, 3, env)
            dgot = 0.0_dp
            hv = ecp_ipnuc_cart(dgot, [0, 1], atm, 3, bas, 3, env)
            print '(a,i2,2f9.1,2(a,es21.14),2(a,es9.2))', ' centres', near + 1, a, b, '  got', got(0), &
               ' want', ref, '  error', got(0)/ref - 1, '  derivative', maxval(abs(dgot - dref))/maxval(abs(dref))
            if (.not. abs(got(0) - ref) <= max(1.0e-11_dp, eps)*ref) bad = bad + 1
            if (.not. maxval(abs(dgot - dref)) <= max(1.0e-10_dp, eps)*maxval(abs(dref))) bad = bad + 1

            bas(BAS_SLOTS*2 + ANG_OF) = 0
            u = 2*a*norm2(RA); v = 2*b*norm2(rb)
            ref = S_FAC**2*PI*sqrt(PI/p)/(u*v) &
                  *(exp((u + v)**2/(4*p) - a*sum(RA**2) - b*sum(rb**2)) &
                    - exp((u - v)**2/(4*p) - a*sum(RA**2) - b*sum(rb**2)))
            if (ref < 1.0e-30_dp) cycle
            got = 0.0_dp
            hv = ecp_scalar_cart(got, [0, 1], atm, 3, bas, 3, env)
            print '(26x,2(a,es21.14),a,es9.2)', '  projector', got(0), ' want', ref, '  error', got(0)/ref - 1
            if (.not. abs(got(0) - ref) <= max(1.0e-11_dp, eps)*ref) bad = bad + 1
         end do
      end do
   end do
   if (bad > 0) error stop 'ecp_steep_check: FAILED'
   print '(a)', ' ecp_steep_check: OK'

contains

   ! Shells 0 and 1 on atoms 1 and 2, the potential on atom 0 at the origin.
   subroutine set_up()
      integer :: k

      env = 0.0_dp; atm = 0; bas = 0
      o = PTR_ENV_START
      do k = 0, 2
         atm(ATM_SLOTS*k + PTR_COORD) = o + 3*k
         bas(BAS_SLOTS*k + ATOM_OF) = mod(k + 1, 3)
         bas(BAS_SLOTS*k + NPRIM_OF) = 1
         bas(BAS_SLOTS*k + NCTR_OF) = 1
         bas(BAS_SLOTS*k + PTR_EXP) = o + 10 + 2*k
         bas(BAS_SLOTS*k + PTR_COEFF) = o + 11 + 2*k
      end do
      bas(BAS_SLOTS*2 + ANG_OF) = -1
      bas(BAS_SLOTS*2 + RADI_POWER) = 2
      env(o + 3:o + 5) = RA
      env(o + 6:o + 8) = rb
      env(o + 10:o + 15) = [a, 1.0_dp, b, 1.0_dp, C, 1.0_dp]
      env(AS_ECPBAS_OFFSET) = 2
      env(AS_NECPBAS) = 1
   end subroutine set_up

end program ecp_steep_check
