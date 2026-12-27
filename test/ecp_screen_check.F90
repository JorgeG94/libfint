!
! The ECP screen on projector terms, against a closed form.
!
! For s functions and an l = 0 projector exp(-c r^2) the integral depends only
! on the distances A and B of the two centres from the ECP, not on the angle
! between them:
!
!    < a | P0 exp(-c r^2) | b >
!       = pi sqrt(pi/p)/(4 a b A B) * [ e(A - B) - e(A + B) ],     p = a + b + c
!    e(x) = exp(-[a b x^2 + c (a A^2 + b B^2)]/p)
!
! and the derivative with respect to A follows from it.  The screen used to count the distance between the centres, and dropped the
! integrals with the two on opposite sides.
!
program ecp_screen_check
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, &
                       PTR_EXP, PTR_COEFF, PTR_COORD
   use cint_ecp_num, only: RADI_POWER, AS_ECPBAS_OFFSET, AS_NECPBAS
   use cint_ecp_drv, only: ecp_scalar_cart
   use cint_ecp_deriv, only: ecp_ipnuc_cart
   use cint_envs, only: PTR_ENV_START
   implicit none

   real(dp), parameter :: PI = acos(-1.0_dp)
   real(dp), parameter :: A = 13.0_dp, B = 2.1_dp, C(2) = [9.0_dp, 0.9_dp]
   real(dp), parameter :: DA = 2.4_dp, DB = 2.9_dp, S_FAC = 0.282094791773878143_dp
   real(dp) :: env(0:PTR_ENV_START + 31), ref, dref, got(0:0), dgot(0:2), theta
   integer  :: atm(0:3*ATM_SLOTS - 1), bas(0:3*BAS_SLOTS - 1), o, i, k, order, bad, hv

   bad = 0
   ! The exponents of the potential in either order.
   do order = 1, 2
      env = 0.0_dp; atm = 0; bas = 0
      o = PTR_ENV_START
      do i = 0, 2
         atm(ATM_SLOTS*i + PTR_COORD) = o + 3*i
         bas(BAS_SLOTS*i + ATOM_OF) = mod(i + 1, 3)
         bas(BAS_SLOTS*i + NPRIM_OF) = 1
         bas(BAS_SLOTS*i + NCTR_OF) = 1
         bas(BAS_SLOTS*i + PTR_EXP) = o + 10 + 4*i
         bas(BAS_SLOTS*i + PTR_COEFF) = o + 12 + 4*i
      end do
      bas(BAS_SLOTS*2 + NPRIM_OF) = 2
      bas(BAS_SLOTS*2 + RADI_POWER) = 2
      env(o + 10) = A; env(o + 14) = B
      env(o + 18:o + 19) = merge(C, C(2:1:-1), order == 1)
      env(o + 12) = 1.0_dp; env(o + 16) = 1.0_dp
      env(o + 20:o + 21) = 1.0_dp
      env(AS_ECPBAS_OFFSET) = 2
      env(AS_NECPBAS) = 1
      env(o + 5) = DA

      ref = S_FAC**2*(closed(C(1)) + closed(C(2)))
      dref = -S_FAC**2*(slope(C(1)) + slope(C(2)))
      do k = 0, 4
         theta = 0.25_dp*k*PI
         env(o + 6:o + 8) = DB*[sin(theta), 0.0_dp, cos(theta)]
         got = 0.0_dp
         hv = ecp_scalar_cart(got, [0, 1], atm, 3, bas, 3, env)
         dgot = 0.0_dp
         hv = ecp_ipnuc_cart(dgot, [0, 1], atm, 3, bas, 3, env)
         print '(a,i2,a,f7.4,4(a,es21.14))', ' order', order, '  angle', theta, '  got', got(0), &
            ' want', ref, '  derivative: got', dgot(2), ' want', dref
         if (.not. abs(got(0) - ref) <= 1.0e-12_dp*abs(ref)) bad = bad + 1
         if (.not. maxval(abs(dgot - [0.0_dp, 0.0_dp, dref])) <= 1.0e-12_dp*abs(dref)) bad = bad + 1
      end do
   end do
   if (bad > 0) error stop 'ecp_screen_check: FAILED'
   print '(a)', ' ecp_screen_check: OK'

contains

   pure real(dp) function closed(c)
      real(dp), intent(in) :: c
      closed = PI*sqrt(PI/(A + B + c))/(4*A*B*DA*DB)*(e(DA - DB, c) - e(DA + DB, c))
   end function closed

   ! d closed / dA
   pure real(dp) function slope(c)
      real(dp), intent(in) :: c
      real(dp) :: p
      p = A + B + c
      slope = PI*sqrt(PI/p)/(4*A*B*DA*DB)*(-2*A/p)* &
              ((B*(DA - DB) + c*DA)*e(DA - DB, c) - (B*(DA + DB) + c*DA)*e(DA + DB, c)) - closed(c)/DA
   end function slope

   pure real(dp) function e(x, c)
      real(dp), intent(in) :: x, c
      e = exp(-(A*B*x**2 + c*(A*DA**2 + B*DB**2))/(A + B + c))
   end function e

end program ecp_screen_check
