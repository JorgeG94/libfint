!
! Overlap and kinetic energy integrals in binary128, for bases so close to
! linearly dependent that double precision cannot diagonalise their overlap.
!
! Exponents, coefficients and centres are taken as the exact values of the
! doubles in env, and everything after them is quadruple: the contraction, the
! factors of s and p shells and the coefficients of the spherical functions,
! which are the ones cint_cart2sph holds in double.  Nothing is screened, since
! a term the double precision integrals may drop still shows here.
!
! The numbers are type(quad) of cint_quad, the sixteen bytes of a binary128,
! so that compilers without that kind build this too.  With it,
! transfer(q, 0.0_real128) is the value.
!
! One-dimensional overlaps from Obara and Saika, J. Chem. Phys. 84, 3963
! (1986), S(i,j) of (x-A)^i and (x-B)^j; and with
! -1/2 d^2/dx^2 (x-B)^j exp(-b (x-B)^2) written out,
!
!    T(i,j) = b (2j+1) S(i,j) - 2 b^2 S(i,j+2) - j (j-1)/2 S(i,j-2)
!
module cint_1e_quad
   use cint_const, only: dp
   use cint_quad,  only: quad, quad_from, quad_from3, operator(+), operator(-), operator(*), operator(/), &
                         operator(==), assignment(=), sqrt, exp
   use cint_bas,   only: ATM_SLOTS, BAS_SLOTS, ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, PTR_EXP, PTR_COEFF, &
                         PTR_COORD, cint_cart_comp
   implicit none
   private

   public :: int1e_ovlp_quad_cart, int1e_ovlp_quad_sph, int1e_kin_quad_cart, int1e_kin_quad_sph

contains

   ! out(functions of i, functions of j), contractions outside components as in
   ! every other integral here.
   subroutine int1e_ovlp_quad_cart(out, shls, atm, bas, env)
      type(quad), intent(out) :: out(0:*)
      integer,    intent(in)  :: shls(0:1), atm(0:*), bas(0:*)
      real(dp),   intent(in)  :: env(0:*)
      call quad_drv(.true., .false., out, shls, atm, bas, env)
   end subroutine int1e_ovlp_quad_cart

   subroutine int1e_ovlp_quad_sph(out, shls, atm, bas, env)
      type(quad), intent(out) :: out(0:*)
      integer,    intent(in)  :: shls(0:1), atm(0:*), bas(0:*)
      real(dp),   intent(in)  :: env(0:*)
      call quad_drv(.false., .false., out, shls, atm, bas, env)
   end subroutine int1e_ovlp_quad_sph

   subroutine int1e_kin_quad_cart(out, shls, atm, bas, env)
      type(quad), intent(out) :: out(0:*)
      integer,    intent(in)  :: shls(0:1), atm(0:*), bas(0:*)
      real(dp),   intent(in)  :: env(0:*)
      call quad_drv(.true., .true., out, shls, atm, bas, env)
   end subroutine int1e_kin_quad_cart

   subroutine int1e_kin_quad_sph(out, shls, atm, bas, env)
      type(quad), intent(out) :: out(0:*)
      integer,    intent(in)  :: shls(0:1), atm(0:*), bas(0:*)
      real(dp),   intent(in)  :: env(0:*)
      call quad_drv(.false., .true., out, shls, atm, bas, env)
   end subroutine int1e_kin_quad_sph

   subroutine quad_drv(cart, kinetic, out, shls, atm, bas, env)
      logical,    intent(in)  :: cart, kinetic
      type(quad), intent(out) :: out(0:*)
      integer,    intent(in)  :: shls(0:1), atm(0:*), bas(0:*)
      real(dp),   intent(in)  :: env(0:*)
      integer :: x, b, l(0:1), np(0:1), nc(0:1), ex(0:1), co(0:1), r(0:1), nf(0:1)
      do x = 0, 1
         b = BAS_SLOTS*shls(x)
         l(x) = bas(b + ANG_OF)
         np(x) = bas(b + NPRIM_OF)
         nc(x) = bas(b + NCTR_OF)
         ex(x) = bas(b + PTR_EXP)
         co(x) = bas(b + PTR_COEFF)
         r(x) = atm(ATM_SLOTS*bas(b + ATOM_OF) + PTR_COORD)
         nf(x) = merge((l(x)+1)*(l(x)+2)/2, 2*l(x) + 1, cart)
      end do
      call shell_pair(cart, kinetic, l(0), l(1), np(0), np(1), nc(0), nc(1), env(r(0):r(0)+2), env(r(1):r(1)+2), &
                      env(ex(0):ex(0)+np(0)-1), env(ex(1):ex(1)+np(1)-1), env(co(0):co(0)+np(0)*nc(0)-1), &
                      env(co(1):co(1)+np(1)*nc(1)-1), nf(0), nf(1), out)
   end subroutine quad_drv

   subroutine shell_pair(cart, kinetic, li, lj, npi, npj, nci, ncj, ri, rj, ai, aj, ci, cj, di, dj, out)
      logical,    intent(in)  :: cart, kinetic
      integer,    intent(in)  :: li, lj, npi, npj, nci, ncj, di, dj
      real(dp),   intent(in)  :: ri(3), rj(3), ai(npi), aj(npj), ci(npi, nci), cj(npj, ncj)
      type(quad), intent(out) :: out(0:di-1, nci, 0:dj-1, ncj)
      integer    :: nxi(3, 0:(li+1)*(li+2)/2-1), nxj(3, 0:(lj+1)*(lj+2)/2-1)
      type(quad) :: s(0:li, 0:lj+2, 3), t(0:li, 0:lj, 3), v, f, p, d2
      type(quad) :: acc(0:(li+1)*(li+2)/2-1, 0:(lj+1)*(lj+2)/2-1, nci, ncj)
      type(quad) :: ti(0:(li+1)*(li+2)/2-1, 0:2*li), tj(0:(lj+1)*(lj+2)/2-1, 0:2*lj)
      type(quad) :: b(0:(li+1)*(li+2)/2-1, 0:dj-1), pi, zero
      integer    :: ip, jp, ic, jc, i, j, k, x, nfi, nfj

      zero = 0.0_dp
      pi = quad_from3(3.141592653589793116_dp, 1.2246467991473532e-16_dp, -2.9947698097183397e-33_dp)
      nfi = (li+1)*(li+2)/2; nfj = (lj+1)*(lj+2)/2
      call cint_cart_comp(nxi(1, :), nxi(2, :), nxi(3, :), li)
      call cint_cart_comp(nxj(1, :), nxj(2, :), nxj(3, :), lj)
      d2 = zero
      do x = 1, 3
         v = quad_from(ri(x)) - rj(x)
         d2 = d2 + v*v
      end do

      acc = 0.0_dp
      do jp = 1, npj
         do ip = 1, npi
            p = quad_from(ai(ip)) + aj(jp)
            f = quad_from(ai(ip))*aj(jp)/p
            v = pi/p
            f = exp(-(f*d2)) * v*sqrt(v)
            do x = 1, 3
               call line(li, lj + 2, ai(ip), aj(jp), ri(x), rj(x), p, s(:, :, x))
            end do
            if (kinetic) then
               do x = 1, 3
                  do j = 0, lj
                     do i = 0, li
                        v = quad_from(aj(jp))*real(2*j+1, dp)*s(i, j, x) &
                            - quad_from(aj(jp))*aj(jp)*2.0_dp*s(i, j+2, x)
                        if (j > 1) v = v - s(i, j-2, x)*real(j*(j-1)/2, dp)
                        t(i, j, x) = v
                     end do
                  end do
               end do
            end if
            do j = 0, nfj - 1
               do i = 0, nfi - 1
                  associate (a => nxi(:, i), c => nxj(:, j))
                     if (kinetic) then
                        v = t(a(1), c(1), 1)*s(a(2), c(2), 2)*s(a(3), c(3), 3) &
                          + s(a(1), c(1), 1)*t(a(2), c(2), 2)*s(a(3), c(3), 3) &
                          + s(a(1), c(1), 1)*s(a(2), c(2), 2)*t(a(3), c(3), 3)
                     else
                        v = s(a(1), c(1), 1)*s(a(2), c(2), 2)*s(a(3), c(3), 3)
                     end if
                  end associate
                  v = v*f
                  do jc = 1, ncj
                     do ic = 1, nci
                        acc(i, j, ic, jc) = acc(i, j, ic, jc) + quad_from(ci(ip, ic))*cj(jp, jc)*v
                     end do
                  end do
               end do
            end do
         end do
      end do

      f = sp_factor(li, pi)*sp_factor(lj, pi)
      if (.not. cart) then
         if (li > 1) call to_spherical(li, pi, ti)
         if (lj > 1) call to_spherical(lj, pi, tj)
      end if
      do jc = 1, ncj
         do ic = 1, nci
            if (cart .or. lj < 2) then
               b = acc(:, :, ic, jc)
            else
               b = zero
               do j = 0, dj - 1
                  do k = 0, nfj - 1
                     if (tj(k, j) == 0.0_dp) cycle
                     b(:, j) = b(:, j) + tj(k, j)*acc(:, k, ic, jc)
                  end do
               end do
            end if
            do j = 0, dj - 1
               do i = 0, di - 1
                  if (cart .or. li < 2) then
                     v = b(i, j)
                  else
                     v = zero
                     do k = 0, nfi - 1
                        v = v + ti(k, i)*b(k, j)
                     end do
                  end if
                  out(i, ic, j, jc) = v*f
               end do
            end do
         end do
      end do
   end subroutine shell_pair

   ! S(i,j) of one direction, without the factor all of them share.
   pure subroutine line(li, lj, ai, aj, a, b, p, s)
      integer,    intent(in)  :: li, lj
      real(dp),   intent(in)  :: ai, aj, a, b
      type(quad), intent(in)  :: p
      type(quad), intent(out) :: s(0:li, 0:lj)
      type(quad) :: ab, pa, pb, half
      integer    :: i, j
      ab = quad_from(b) - a
      pa = quad_from(aj)*ab/p
      pb = -(quad_from(ai)*ab/p)
      half = quad_from(0.5_dp)/p
      s(0, 0) = 1.0_dp
      do i = 1, li
         s(i, 0) = pa*s(i-1, 0)
         if (i > 1) s(i, 0) = s(i, 0) + half*real(i-1, dp)*s(i-2, 0)
      end do
      do j = 1, lj
         do i = 0, li
            s(i, j) = pb*s(i, j-1)
            if (i > 0) s(i, j) = s(i, j) + half*real(i, dp)*s(i-1, j-1)
            if (j > 1) s(i, j) = s(i, j) + half*real(j-1, dp)*s(i, j-2)
         end do
      end do
   end subroutine line

   ! What s and p shells carry in place of a transformation.
   pure type(quad) function sp_factor(l, pi) result(f)
      integer,    intent(in) :: l
      type(quad), intent(in) :: pi
      f = 1.0_dp
      if (l <= 1) f = sqrt(quad_from(real(2*l+1, dp))/(pi*4.0_dp))
   end function sp_factor

   ! Real solid harmonics of order l, normalised on the sphere, m = -l..l, on
   ! the Cartesian components: (x+iy)^|m| raised in l by
   ! U_k = ((2k-1) z U_k-1 - r^2 U_k-2)/(k^2 - m^2).
   pure subroutine to_spherical(l, pi, t)
      integer,    intent(in)  :: l
      type(quad), intent(in)  :: pi
      type(quad), intent(out) :: t(0:(l+1)*(l+2)/2-1, 0:2*l)
      type(quad) :: u(0:l, 0:l), v(0:l, 0:l), w(0:l, 0:l), f   ! on x^a y^b, z to the rest
      integer    :: m, a, b, k, n
      do m = -l, l
         n = abs(m)
         u = 0.0_dp
         v = 0.0_dp
         f = 1.0_dp
         do k = 1, n
            f = f/real(2*k, dp)
         end do
         do k = 0, n
            if (mod(k, 2) == merge(0, 1, m >= 0)) then
               u(n-k, k) = f
               if (mod(k, 4) > 1) u(n-k, k) = -f
            end if
            f = f*real(n-k, dp)/real(k+1, dp)
         end do
         do k = n + 1, l
            do b = 0, k
               do a = 0, k - b
                  w(a, b) = 0.0_dp
                  if (a + b < k) w(a, b) = u(a, b)*real(2*k-1, dp)
                  if (a + b < k - 1) w(a, b) = w(a, b) - v(a, b)
                  if (a > 1) w(a, b) = w(a, b) - v(a-2, b)
                  if (b > 1) w(a, b) = w(a, b) - v(a, b-2)
                  w(a, b) = w(a, b)/real((k-n)*(k+n), dp)
               end do
            end do
            v = u
            do b = 0, k
               u(0:k-b, b) = w(0:k-b, b)
            end do
         end do
         ! sqrt((2l+1)/4pi (l-m)! (l+m)! (2 if m /= 0))
         f = quad_from(real((2*l+1)*merge(1, 2, m == 0), dp))/(pi*4.0_dp)
         do k = 2, l + n
            f = f*real(k, dp)
            if (k <= l - n) f = f*real(k, dp)
         end do
         f = sqrt(f)
         k = 0
         do a = l, 0, -1
            do b = l - a, 0, -1
               t(k, m+l) = f*u(a, b)
               k = k + 1
            end do
         end do
      end do
   end subroutine to_spherical

end module cint_1e_quad
