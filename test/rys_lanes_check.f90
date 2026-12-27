!
! The Rys path several primitive quartets at a time (cint_rys_lanes) against
! the scalar one: a contracted quartet must be the sum over its primitive
! quartets, and a single primitive quartet never goes through the lanes.
!
program rys_lanes_check
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, &
                       PTR_EXP, PTR_COEFF, PTR_COORD
   use cint_envs, only: PTR_ENV_START, PTR_RANGE_OMEGA, PTR_EXPCUTOFF
   use cint_workspace, only: cint_ws
   use cint_2e, only: int2e_cart
   implicit none

   integer, parameter :: LMAX = 4, NAT = 4, NP(0:LMAX) = [3, 3, 2, 2, 2], NC(0:LMAX) = [1, 2, 1, 2, 1]
   real(dp), parameter :: TOL = 1.0e-13_dp, OMEGA(3) = [0.0_dp, 0.3_dp, -0.3_dp]
   integer  :: atm(0:ATM_SLOTS*NAT-1), cbas(0:BAS_SLOTS*(LMAX+1)*NAT-1)
   integer  :: pbas(0:BAS_SLOTS*(LMAX+1)*NAT*3-1)
   real(dp) :: env(0:1023)
   type(cint_ws) :: ws
   integer  :: ia, l, ip, ic, n, m, io, li, lj, lk, ll
   real(dp) :: worst, err

   atm = 0; cbas = 0; pbas = 0; env = 0.0_dp
   env(PTR_EXPCUTOFF) = 200.0_dp
   n = PTR_ENV_START
   do ia = 0, NAT - 1
      atm(ATM_SLOTS*ia + PTR_COORD) = n
      env(n:n+2) = [0.9_dp*ia, 0.4_dp*ia*ia - 0.7_dp, 0.6_dp - 0.5_dp*mod(ia, 3)]
      n = n + 3
      do l = 0, LMAX
         m = BAS_SLOTS*((LMAX+1)*ia + l)
         cbas(m + ATOM_OF) = ia
         cbas(m + ANG_OF) = l
         cbas(m + NPRIM_OF) = NP(l)
         cbas(m + NCTR_OF) = NC(l)
         cbas(m + PTR_EXP) = n
         do ip = 0, NP(l) - 1
            env(n + ip) = (0.4_dp + 0.1_dp*ia + 0.07_dp*l)*2.9_dp**ip
         end do
         n = n + NP(l)
         cbas(m + PTR_COEFF) = n
         do ic = 0, NC(l) - 1
            do ip = 0, NP(l) - 1
               env(n) = 0.8_dp - 0.3_dp*ip + 0.25_dp*ic*(ip - 1) + 0.05_dp*ia
               n = n + 1
            end do
         end do
      end do
   end do
   ! The same primitives as shells of their own, with a coefficient of one.
   env(n) = 1.0_dp
   do ia = 0, NAT - 1
      do l = 0, LMAX
         do ip = 0, NP(l) - 1
            m = BAS_SLOTS*prim(ia, l, ip)
            pbas(m:m+BAS_SLOTS-1) = cbas(BAS_SLOTS*((LMAX+1)*ia + l):BAS_SLOTS*((LMAX+1)*ia + l + 1) - 1)
            pbas(m + PTR_EXP) = pbas(m + PTR_EXP) + ip
            pbas(m + NPRIM_OF) = 1
            pbas(m + NCTR_OF) = 1
            pbas(m + PTR_COEFF) = n
         end do
      end do
   end do

   worst = 0.0_dp
   do io = 1, size(OMEGA)
      env(PTR_RANGE_OMEGA) = OMEGA(io)
      do ll = 0, LMAX
         do lk = 0, LMAX
            do lj = 0, LMAX
               do li = 0, LMAX
                  if (li + lj + lk + ll > 12) cycle
                  call compare([li, lj, lk, ll], err)
                  if (.not. err <= TOL) then
                     print '(a,4i2,a,f5.1,a,es9.1)', ' l =', li, lj, lk, ll, '  omega =', OMEGA(io), '  error', err
                  end if
                  if (.not. err <= worst) worst = err
               end do
            end do
         end do
      end do
   end do
   print '(a,es9.1)', ' largest error, relative to the largest integral of the quartet:', worst
   if (.not. worst <= TOL) error stop 'the lanes do not reproduce the primitive quartets'
   print '(a)', ' PASSED'

contains

   pure integer function prim(ia, l, ip)
      integer, intent(in) :: ia, l, ip
      prim = 3*((LMAX+1)*ia + l) + ip
   end function prim

   subroutine compare(l, err)
      integer,  intent(in)  :: l(0:3)
      real(dp), intent(out) :: err
      integer  :: nf(0:3), d(0:3), sh(0:3), x, i, j, k, m, a, b, c, e, p, q, r, s
      real(dp) :: w
      real(dp), allocatable :: got(:), ref(:,:,:,:), one(:)
      logical  :: ok
      nf = (l + 1)*(l + 2)/2
      d = nf*NC(l)
      do x = 0, 3
         sh(x) = (LMAX+1)*x + l(x)
      end do
      allocate(got(product(d)), ref(d(0), d(1), d(2), d(3)), source=0.0_dp)
      allocate(one(product(nf)))
      ok = int2e_cart(got, d, sh, atm, NAT, cbas, size(cbas)/BAS_SLOTS, env, ws)
      do m = 0, NP(l(3)) - 1
         do k = 0, NP(l(2)) - 1
            do j = 0, NP(l(1)) - 1
               do i = 0, NP(l(0)) - 1
                  ok = int2e_cart(one, nf, [prim(0, l(0), i), prim(1, l(1), j), prim(2, l(2), k), &
                                            prim(3, l(3), m)], atm, NAT, pbas, size(pbas)/BAS_SLOTS, env, ws)
                  do e = 0, NC(l(3)) - 1
                     do c = 0, NC(l(2)) - 1
                        do b = 0, NC(l(1)) - 1
                           do a = 0, NC(l(0)) - 1
                              w = coef(0, l(0), a, i)*coef(1, l(1), b, j)*coef(2, l(2), c, k)*coef(3, l(3), e, m)
                              p = a*nf(0); q = b*nf(1); r = c*nf(2); s = e*nf(3)
                              ref(p+1:p+nf(0), q+1:q+nf(1), r+1:r+nf(2), s+1:s+nf(3)) = &
                                 ref(p+1:p+nf(0), q+1:q+nf(1), r+1:r+nf(2), s+1:s+nf(3)) + w*reshape(one, nf)
                           end do
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
      err = maxval(abs(got - reshape(ref, [product(d)])))/maxval(abs(ref))

   end subroutine compare

   real(dp) function coef(ia, l, c, p)
      integer, intent(in) :: ia, l, c, p
      coef = env(cbas(BAS_SLOTS*((LMAX+1)*ia + l) + PTR_COEFF) + c*NP(l) + p)
   end function coef

end program rys_lanes_check
