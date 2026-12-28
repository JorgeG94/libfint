!
! The solid-harmonic moments of cint_1e_moments, against
!   * the harmonics multiplied out into powers of x, y, z, whose moments are
!     products of one-dimensional integrals, all in quadruple precision: every
!     component to order 15, a sample of them at 30 and 45;
!   * int1e_r, int1e_rr and int1e_rrr, for contracted shells.
!
program moments_check
   use iso_fortran_env, only: qp => real128
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ANG_OF, NCTR_OF, NPRIM_OF, PTR_EXP, PTR_COEFF, &
                       ATOM_OF, PTR_COORD, cint_cgto_cart, cint_cgto_spheric, cint_cart_comp
   use cint_envs, only: PTR_ENV_START, PTR_COMMON_ORIG
   use cint_workspace, only: cint_ws
   use cint_test_systems
   use cint_gen_intor1, only: int1e_r_cart, int1e_r_sph, int1e_rr_cart, int1e_rr_sph, int1e_rrr_cart, int1e_rrr_sph
   use libcint_fortran, only: libcint_1e_moments_cart, libcint_1e_moments_sph, libcint_solid_harmonics
   implicit none

   integer, parameter :: MAXBAS = 200, NATM = 8, LTOP = 45
   integer, parameter :: BY_POWERS = 1, BY_INT1E = 2, BY_VALUE = 3
   character(len=20), parameter :: NAMES(3) = [character(len=20) :: "powers", "int1e_r, _rr, _rrr", "values at a point"]
   ! relative to the largest component of the same order in the block, and the
   ! int1e ones to the largest power as well
   real(dp), parameter :: TOL = 1.0e-12_dp
   integer,  allocatable :: atm(:), bas(:)
   real(dp), allocatable :: env(:)
   integer  :: nbas, ncmp(3), nbad(3), i
   real(dp) :: worst(3)
   character(len=64) :: wat(3)

   ncmp = 0; nbad = 0; worst = 0.0_dp; wat = "(none)"
   call primitives()
   call bases()
   do i = 1, 3
      print '(2X,A,A,I0,A,ES9.2,3A,I0)', NAMES(i), " values ", ncmp(i), "  worst ", worst(i), &
         " at ", trim(wat(i)), "  over tolerance ", nbad(i)
   end do
   if (any(nbad > 0) .or. any(ncmp == 0)) stop 1
   print '(A)', "  RESULT: PASS"

contains

   subroutine compare(which, ref, val, scal, label)
      integer,  intent(in) :: which
      real(dp), intent(in) :: ref, val, scal
      character(len=*), intent(in) :: label
      real(dp) :: err
      err = abs(ref - val) / max(scal, tiny(1.0_dp))
      ncmp(which) = ncmp(which) + 1
      if (.not. err <= TOL) nbad(which) = nbad(which) + 1
      if (.not. err <= worst(which)) then
         worst(which) = err
         wat(which) = label
      end if
   end subroutine compare

   subroutine primitives()
      real(dp), parameter :: ra(3) = [0.3_dp, -0.2_dp, 0.5_dp], rb(3) = [-0.4_dp, 0.6_dp, 0.1_dp]
      integer,  parameter :: PAIRS(2, 8) = reshape([0,0, 1,0, 1,1, 2,1, 0,3, 2,2, 4,3, 6,6], [2, 8])
      integer,  parameter :: NSH = 6
      integer  :: atoms(0:2*ATM_SLOTS-1), shells(0:2*BAS_SLOTS-1), li, lj, nfi, nfj, n, l, m, k, e, s, ip, ret, top, step
      integer  :: nx(0:63, 2), ny(0:63, 2), nz(0:63, 2), el(NSH)
      real(dp) :: rc(3), en(0:99), ex(2), scal(NSH), u((LTOP+1)**2)
      real(dp), allocatable :: out(:,:)
      real(qp), allocatable :: pol(:,:,:), mx(:,:,:)
      real(qp) :: v(-LTOP:LTOP, NSH), point
      character(len=64) :: label

      atoms = 0; shells = 0; en = 0.0_dp
      atoms(PTR_COORD) = 40; en(40:42) = ra
      atoms(ATM_SLOTS + PTR_COORD) = 43; en(43:45) = rb
      shells(BAS_SLOTS + ATOM_OF) = 1
      shells([NPRIM_OF, NCTR_OF, BAS_SLOTS + NPRIM_OF, BAS_SLOTS + NCTR_OF]) = 1
      shells([PTR_EXP, BAS_SLOTS + PTR_EXP, PTR_COEFF, BAS_SLOTS + PTR_COEFF]) = [50, 51, 52, 53]
      call libcint_solid_harmonics(rb, LTOP, u)
      do ip = 1, size(PAIRS, 2)
         li = PAIRS(1, ip); lj = PAIRS(2, ip)
         ex = [0.56_dp + 0.62_dp*li, 0.77_dp + 0.4_dp*lj]
         en(50:51) = ex
         en(52:53) = [1.0_dp/sp_factor(li), 1.0_dp/sp_factor(lj)]
         shells(ANG_OF) = li; shells(BAS_SLOTS + ANG_OF) = lj
         call cint_cart_comp(nx(:,1), ny(:,1), nz(:,1), li)
         call cint_cart_comp(nx(:,2), ny(:,2), nz(:,2), lj)
         nfi = (li+1)*(li+2)/2; nfj = (lj+1)*(lj+2)/2
         n = nfi*nfj
         el = [(mod((n*k)/NSH, n), k = 0, NSH - 1)]
         ! At order 45 the powers cancel to all their digits about a centre
         ! inside the shells, so that order is taken about a distant one.
         top = merge(LTOP, 15, ip == 1 .or. ip == 4)
         rc = merge([4.0_dp, -3.0_dp, 5.0_dp], [0.1_dp, 0.2_dp, -0.3_dp], top == LTOP)
         allocate(out(0:n-1, 0:(top+1)**2-1))
         ret = libcint_1e_moments_cart(out, [0, 1], atoms, 2, shells, 2, en, rc, top)
         allocate(mx(0:top, 3, NSH))
         do e = 1, NSH
            mx(:, 1, e) = one_dim(nx(mod(el(e),nfi),1), nx(el(e)/nfi,2), ex, ra(1), rb(1), rc(1), top)
            mx(:, 2, e) = one_dim(ny(mod(el(e),nfi),1), ny(el(e)/nfi,2), ex, ra(2), rb(2), rc(2), top)
            mx(:, 3, e) = one_dim(nz(mod(el(e),nfi),1), nz(el(e)/nfi,2), ex, ra(3), rb(3), rc(3), top)
         end do
         do l = 0, top
            if (l > 15 .and. l /= 30 .and. l /= LTOP) cycle
            write(label, '(A,I0,A,I0,A,I0)') "l ", li, " ", lj, " order ", l
            step = merge(1, l/6, l <= 15)
            v = 0.0_qp
            allocate(pol(0:l, 0:l, 0:l))
            do m = -l, l, step
               call harmonic(l, m, pol)
               do e = 1, NSH
                  do s = 0, l
                     do k = 0, l - s
                        v(m, e) = v(m, e) + pol(l-s-k, k, s)*mx(l-s-k, 1, e)*mx(k, 2, e)*mx(s, 3, e)
                     end do
                  end do
               end do
               if (ip == 1) then
                  point = 0.0_qp
                  do s = 0, l
                     do k = 0, l - s
                        point = point + pol(l-s-k, k, s)*real(rb(1), qp)**(l-s-k)*real(rb(2), qp)**k*real(rb(3), qp)**s
                     end do
                  end do
                  call compare(BY_VALUE, real(point, dp), u(l*l+l+m+1), &
                               maxval(abs(u(l*l+1:(l+1)**2))), label)
               end if
            end do
            deallocate(pol)
            do e = 1, NSH
               scal(e) = real(maxval(abs(v(-l:l:step, e))), dp)
               do m = -l, l, step
                  call compare(BY_POWERS, real(v(m, e), dp), out(el(e), l*l+l+m), scal(e), label)
               end do
            end do
         end do
         deallocate(out, mx)
      end do
   end subroutine primitives

   ! The coefficients of U_lm on x^a y^b z^c, a + b + c = l:  (x+iy)^m/(2m)!!
   ! raised in l by U_l = ((2l-1) z U_l-1 - r^2 U_l-2)/(l^2 - m^2).
   subroutine harmonic(l, m, pol)
      integer,  intent(in)  :: l, m
      real(qp), intent(out) :: pol(0:l, 0:l, 0:l)
      real(qp) :: one(0:l, 0:l, 0:l), two(0:l, 0:l, 0:l), f
      integer  :: a, k
      a = abs(m)
      one = 0.0_qp; two = 0.0_qp
      f = 1.0_qp
      do k = 1, a
         f = f/(2*k)
      end do
      do k = 0, a
         ! i^k: 1, i, -1, -i
         if (m >= 0 .and. mod(k, 2) == 0) one(a-k, k, 0) = f*(1 - mod(k, 4))
         if (m < 0 .and. mod(k, 2) == 1) one(a-k, k, 0) = f*(2 - mod(k, 4))
         f = f*(a - k)/(k + 1)
      end do
      do k = a + 1, l
         pol = (2*k-1)*eoshift(one, -1, dim=3) - eoshift(two, -2, dim=1) - eoshift(two, -2, dim=2) - eoshift(two, -2, dim=3)
         two = one
         one = pol/((k-a)*(k+a))
      end do
      pol = one
   end subroutine harmonic

   ! int (x-A)^i (x-B)^j (x-C)^n exp(-e1 (x-A)^2 - e2 (x-B)^2), n = 0..top.
   function one_dim(i, j, ex, ax, bx, cx, top) result(y)
      integer,  intent(in) :: i, j, top
      real(dp), intent(in) :: ex(2), ax, bx, cx
      real(qp) :: y(0:top), e1, e2, s, x0, pol(0:i+j+top), mom(0:i+j+top)
      integer  :: n
      e1 = ex(1); e2 = ex(2)
      s = e1 + e2
      x0 = (e1*ax + e2*bx)/s
      mom = 0.0_qp
      mom(0) = sqrt(acos(-1.0_qp)/s) * exp(-e1*(x0-ax)**2 - e2*(x0-bx)**2)
      do n = 2, i + j + top, 2
         mom(n) = mom(n-2)*(n-1)/(2*s)
      end do
      pol = 0.0_qp; pol(0) = 1.0_qp
      do n = 1, i
         pol = (x0 - ax)*pol + eoshift(pol, -1)
      end do
      do n = 1, j
         pol = (x0 - bx)*pol + eoshift(pol, -1)
      end do
      do n = 0, top
         y(n) = sum(pol*mom)
         pol = (x0 - cx)*pol + eoshift(pol, -1)
      end do
   end function one_dim

   ! What libfint folds into a Cartesian s or p.
   real(dp) function sp_factor(l) result(f)
      integer, intent(in) :: l
      f = 1.0_dp
      if (l == 0) f = 0.282094791773878143_dp
      if (l == 1) f = 0.488602511902919921_dp
   end function sp_factor

   ! ---- contracted shells ----------------------------------------------

   subroutine bases()
      integer(4), allocatable :: catm(:,:), cbas(:,:)
      real(dp),   allocatable :: cenv(:)
      integer(4) :: coff, cnbas, cnatm
      integer :: which

      allocate(catm(ATM_SLOTS, NATM), cbas(BAS_SLOTS, MAXBAS), cenv(20000))
      do which = 1, n_reference_basis + n_adversarial
         catm = 0; cbas = 0; cenv = 0.0_dp
         if (which <= n_reference_basis) then
            coff = PTR_ENV_START
            call setup_c2h6_geometry(catm, cenv, coff)
            call setup_reference_basis(which, cbas, cenv, cnbas, coff)
         else
            call setup_adversarial(which - n_reference_basis, catm, cnatm, cbas, cnbas, cenv)
         end if
         nbas = cnbas
         allocate(atm(0:ATM_SLOTS*NATM-1), bas(0:BAS_SLOTS*nbas-1), env(0:size(cenv)-1))
         atm = int(reshape(catm, [ATM_SLOTS*NATM]))
         bas = int(reshape(cbas(:, 1:nbas), [BAS_SLOTS*nbas]))
         env = cenv
         if (which <= n_reference_basis) then
            call sweep(max(1, nbas/12), trim(reference_basis_name(which)))
         else
            call sweep(1, trim(adversarial_name(which - n_reference_basis)))
         end if
         deallocate(atm, bas, env)
      end do
   end subroutine bases

   subroutine sweep(stride, name)
      integer, intent(in) :: stride
      character(len=*), intent(in) :: name
      real(dp), parameter :: rc(3) = [0.7_dp, -0.4_dp, 1.1_dp]
      real(dp), allocatable :: out(:,:), r(:,:), rr(:,:), rrr(:,:), flat(:)
      real(dp) :: ref(0:15), scal(0:3)
      integer  :: i, j, sph, n, ret, dims(0:3), k, l, m, c
      type(cint_ws) :: ws
      logical :: hv
      character(len=64) :: label

      env(PTR_COMMON_ORIG:PTR_COMMON_ORIG+2) = rc
      do sph = 0, 1
      do j = 0, nbas - 1, stride
      do i = 0, nbas - 1, stride
         dims = 1
         if (sph == 1) then
            dims(0:1) = [cint_cgto_spheric(i, bas), cint_cgto_spheric(j, bas)]
         else
            dims(0:1) = [cint_cgto_cart(i, bas), cint_cgto_cart(j, bas)]
         end if
         n = product(dims)
         write(label, '(A,A,I0,A,I0,A,I0)') name, " sph ", sph, " shells ", i, " ", j
         allocate(out(n, 0:15), r(n, 3), rr(n, 9), rrr(n, 27), flat(27*n))
         out = 0.0_dp; flat = 0.0_dp
         if (sph == 1) then
            ret = libcint_1e_moments_sph(out, [i, j], atm, NATM, bas, nbas, env, rc, 3)
            hv = int1e_r_sph(flat, dims, [i, j], atm, NATM, bas, nbas, env, ws)
            r = reshape(flat, [n, 3])
            hv = int1e_rr_sph(flat, dims, [i, j], atm, NATM, bas, nbas, env, ws)
            rr = reshape(flat, [n, 9])
            hv = int1e_rrr_sph(flat, dims, [i, j], atm, NATM, bas, nbas, env, ws)
            rrr = reshape(flat, [n, 27])
         else
            ret = libcint_1e_moments_cart(out, [i, j], atm, NATM, bas, nbas, env, rc, 3)
            hv = int1e_r_cart(flat, dims, [i, j], atm, NATM, bas, nbas, env, ws)
            r = reshape(flat, [n, 3])
            hv = int1e_rr_cart(flat, dims, [i, j], atm, NATM, bas, nbas, env, ws)
            rr = reshape(flat, [n, 9])
            hv = int1e_rrr_cart(flat, dims, [i, j], atm, NATM, bas, nbas, env, ws)
            rrr = reshape(flat, [n, 27])
         end if
         do k = 1, n
            ! each written out from its definition
            ref(1:3) = [r(k,2)/2, r(k,3), r(k,1)/2]
            associate (xx => rr(k,1), xy => rr(k,2), xz => rr(k,3), yy => rr(k,5), yz => rr(k,6), zz => rr(k,9))
               ref(4:8) = [xy/4, yz/2, (2*zz - xx - yy)/4, xz/2, (xx - yy)/8]
            end associate
            associate (xxx => rrr(k,1), xxy => rrr(k,2), xxz => rrr(k,3), xyy => rrr(k,5), xyz => rrr(k,6), &
                       xzz => rrr(k,9), yyy => rrr(k,14), yyz => rrr(k,15), yzz => rrr(k,18), zzz => rrr(k,27))
               ref(9:15) = [(3*xxy - yyy)/48, xyz/4, (4*yzz - xxy - yyy)/16, (2*zzz - 3*xxz - 3*yyz)/12, &
                            (4*xzz - xxx - xyy)/16, (xxz - yyz)/8, (xxx - 3*xyy)/48]
            end associate
            scal(1:3) = max([maxval(abs(r)), maxval(abs(rr)), maxval(abs(rrr))], 1.0e-3_dp)
            do l = 1, 3
               do m = -l, l
                  c = l*l + l + m
                  call compare(BY_INT1E, ref(c), out(k, c), scal(l), label)
               end do
            end do
         end do
         deallocate(out, r, rr, rrr, flat)
      end do
      end do
      end do
   end subroutine sweep

end program moments_check
