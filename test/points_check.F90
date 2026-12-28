!
! The point operators of cint_1e_points, against references that are not the
! code under test:
!   * quadrature: for primitives, the operator written as an integral over
!     Gaussians, 1/r = 2/sqrt(pi) int exp(-u^2 r^2) du, differentiated under the
!     integral, with one-dimensional integrals in quadruple precision.  The
!     gradients come from the raised and lowered shells;
!   * int3c1e_rinv and int3c1e with an s Gaussian on the point, for contracted
!     shells, rank 0 and the plain Gaussian;
!   * for potentials from a density, the matrix with one weight set at a time;
!   * for gradients of contracted shells, differences of the energy.
!
program points_check
   use iso_fortran_env, only: qp => real128
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ANG_OF, NCTR_OF, NPRIM_OF, PTR_EXP, PTR_COEFF, &
                       ATOM_OF, PTR_COORD, cint_cgto_cart, cint_cgto_spheric, cint_cart_comp
   use cint_envs, only: PTR_ENV_START, PTR_RINV_ORIG
   use cint_workspace, only: cint_ws
   use cint_test_systems
   use cint_3c1e, only: int3c1e_cart, int3c1e_sph, int3c1e_rinv_cart, int3c1e_rinv_sph
   use cint_1e_points, only: int1e_points_cart, int1e_points_grad_cart
   use libcint_fortran, only: libcint_1e_points_cart, libcint_1e_points_sph, points_ncomp => libcint_1e_points_ncomp, &
                              libcint_1e_points_pot_cart, libcint_1e_points_pot_sph, &
                              libcint_1e_points_grad_cart, libcint_1e_points_grad_sph
   implicit none

   integer, parameter :: MAXBAS = 200, NATM = 8, NNODE = 48, NPT = 6
   integer, parameter :: BY_QUAD = 1, BY_3C1E = 2, BY_MATRIX = 3, BY_QUAD_GRAD = 4, BY_DIFF = 5
   character(len=24), parameter :: NAMES(5) = [character(len=24) :: "quadrature", "int3c1e, int3c1e_rinv", &
      "potential and matrix", "quadrature, gradients", "energy differences"]
   ! Relative to the size of what is summed, which counts as at least SMALLEST:
   ! with exponents of 1e5 the Cartesian parts of a spherical d are hundreds of
   ! times what is left of them.
   ! The differences are fourth order with a step of 0.0005.
   real(dp), parameter :: TOL(5) = [1.0e-12_dp, 1.0e-12_dp, 1.0e-12_dp, 1.0e-12_dp, 1.0e-7_dp]
   real(dp), parameter :: SMALLEST = 0.1_dp
   ! Powers of the derivatives in the order the module documents.
   integer, parameter :: DPOW(3, 20) = reshape([0,0,0, 1,0,0, 0,1,0, 0,0,1, &
      2,0,0, 1,1,0, 1,0,1, 0,2,0, 0,1,1, 0,0,2, &
      3,0,0, 2,1,0, 2,0,1, 1,2,0, 1,1,1, 1,0,2, 0,3,0, 0,2,1, 0,1,2, 0,0,3], [3, 20])

   integer,  allocatable :: atm(:), bas(:)
   real(dp), allocatable :: env(:)
   integer  :: nbas, iprobe
   type(cint_ws) :: ws
   real(qp) :: node(NNODE), weight(NNODE)
   integer  :: ncmp(5), nbad(5), i
   real(dp) :: worst(5)
   character(len=64) :: wat(5)

   ncmp = 0; nbad = 0; worst = 0.0_dp; wat = "(none)"
   call gauss_legendre()

   call primitives()
   call bases()

   do i = 1, 5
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
      err = abs(ref - val) / max(scal, SMALLEST)
      ncmp(which) = ncmp(which) + 1
      if (.not. err <= TOL(which)) nbad(which) = nbad(which) + 1
      if (.not. err <= worst(which)) then
         worst(which) = err
         wat(which) = label
      end if
   end subroutine compare

   ! ---- primitives against the quadrature -------------------------------

   subroutine primitives()
      real(dp), parameter :: ra(3) = [0.3_dp, -0.2_dp, 0.5_dp], rb(3) = [-0.4_dp, 0.6_dp, 0.1_dp]
      integer,  parameter :: ls(6) = [0, 1, 2, 3, 4, 6]
      real(dp) :: xyz(3, NPT), a(NPT), w(20, NPT), ex(2), scal, gi(3), gj(3), gpt(3, NPT), rgi(3), rgj(3), rgp(3, NPT)
      real(dp), allocatable :: out(:), dens(:)
      real(qp) :: v, g(6)
      integer  :: ili, ilj, li, lj, rank, nfi, nfj, n, nc, p, s, m, shls(0:1), k
      integer  :: nx(0:63, 2), ny(0:63, 2), nz(0:63, 2), pick(3)
      logical  :: hv
      character(len=64) :: label

      allocate(atm(0:2*ATM_SLOTS-1), bas(0:2*BAS_SLOTS-1), env(0:99))
      atm = 0; bas = 0; env = 0.0_dp
      nbas = 2
      atm(PTR_COORD) = 40; env(40:42) = ra
      atm(ATM_SLOTS + PTR_COORD) = 43; env(43:45) = rb
      bas(ATOM_OF) = 0;             bas(BAS_SLOTS + ATOM_OF) = 1
      bas(NPRIM_OF) = 1;            bas(BAS_SLOTS + NPRIM_OF) = 1
      bas(NCTR_OF) = 1;             bas(BAS_SLOTS + NCTR_OF) = 1
      bas(PTR_EXP) = 50;            bas(BAS_SLOTS + PTR_EXP) = 51
      bas(PTR_COEFF) = 52;          bas(BAS_SLOTS + PTR_COEFF) = 53
      ! bare, damped, on a nucleus, sharply damped, far away
      xyz = reshape([0.1_dp, 0.2_dp, -0.3_dp,  0.1_dp, 0.2_dp, -0.3_dp,  ra, &
                     -0.4_dp, 0.6_dp, 0.4_dp,  2.5_dp, -1.0_dp, 1.5_dp,  0.0_dp, 0.0_dp, 1.2_dp], [3, NPT])
      a = [0.0_dp, 1.7_dp, 0.0_dp, 45.0_dp, 0.0_dp, 0.3_dp]
      shls = [0, 1]
      do ili = 1, size(ls)
      do ilj = 1, size(ls)
         li = ls(ili); lj = ls(ilj)
         ex = [0.56_dp + 0.62_dp*li, 0.77_dp + 0.4_dp*lj]
         if (mod(li + lj, 4) == 1) ex(1) = 9.0_dp
         env(50:51) = ex
         env(52:53) = [1.0_dp/sp_factor(li), 1.0_dp/sp_factor(lj)]
         bas(ANG_OF) = li; bas(BAS_SLOTS + ANG_OF) = lj
         call cint_cart_comp(nx(:,1), ny(:,1), nz(:,1), li)
         call cint_cart_comp(nx(:,2), ny(:,2), nz(:,2), lj)
         nfi = (li+1)*(li+2)/2; nfj = (lj+1)*(lj+2)/2
         n = nfi*nfj
         allocate(out(0:n-1), dens(0:n-1))
         do rank = -1, 3
            nc = points_ncomp(rank)
            do p = 1, NPT
               do k = 1, 20
                  w(k, p) = cos(1.3_dp*k + 0.7_dp*p + rank)
               end do
            end do
            write(label, '(A,I0,A,I0,A,I0)') "l ", li, " ", lj, " rank ", rank
            out = 0.0_dp
            hv = int1e_points_cart(out, [nfi, nfj, 1, 1], shls, atm, 2, bas, 2, env, ws, NPT, xyz, a, rank, w(1:nc,:))
            scal = maxval(abs(out))
            pick = [0, n/2, n-1]
            do s = 1, 3
               m = pick(s)
               v = 0.0_qp; rgi = 0.0_dp; rgj = 0.0_dp
               do p = 1, NPT
                  g = reference(ex, [nx(mod(m,nfi),1), ny(mod(m,nfi),1), nz(mod(m,nfi),1)], &
                                [nx(m/nfi,2), ny(m/nfi,2), nz(m/nfi,2)], ra, rb, xyz(:,p), a(p), rank, w(:,p), v)
                  rgi = rgi + real(g(1:3), dp)
                  rgj = rgj + real(g(4:6), dp)
                  rgp(:, p) = real(-g(1:3) - g(4:6), dp)
               end do
               call compare(BY_QUAD, real(v, dp), out(m), scal, label)
               dens = 0.0_dp
               dens(m) = 1.0_dp
               gi = 0.0_dp; gj = 0.0_dp; gpt = 0.0_dp
               hv = int1e_points_grad_cart(gi, gj, gpt, dens, shls, atm, 2, bas, 2, env, ws, &
                                           NPT, xyz, a, rank, w(1:nc,:))
               do k = 1, 3
                  call compare(BY_QUAD_GRAD, rgi(k), gi(k), max(scal, maxval(abs(rgp))), label)
                  call compare(BY_QUAD_GRAD, rgj(k), gj(k), max(scal, maxval(abs(rgp))), label)
                  do p = 1, NPT
                     call compare(BY_QUAD_GRAD, rgp(k,p), gpt(k,p), max(scal, maxval(abs(rgp))), label)
                  end do
               end do
            end do
         end do
         deallocate(out, dens)
      end do
      end do
      deallocate(atm, bas, env)
   end subroutine primitives

   ! What libfint folds into a Cartesian s or p.
   real(dp) function sp_factor(l) result(f)
      integer, intent(in) :: l
      f = 1.0_dp
      if (l == 0) f = 0.282094791773878143_dp
      if (l == 1) f = 0.488602511902919921_dp
   end function sp_factor

   ! One element for one point, added to v, and its derivatives on the two
   ! centres.
   function reference(ex, na, nb, ra, rb, rc, a, rank, w, v) result(g)
      real(dp), intent(in)    :: ex(2), ra(3), rb(3), rc(3), a, w(20)
      integer,  intent(in)    :: na(3), nb(3), rank
      real(qp), intent(inout) :: v
      real(qp) :: g(6), q, u2, f, m(0:3, 3, 3), t(3)
      integer  :: i, x, c, y, s, k
      g = 0.0_qp
      q = sum(real(ex, qp)) + real(a, qp)
      do i = 1, merge(1, NNODE, rank < 0)
         u2 = 0.0_qp; f = 1.0_qp
         if (rank >= 0) then
            u2 = q*node(i)**2/(1.0_qp - node(i)**2)
            f = weight(i) * 2.0_qp/sqrt(acos(-1.0_qp)) * sqrt(q)/sqrt(1.0_qp - node(i)**2)**3
         end if
         ! m(order of the derivative, direction, 1 plain, 2 moved A, 3 moved B)
         do x = 1, 3
            m(:, x, 1) = one_dim(na(x), nb(x), ex, ra(x), rb(x), rc(x), a, u2)
            m(:, x, 2) = 2*real(ex(1), qp)*one_dim(na(x)+1, nb(x), ex, ra(x), rb(x), rc(x), a, u2)
            m(:, x, 3) = 2*real(ex(2), qp)*one_dim(na(x), nb(x)+1, ex, ra(x), rb(x), rc(x), a, u2)
            if (na(x) > 0) m(:, x, 2) = m(:, x, 2) - na(x)*one_dim(na(x)-1, nb(x), ex, ra(x), rb(x), rc(x), a, u2)
            if (nb(x) > 0) m(:, x, 3) = m(:, x, 3) - nb(x)*one_dim(na(x), nb(x)-1, ex, ra(x), rb(x), rc(x), a, u2)
         end do
         do c = 1, points_ncomp(rank)
            do y = 1, 3
               t(y) = m(DPOW(y, c), y, 1)
            end do
            v = v + f*w(c)*product(t)
            do s = 2, 3
               do x = 1, 3
                  do y = 1, 3
                     t(y) = m(DPOW(y, c), y, merge(s, 1, y == x))
                  end do
                  k = 3*(s-2) + x
                  g(k) = g(k) + f*w(c)*product(t)
               end do
            end do
         end do
      end do
   end function reference

   ! int (x-A)^i (x-B)^j exp(-e1 (x-A)^2 - e2 (x-B)^2 - a (x-C)^2) d^n/dx^n exp(-u2 (x-C)^2),
   ! n = 0..3.
   function one_dim(i, j, ex, ax, bx, cx, a, u2) result(m)
      integer,  intent(in) :: i, j
      real(dp), intent(in) :: ex(2), ax, bx, cx, a
      real(qp), intent(in) :: u2
      real(qp) :: m(0:3), e1, e2, e3, s, x0, k, pol(0:i+j+3), mom(0:i+j+3), y(0:3)
      integer  :: n
      e1 = ex(1); e2 = ex(2); e3 = real(a, qp) + u2
      s = e1 + e2 + e3
      x0 = (e1*ax + e2*bx + e3*cx)/s
      k = exp(-e1*(x0-ax)**2 - e2*(x0-bx)**2 - e3*(x0-cx)**2)
      mom = 0.0_qp
      mom(0) = sqrt(acos(-1.0_qp)/s)*k
      do n = 2, i + j + 3, 2
         mom(n) = mom(n-2)*(n-1)/(2*s)
      end do
      pol = 0.0_qp; pol(0) = 1.0_qp
      do n = 1, i
         pol = (x0 - ax)*pol + eoshift(pol, -1)
      end do
      do n = 1, j
         pol = (x0 - bx)*pol + eoshift(pol, -1)
      end do
      do n = 0, 3
         y(n) = sum(pol*mom)              ! moment of (x-C)^n
         pol = (x0 - cx)*pol + eoshift(pol, -1)
      end do
      m(0) = y(0)
      m(1) = -2*u2*y(1)
      m(2) = 4*u2**2*y(2) - 2*u2*y(0)
      m(3) = -8*u2**3*y(3) + 12*u2**2*y(1)
   end function one_dim

   ! Nodes and weights on (0,1).
   subroutine gauss_legendre()
      integer  :: i, k, it
      real(qp) :: x, p0, p1, p2, d
      do i = 1, NNODE
         x = cos(acos(-1.0_qp)*(i - 0.25_qp)/(NNODE + 0.5_qp))
         do it = 1, 12
            p0 = 1.0_qp; p1 = x
            do k = 2, NNODE
               p2 = ((2*k-1)*x*p1 - (k-1)*p0)/k
               p0 = p1; p1 = p2
            end do
            d = NNODE*(x*p1 - p0)/(x**2 - 1.0_qp)
            x = x - p1/d
         end do
         node(i) = 0.5_qp*(1.0_qp + x)
         weight(i) = 1.0_qp/((1.0_qp - x**2)*d**2)
      end do
   end subroutine gauss_legendre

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
         iprobe = nbas
         allocate(atm(0:ATM_SLOTS*(NATM+1)-1), bas(0:BAS_SLOTS*(nbas+1)-1), env(0:size(cenv)+9))
         atm = 0; bas = 0; env = 0.0_dp
         atm(0:ATM_SLOTS*NATM-1) = int(reshape(catm, [ATM_SLOTS*NATM]))
         bas(0:BAS_SLOTS*nbas-1) = int(reshape(cbas(:, 1:nbas), [BAS_SLOTS*nbas]))
         env(0:size(cenv)-1) = cenv
         ! an s Gaussian that sits on the point
         atm(ATM_SLOTS*NATM + PTR_COORD) = size(cenv)
         bas(BAS_SLOTS*iprobe + ATOM_OF) = NATM
         bas(BAS_SLOTS*iprobe + NPRIM_OF) = 1
         bas(BAS_SLOTS*iprobe + NCTR_OF) = 1
         bas(BAS_SLOTS*iprobe + PTR_EXP) = size(cenv) + 3
         bas(BAS_SLOTS*iprobe + PTR_COEFF) = size(cenv) + 4
         env(size(cenv) + 4) = sqrt(16.0_dp*atan(1.0_dp))
         if (which <= n_reference_basis) then
            call sweep(max(1, nbas/6), size(cenv), trim(reference_basis_name(which)))
         else
            call sweep(1, size(cenv), trim(adversarial_name(which - n_reference_basis)))
         end if
         deallocate(atm, bas, env)
      end do
   end subroutine bases

   subroutine sweep(stride, probe, name)
      integer, intent(in) :: stride, probe
      character(len=*), intent(in) :: name
      real(dp) :: xyz(3, NPT), a(NPT), w(20, NPT), pot(20, NPT), scal, e(-2:2), gi(3), gj(3), gpt(3, NPT), step
      real(dp), allocatable :: out(:), ref(:), one(:), dens(:)
      integer  :: i, j, sph, di, dj, dims(0:3), n, p, rank, nc, c, k, x, ia, ja, pt, ntest
      integer  :: ret
      logical  :: hv
      character(len=64) :: label

      do p = 1, NPT
         xyz(:, p) = [0.4_dp*p - 1.0_dp, 0.9_dp - 0.35_dp*p, 0.3_dp*p]
      end do
      xyz(:, 1) = env(atm(PTR_COORD):atm(PTR_COORD)+2)
      a = [0.0_dp, 0.0_dp, 0.9_dp, 30.0_dp, 2.3_dp, 0.0_dp]
      ntest = 0
      do sph = 0, 1
      do j = 0, nbas - 1, stride
      do i = 0, nbas - 1, stride
         di = dim_of(i, sph); dj = dim_of(j, sph)
         dims = [di, dj, 1, 1]
         n = di*dj
         write(label, '(A,A,I0,A,I0,A,I0)') name, " sph ", sph, " shells ", i, " ", j
         allocate(out(0:n-1), ref(0:n-1), one(0:n-1), dens(0:n-1))

         do rank = -1, 0
            ref = 0.0_dp
            scal = 0.0_dp
            do p = 1, NPT
               w(1, p) = 0.4_dp*p - 1.1_dp
               env(probe:probe+2) = xyz(:, p)
               env(probe+3) = a(p)
               env(PTR_RINV_ORIG:PTR_RINV_ORIG+2) = xyz(:, p)
               one = 0.0_dp
               if (rank == 0 .and. sph == 0) then
                  hv = int3c1e_rinv_cart(one, dims, [i, j, iprobe], atm, NATM+1, bas, nbas+1, env, ws)
               else if (rank == 0) then
                  hv = int3c1e_rinv_sph(one, dims, [i, j, iprobe], atm, NATM+1, bas, nbas+1, env, ws)
               else if (sph == 0) then
                  hv = int3c1e_cart(one, dims, [i, j, iprobe], atm, NATM+1, bas, nbas+1, env, ws)
               else
                  hv = int3c1e_sph(one, dims, [i, j, iprobe], atm, NATM+1, bas, nbas+1, env, ws)
               end if
               ref = ref + w(1, p)*one
               scal = scal + maxval(abs(w(1, p)*one))
            end do
            call matrix(out, i, j, sph, xyz, a, rank, w(1:1, :))
            do k = 0, n - 1
               call compare(BY_3C1E, ref(k), out(k), scal, label)
            end do
         end do

         do k = 0, n - 1
            dens(k) = sin(0.8_dp*k + 0.3_dp)
         end do
         do rank = -1, 3
            nc = points_ncomp(rank)
            pot = 0.0_dp
            call potential(pot(1:nc, :), dens, i, j, sph, xyz, a, rank)
            do c = 1, nc, max(1, nc/3)
               do p = 1 + mod(i + j + c, 2), NPT, 2
                  w = 0.0_dp
                  w(c, p) = 1.0_dp
                  call matrix(out, i, j, sph, xyz, a, rank, w(1:nc, :))
                  call compare(BY_MATRIX, dot_product(out, dens), pot(c, p), &
                               sum(abs(out*dens)), label)
               end do
            end do
         end do

         ia = bas(BAS_SLOTS*i + ATOM_OF); ja = bas(BAS_SLOTS*j + ATOM_OF)
         if (ia /= ja .and. ntest < 30) then
            ntest = ntest + 1
            step = 0.0005_dp
            do rank = -1, 3
               nc = points_ncomp(rank)
               do p = 1, NPT
                  do c = 1, 20
                     w(c, p) = cos(1.3_dp*c + 0.7_dp*p + rank)
                  end do
               end do
               ! the difference formula cannot follow a point on the nucleus
               w(:, 1) = 0.0_dp; w(:, 4) = 0.0_dp
               gi = 0.0_dp; gj = 0.0_dp; gpt = 0.0_dp
               if (sph == 0) then
                  ret = libcint_1e_points_grad_cart(gi, gj, gpt, dens, [i, j], atm, NATM, bas, nbas, env, &
                                                     NPT, xyz, a, rank, w(1:nc, :))
               else
                  ret = libcint_1e_points_grad_sph(gi, gj, gpt, dens, [i, j], atm, NATM, bas, nbas, env, &
                                                     NPT, xyz, a, rank, w(1:nc, :))
               end if
               x = 1 + mod(ntest + rank + 1, 3)
               do c = 1, 2
                  pt = atm(ATM_SLOTS*merge(ia, ja, c == 1) + PTR_COORD) + x - 1
                  do k = -2, 2
                     env(pt) = env(pt) + k*step
                     call matrix(out, i, j, sph, xyz, a, rank, w(1:nc, :))
                     env(pt) = env(pt) - k*step
                     e(k) = dot_product(out, dens)
                  end do
                  call compare(BY_DIFF, (e(-2) - 8*e(-1) + 8*e(1) - e(2))/(12*step), merge(gi(x), gj(x), c == 1), &
                               sum(abs(out*dens)), label)
               end do
            end do
         end if
         deallocate(out, ref, one, dens)
      end do
      end do
      end do
   end subroutine sweep

   subroutine matrix(out, i, j, sph, xyz, a, rank, w)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)  :: i, j, sph, rank
      real(dp), intent(in)  :: xyz(:,:), a(:), w(:,:)
      integer :: ret
      out = 0.0_dp
      if (sph == 0) then
         ret = libcint_1e_points_cart(out, [i, j], atm, NATM, bas, nbas, env, NPT, xyz, a, rank, w)
      else
         ret = libcint_1e_points_sph(out, [i, j], atm, NATM, bas, nbas, env, NPT, xyz, a, rank, w)
      end if
   end subroutine matrix

   subroutine potential(pot, dens, i, j, sph, xyz, a, rank)
      real(dp), intent(inout) :: pot(:,:)
      integer,  intent(in)    :: i, j, sph, rank
      real(dp), intent(in)    :: dens(0:), xyz(:,:), a(:)
      integer :: ret
      if (sph == 0) then
         ret = libcint_1e_points_pot_cart(pot, dens, [i, j], atm, NATM, bas, nbas, env, NPT, xyz, a, rank)
      else
         ret = libcint_1e_points_pot_sph(pot, dens, [i, j], atm, NATM, bas, nbas, env, NPT, xyz, a, rank)
      end if
   end subroutine potential

   integer function dim_of(i, sph) result(d)
      integer, intent(in) :: i, sph
      if (sph == 1) then
         d = cint_cgto_spheric(i, bas)
      else
         d = cint_cgto_cart(i, bas)
      end if
   end function dim_of

end program points_check
