!
! The quadruple-precision overlap and kinetic energy.
!   * primitives against numbers from a closed form evaluated with 80 decimal
!     digits, the kinetic energy there as half the overlap of the gradients;
!   * a spherical shell with itself: orthogonal, and the radial integral on the
!     diagonal, which checks the transformation beyond double precision;
!   * a contracted block against the sum of its primitives;
!   * all of it against int1e_ovlp and int1e_kin in double precision.
!
program quad_1e_check
   use iso_fortran_env, only: qp => real128
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ANG_OF, NCTR_OF, NPRIM_OF, PTR_EXP, PTR_COEFF, &
                       ATOM_OF, PTR_COORD, cint_cgto_spheric, cint_cart_comp
   use cint_envs, only: PTR_ENV_START
   use cint_workspace, only: cint_ws
   use cint_test_systems
   use cint_1e, only: int1e_ovlp_sph
   use cint_gen_intor1, only: int1e_kin_sph
   use libcint_fortran, only: libcint_quad, libcint_1e_ovlp_quad_cart, libcint_1e_ovlp_quad_sph, &
                              libcint_1e_kin_quad_cart, libcint_1e_kin_quad_sph
   implicit none

   integer, parameter :: MAXBAS = 200, NATM = 8
   integer, parameter :: BY_DIGITS = 1, BY_ORTHO = 2, BY_PRIMS = 3, BY_DOUBLE = 4
   character(len=16), parameter :: NAMES(4) = [character(len=16) :: "80 digits", "orthogonality", &
      "primitives", "double precision"]
   real(qp), parameter :: TOL(4) = [1.0e-31_qp, 1.0e-32_qp, 1.0e-32_qp, 1.0e-13_qp]
   real(dp), parameter :: ra(3) = [0.3_dp, -0.2_dp, 0.5_dp], rb(3) = [-0.4_dp, 0.6_dp, 0.1_dp]
   integer  :: ncmp(4), nbad(4), i
   real(qp) :: worst(4)
   character(len=64) :: wat(4)

   ncmp = 0; nbad = 0; worst = 0.0_qp; wat = "(none)"
   call digits()
   call shells()
   call bases()
   do i = 1, 4
      print '(2X,A,A,I0,A,ES9.2,3A,I0)', NAMES(i), " values ", ncmp(i), "  worst ", worst(i), &
         " at ", trim(wat(i)), "  over tolerance ", nbad(i)
   end do
   if (any(nbad > 0) .or. any(ncmp == 0)) stop 1
   print '(A)', "  RESULT: PASS"

contains

   subroutine compare(which, ref, val, scal, label)
      integer,  intent(in) :: which
      real(qp), intent(in) :: ref, val, scal
      character(len=*), intent(in) :: label
      real(qp) :: err
      err = abs(ref - val) / max(scal, tiny(1.0_qp))
      ncmp(which) = ncmp(which) + 1
      if (.not. err <= TOL(which)) nbad(which) = nbad(which) + 1
      if (.not. err <= worst(which)) then
         worst(which) = err
         wat(which) = label
      end if
   end subroutine compare

   elemental real(qp) function value(q)
      type(libcint_quad), intent(in) :: q
      value = transfer(q, 0.0_qp)
   end function value

   subroutine digits()
      call one_case(0.56_dp, [0, 0, 0], 0.77_dp, [0, 0, 0], 1, &
                    2.389525561669989753200020781070755659e0_qp, &
                    1.676112199000200937402907516776201767e0_qp)
      call one_case(150000000.0_dp, [0, 0, 0], 0.77_dp, [0, 0, 0], 1, &
                    1.122543580086102795926426155127937712e-12_qp, &
                    8.759409656437553866091621904800521349e-13_qp)
      call one_case(150000000.0_dp, [0, 0, 0], 250000000.0_dp, [0, 0, 0], 0, &
                    6.960409996039634806606022477648544628e-13_qp, &
                    1.957615311386147289357943821838653176e-4_qp)
      call one_case(300000000.0_dp, [1, 0, 0], 0.05_dp, [0, 1, 0], 1, &
                    9.377081901597699183464594054058937000e-23_qp, &
                    3.221496486767054012177819309430147555e-23_qp)
      call one_case(1.8_dp, [2, 0, 0], 1.39_dp, [1, 0, 0], 1, &
                    1.080465110656073984190867085982140630e-3_qp, &
                    -3.645548634764549383770266684482715365e-2_qp)
      call one_case(1.8_dp, [1, 1, 0], 2.01_dp, [0, 1, 1], 1, &
                    4.341012498372607160160792629138912284e-4_qp, &
                    7.350359213296611623102908414850045609e-3_qp)
      call one_case(2.42_dp, [1, 1, 1], 2.63_dp, [3, 0, 0], 1, &
                    -1.068160685425802817629193883475785623e-4_qp, &
                    -6.810117740874580887343390386420088153e-4_qp)
      call one_case(60.0_dp, [0, 0, 0], 45.0_dp, [0, 0, 0], 1, &
                    2.031292546829562982658678810636214791e-17_qp, &
                    -3.308602464235940406023213755047342987e-14_qp)
      call one_case(3.04_dp, [2, 1, 1], 3.25_dp, [0, 2, 2], 1, &
                    2.137222369501777701889094029254350663e-6_qp, &
                    5.315522641039117885354254294902824291e-5_qp)
      call one_case(0.02_dp, [3, 1, 0], 0.03_dp, [1, 2, 1], 1, &
                    -3.671755147102894865304554615704478042e4_qp, &
                    -8.072582566989321455058052779561757620e3_qp)
      call one_case(3.66_dp, [1, 3, 1], 3.87_dp, [2, 2, 1], 1, &
                    -9.410231521384962525287781398501275192e-8_qp, &
                    -5.721022156934553011140126255009415735e-8_qp)
      call one_case(4.28_dp, [2, 2, 2], 4.49_dp, [1, 4, 1], 1, &
                    -4.274984169804160493174882214846999266e-9_qp, &
                    -1.083440537962087842730074640718698203e-7_qp)
      call one_case(1000000.0_dp, [2, 2, 2], 2000000.0_dp, [4, 2, 0], 0, &
                    1.033589142202583630928983292245706680e-48_qp, &
                    8.268713137620669047431866337965653442e-43_qp)
   end subroutine digits

   ! <i| and |j> with the first on ra, the second on ra or rb; s and t are exact
   ! for these doubles.
   subroutine one_case(e1, n1, e2, n2, centre, s, t)
      real(dp), intent(in) :: e1, e2
      integer,  intent(in) :: n1(3), n2(3), centre
      real(qp), intent(in) :: s, t
      integer  :: atm(0:2*ATM_SLOTS-1), bas(0:2*BAS_SLOTS-1), l1, l2, k, m(2)
      integer  :: nx(0:63), ny(0:63), nz(0:63)
      real(dp) :: env(0:99)
      real(qp) :: f
      type(libcint_quad) :: buf(28*28)
      character(len=64) :: label
      l1 = sum(n1); l2 = sum(n2)
      atm = 0; bas = 0; env = 0.0_dp
      atm(PTR_COORD) = 40; env(40:42) = ra
      atm(ATM_SLOTS + PTR_COORD) = 43; env(43:45) = rb
      bas(BAS_SLOTS + ATOM_OF) = centre
      bas(ANG_OF) = l1; bas(BAS_SLOTS + ANG_OF) = l2
      bas([NPRIM_OF, NCTR_OF, BAS_SLOTS + NPRIM_OF, BAS_SLOTS + NCTR_OF]) = 1
      bas([PTR_EXP, BAS_SLOTS + PTR_EXP, PTR_COEFF, BAS_SLOTS + PTR_COEFF]) = [50, 51, 52, 52]
      env(50:52) = [e1, e2, 1.0_dp]
      call cint_cart_comp(nx, ny, nz, l1)
      m(1) = findloc(nx(:l1*(l1+3)/2) == n1(1) .and. ny(:l1*(l1+3)/2) == n1(2), .true., dim=1) - 1
      call cint_cart_comp(nx, ny, nz, l2)
      m(2) = findloc(nx(:l2*(l2+3)/2) == n2(1) .and. ny(:l2*(l2+3)/2) == n2(2), .true., dim=1) - 1
      k = m(2)*(l1+1)*(l1+2)/2 + m(1) + 1
      f = sp_factor(l1)*sp_factor(l2)
      write(label, '(A,I0,A,I0,A,2ES9.1)') "l ", l1, " ", l2, " exponents", e1, e2
      call libcint_1e_ovlp_quad_cart(buf, [0, 1], atm, 2, bas, 2, env)
      call compare(BY_DIGITS, s, value(buf(k))/f, abs(s), trim(label) // " S")
      call libcint_1e_kin_quad_cart(buf, [0, 1], atm, 2, bas, 2, env)
      call compare(BY_DIGITS, t, value(buf(k))/f, abs(t), trim(label) // " T")
   end subroutine one_case

   ! What libfint folds into a Cartesian s or p.
   real(qp) function sp_factor(l) result(f)
      integer, intent(in) :: l
      f = 1.0_qp
      if (l <= 1) f = sqrt((2*l+1)/(4*acos(-1.0_qp)))
   end function sp_factor

   subroutine shells()
      integer  :: atm(0:ATM_SLOTS-1), bas(0:BAS_SLOTS-1), l, i, j
      real(dp) :: env(0:99)
      real(qp) :: d
      type(libcint_quad) :: buf(0:28*28-1)
      character(len=64) :: label
      atm = 0; bas = 0; env = 0.0_dp
      atm(PTR_COORD) = 40; env(40:42) = ra
      bas([NPRIM_OF, NCTR_OF]) = 1
      bas([PTR_EXP, PTR_COEFF]) = [50, 51]
      env(50:51) = [0.7_dp, 1.0_dp]
      do l = 0, 8
         bas(ANG_OF) = l
         call libcint_1e_ovlp_quad_sph(buf, [0, 0], atm, 1, bas, 1, env)
         d = gamma(l + 1.5_qp) / (2*(2*real(0.7_dp, qp))**l * sqrt(2*real(0.7_dp, qp))**3)
         write(label, '(A,I0)') "l ", l
         do j = 0, 2*l
            do i = 0, 2*l
               call compare(BY_ORTHO, merge(d, 0.0_qp, i == j), value(buf(j*(2*l+1) + i)), d, label)
            end do
         end do
      end do
   end subroutine shells

   subroutine bases()
      integer(4), allocatable :: catm(:,:), cbas(:,:)
      real(dp),   allocatable :: env(:)
      integer,    allocatable :: atm(:,:), bas(:,:)
      integer(4) :: coff, cnbas, cnatm
      integer :: which

      allocate(catm(ATM_SLOTS, NATM), cbas(BAS_SLOTS, MAXBAS), env(0:19999))
      do which = 1, n_reference_basis + n_adversarial
         catm = 0; cbas = 0; env = 0.0_dp
         if (which <= n_reference_basis) then
            coff = PTR_ENV_START
            call setup_c2h6_geometry(catm, env, coff)
            call setup_reference_basis(which, cbas, env, cnbas, coff)
         else
            call setup_adversarial(which - n_reference_basis, catm, cnatm, cbas, cnbas, env)
         end if
         atm = int(catm)
         bas = int(cbas(:, 1:cnbas))
         if (which <= n_reference_basis) then
            call sweep(max(1, cnbas/8), trim(reference_basis_name(which)), atm, bas, env)
         else
            call sweep(1, trim(adversarial_name(which - n_reference_basis)), atm, bas, env)
         end if
      end do
   end subroutine bases

   subroutine sweep(stride, name, atm, bas, env)
      integer, intent(in) :: stride
      character(len=*), intent(in) :: name
      integer,  intent(inout) :: atm(:,:), bas(:,:)
      real(dp), intent(inout) :: env(0:)
      integer,  allocatable :: fatm(:), fbas(:)
      real(dp), allocatable :: d(:)
      real(qp), allocatable :: v(:), total(:,:,:,:)
      real(qp) :: scal
      type(libcint_quad), allocatable :: buf(:)
      integer  :: i, j, k, di, dj, li, lj, n, nb, prim(BAS_SLOTS, 2), ip, jp, ic, jc, op, o
      logical  :: hv
      type(cint_ws) :: ws
      character(len=64) :: label

      nb = size(bas, 2)
      fatm = reshape(atm, [size(atm)])
      fbas = reshape(bas, [size(bas)])
      do op = 1, 2
      do j = 1, nb, stride
      do i = 1, nb, stride
         di = cint_cgto_spheric(i-1, fbas); dj = cint_cgto_spheric(j-1, fbas)
         n = di*dj
         write(label, '(A,A,I0,A,I0,A,I0)') name, " operator ", op, " shells ", i-1, " ", j-1
         allocate(d(n), buf(n))
         d = 0.0_dp
         if (op == 1) then
            hv = int1e_ovlp_sph(d, [di, dj, 1, 1], [i-1, j-1], fatm, NATM, fbas, nb, env, ws)
            call libcint_1e_ovlp_quad_sph(buf, [i-1, j-1], atm, NATM, bas, nb, env)
         else
            hv = int1e_kin_sph(d, [di, dj, 1, 1], [i-1, j-1], fatm, NATM, fbas, nb, env, ws)
            call libcint_1e_kin_quad_sph(buf, [i-1, j-1], atm, NATM, bas, nb, env)
         end if
         v = value(buf)
         scal = sqrt(diagonal(op, bas(:, i:i), atm, env)*diagonal(op, bas(:, j:j), atm, env))
         do k = 1, n
            call compare(BY_DOUBLE, real(d(k), qp), v(k), scal, label)
         end do

         ! one primitive and one contraction at a time
         li = 2*bas(ANG_OF+1, i) + 1; lj = 2*bas(ANG_OF+1, j) + 1
         allocate(total(li, bas(NCTR_OF+1, i), lj, bas(NCTR_OF+1, j)))
         total = 0.0_qp
         do jc = 1, bas(NCTR_OF+1, j)
         do ic = 1, bas(NCTR_OF+1, i)
            do jp = 1, bas(NPRIM_OF+1, j)
            do ip = 1, bas(NPRIM_OF+1, i)
               prim(:, 1) = bas(:, i); prim(:, 2) = bas(:, j)
               prim(PTR_EXP+1, :) = prim(PTR_EXP+1, :) + [ip, jp] - 1
               prim(PTR_COEFF+1, 1) = prim(PTR_COEFF+1, 1) + (ic-1)*bas(NPRIM_OF+1, i) + ip - 1
               prim(PTR_COEFF+1, 2) = prim(PTR_COEFF+1, 2) + (jc-1)*bas(NPRIM_OF+1, j) + jp - 1
               prim([NPRIM_OF+1, NCTR_OF+1], :) = 1
               if (op == 1) then
                  call libcint_1e_ovlp_quad_sph(buf, [0, 1], atm, NATM, prim, 2, env)
               else
                  call libcint_1e_kin_quad_sph(buf, [0, 1], atm, NATM, prim, 2, env)
               end if
               do o = 1, lj
                  total(:, ic, o, jc) = total(:, ic, o, jc) + value(buf((o-1)*li+1:o*li))
               end do
            end do
            end do
         end do
         end do
         do k = 1, n
            call compare(BY_PRIMS, total(1 + mod(k-1, li), 1 + mod(k-1, di)/li, 1 + mod((k-1)/di, lj), 1 + (k-1)/(di*lj)), &
                         v(k), scal, label)
         end do
         deallocate(d, buf, total)
      end do
      end do
      end do
   end subroutine sweep

   ! The largest element of a shell with itself, which bounds the others.
   real(qp) function diagonal(op, shell, atm, env) result(big)
      integer,  intent(in) :: op, shell(BAS_SLOTS, 1), atm(:,:)
      real(dp), intent(in) :: env(0:)
      type(libcint_quad) :: q(((2*shell(ANG_OF+1, 1) + 1)*shell(NCTR_OF+1, 1))**2)
      if (op == 1) then
         call libcint_1e_ovlp_quad_sph(q, [0, 0], atm, NATM, shell, 1, env)
      else
         call libcint_1e_kin_quad_sph(q, [0, 0], atm, NATM, shell, 1, env)
      end if
      big = maxval(abs(value(q)))
   end function diagonal

end program quad_1e_check
