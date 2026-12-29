!
! int2e_grad4 against int2e_ip1 on permuted quartets, contracted here with the
! same random density.  All four centres are computed, not taken from
! translational invariance.  The tolerance is on the scale of the sum of the
! absolute values added up.  With eight or more Rys roots the four gradients of
! int2e_ip1 themselves add up to zero only to 2e-12 of that scale, so it has a
! tolerance of its own there.
!
program grad4_check
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ANG_OF, NCTR_OF, NPRIM_OF, KAPPA_OF, PTR_EXP, PTR_COEFF, &
                       ATOM_OF, PTR_COORD, CHARGE_OF, KAPPA_SP_SHELL, &
                       cint_cgto_cart, cint_cgto_spheric, cint_gto_norm
   use cint_envs, only: PTR_ENV_START, PTR_RANGE_OMEGA
   use cint_workspace, only: cint_ws
   use cint_test_systems
   use cint_gen_grad2, only: int2e_ip1_cart, int2e_ip1_sph
   ! through the public wrappers, which is what a caller sees
   use libcint_fortran, only: libcint_2e_grad4_cart, libcint_2e_grad4_sph, libcint_grad4_supported, &
                              libcint_grad4_pairs_t, libcint_grad4_pairs_init, libcint_grad4_pairs_free
   implicit none

   integer, parameter :: MAXBAS = 200, NATM = 8
   integer,  allocatable :: atm(:), bas(:)
   real(dp), allocatable :: env(:)
   integer  :: nbas
   type(cint_ws) :: ws

   real(dp), parameter :: TOL = 1.0e-12_dp, TOL_HIGH = 5.0e-12_dp
   real(dp), parameter :: ABS_FLOOR = 1.0e-14_dp
   integer  :: ncmp, nbad, nq, nshown
   real(dp) :: worst, wcut
   real(dp), parameter :: CUT = 16.0_dp
   character(len=96) :: wat
   integer :: nseed
   integer, allocatable :: seed(:)

   ncmp = 0; nbad = 0; nq = 0; worst = 0.0_dp; wcut = 0.0_dp; wat = "(none)"
   call random_seed(size=nseed)
   allocate(seed(nseed)); seed = 20261227
   call random_seed(put=seed)

   call reference_bases()
   call adversarial()
   call l_shells()

   print '(A,I0)', "  quartets        : ", nq
   print '(A,I0)',        "  values compared : ", ncmp
   print '(A,ES10.2,A,A)',"  worst scaled    : ", worst, "   at ", trim(wat)
   print '(A,I0)',        "  over tolerance  : ", nbad
   print '(A,F8.4,A)',    "  low cutoff      : ", wcut, " exp(-cutoff) lost per primitive quartet and density, at most"
   if (nbad > 0 .or. wcut <= 0.0_dp .or. wcut > 1.0_dp) stop 1
   print '(A)', "  RESULT: PASS (the contracted gradients reproduce Rys)"

contains

   subroutine reference_bases()
      integer(4), allocatable :: catm(:,:), cbas(:,:)
      real(dp),   allocatable :: cenv(:)
      integer(4) :: coff, cnbas
      integer :: ibasis, i, stride

      allocate(catm(ATM_SLOTS, NATM), cbas(BAS_SLOTS, MAXBAS), cenv(20000))
      do ibasis = 1, n_reference_basis
         catm = 0; cbas = 0; cenv = 0.0_dp
         coff = PTR_ENV_START
         call setup_c2h6_geometry(catm, cenv, coff)
         call setup_reference_basis(ibasis, cbas, cenv, cnbas, coff)
         nbas = cnbas
         allocate(atm(0:ATM_SLOTS*NATM-1), bas(0:BAS_SLOTS*nbas-1), env(0:size(cenv)-1))
         do i = 1, NATM
            atm(ATM_SLOTS*(i-1):ATM_SLOTS*i-1) = int(catm(:, i))
         end do
         do i = 1, nbas
            bas(BAS_SLOTS*(i-1):BAS_SLOTS*i-1) = int(cbas(:, i))
         end do
         env = cenv
         stride = max(1, nbas/5)
         call sweep(stride, "ref:" // trim(reference_basis_name(ibasis)))
         deallocate(atm, bas, env)
      end do
   end subroutine reference_bases

   subroutine adversarial()
      integer(4), allocatable :: catm(:,:), cbas(:,:)
      real(dp),   allocatable :: cenv(:)
      integer(4) :: cnatm, cnbas
      integer :: which, i

      allocate(catm(ATM_SLOTS, NATM), cbas(BAS_SLOTS, MAXBAS), cenv(20000))
      do which = 1, n_adversarial
         catm = 0; cbas = 0; cenv = 0.0_dp
         call setup_adversarial(which, catm, cnatm, cbas, cnbas, cenv)
         nbas = cnbas
         allocate(atm(0:ATM_SLOTS*NATM-1), bas(0:BAS_SLOTS*nbas-1), env(0:size(cenv)-1))
         do i = 1, NATM
            atm(ATM_SLOTS*(i-1):ATM_SLOTS*i-1) = int(catm(:, i))
         end do
         do i = 1, nbas
            bas(BAS_SLOTS*(i-1):BAS_SLOTS*i-1) = int(cbas(:, i))
         end do
         env = cenv
         call sweep(1, "adv:" // trim(adversarial_name(which)))
         deallocate(atm, bas, env)
      end do
   end subroutine adversarial

   ! The packed L-shell basis of l_shell_check: three atoms, L shells that
   ! are segmented, generally contracted and single-primitive, and a d.
   subroutine l_shells()
      integer :: envoff, low
      real(dp) :: e3(3), c3(3), e2(2), c22(2,4), e1(1), cL3(3,2), cL1(1,2)

      allocate(atm(0:ATM_SLOTS*3-1), bas(0:BAS_SLOTS*MAXBAS-1), env(0:4000))
      atm = 0; bas = 0; env = 0.0_dp
      nbas = 0
      envoff = PTR_ENV_START
      call set_atom(0, 6, [0.0_dp, 0.0_dp, 0.0_dp], envoff)
      call set_atom(1, 1, [0.0_dp, 0.0_dp, 1.9_dp], envoff)
      call set_atom(2, 8, [1.6_dp, 0.0_dp, -1.1_dp], envoff)

      e3 = [71.6168370_dp, 13.0450960_dp, 3.5305122_dp]
      c3 = [0.15432897_dp, 0.53532814_dp, 0.44463454_dp]
      call add_shell(0, 0, 3, 1, e3, reshape(c3, [3,1]), .false., envoff)
      e3 = [2.9412494_dp, 0.6834831_dp, 0.2222899_dp]
      cL3(:,1) = [-0.09996723_dp, 0.39951283_dp, 0.70011547_dp]
      cL3(:,2) = [ 0.15591627_dp, 0.60768372_dp, 0.39195739_dp]
      call add_shell(0, 1, 3, 1, e3, cL3, .true., envoff)
      e1 = [0.1687144_dp]
      cL1(:,1) = [1.0_dp]; cL1(:,2) = [1.0_dp]
      call add_shell(0, 1, 1, 1, e1, cL1, .true., envoff)
      e2 = [0.8_dp, 0.3_dp]
      c22(:,1) = [0.7_dp, 0.4_dp]; c22(:,2) = [-0.2_dp, 0.9_dp]
      c22(:,3) = [0.5_dp, 0.6_dp]; c22(:,4) = [ 0.3_dp, -0.8_dp]
      call add_shell(1, 1, 2, 2, e2, c22, .true., envoff)
      e1 = [1.1_dp]
      call add_shell(1, 0, 1, 1, e1, reshape([1.0_dp], [1,1]), .false., envoff)
      e2 = [1.3_dp, 0.45_dp]
      call add_shell(2, 2, 2, 1, e2, reshape([0.6_dp, 0.5_dp], [2,1]), .false., envoff)
      e3 = [5.0_dp, 1.2_dp, 0.35_dp]
      call add_shell(2, 1, 3, 1, e3, reshape([0.2_dp, 0.5_dp, 0.4_dp], [3,1]), .false., envoff)

      low = nbas
      call add_shell(0, 3, 2, 2, e2, reshape([0.6_dp, 0.5_dp, -0.3_dp, 0.8_dp], [2,2]), .false., envoff)
      call sweep(1, "Lshells and f")
      nbas = low

      call sweep(1, "Lshells")
      env(PTR_RANGE_OMEGA) = 0.3_dp
      call sweep(1, "Lshells, omega 0.3")
      env(PTR_RANGE_OMEGA) = 5.0_dp
      call sweep(1, "Lshells, omega 5")
      deallocate(atm, bas, env)
   end subroutine l_shells

   subroutine set_atom(ia, z, r, envoff)
      integer,  intent(in) :: ia, z
      real(dp), intent(in) :: r(3)
      integer,  intent(inout) :: envoff
      atm(ATM_SLOTS*ia + CHARGE_OF) = z
      atm(ATM_SLOTS*ia + PTR_COORD) = envoff
      env(envoff:envoff+2) = r
      envoff = envoff + 3
   end subroutine set_atom

   subroutine add_shell(ia, l, nprim, nctr, e, c, is_sp, envoff)
      integer,  intent(in) :: ia, l, nprim, nctr
      real(dp), intent(in) :: e(:), c(:,:)
      logical,  intent(in) :: is_sp
      integer,  intent(inout) :: envoff
      integer :: ncol, m, ip, eptr, cptr, lm, b
      ncol = nctr
      if (is_sp) ncol = 2*nctr
      eptr = envoff
      env(eptr:eptr+nprim-1) = e(1:nprim)
      envoff = envoff + nprim
      cptr = envoff
      do m = 1, ncol
         lm = l
         if (is_sp) then
            lm = 1
            if (m <= nctr) lm = 0
         end if
         do ip = 1, nprim
            env(cptr + (m-1)*nprim + ip-1) = c(ip, m) * cint_gto_norm(lm, e(ip))
         end do
      end do
      envoff = envoff + ncol*nprim
      b = BAS_SLOTS*nbas
      bas(b + ATOM_OF) = ia
      bas(b + ANG_OF) = l
      bas(b + NPRIM_OF) = nprim
      bas(b + NCTR_OF) = nctr
      bas(b + KAPPA_OF) = 0
      if (is_sp) bas(b + KAPPA_OF) = KAPPA_SP_SHELL
      bas(b + PTR_EXP) = eptr
      bas(b + PTR_COEFF) = cptr
      nbas = nbas + 1
   end subroutine add_shell

   ! Every quartet of the current basis at the given stride, both layouts,
   ! without a shell-pair table, with one, and with an empty one; and with a
   ! cutoff that leaves out primitives, what is lost held against their number.
   subroutine sweep(stride, label)
      integer, intent(in) :: stride
      character(len=*), intent(in) :: label
      integer  :: i, j, k, l, sph, shls(0:3), d(0:3), n, natm, x, ax
      real(dp) :: ref(3, 0:3), got(3, 0:3), scale, om, limit
      real(dp), allocatable :: gam(:,:,:,:), g(:)
      type(libcint_grad4_pairs_t) :: pairs, empty
      real(dp) :: tab(3, 0:3, 3)
      integer  :: ret(2), low
      logical  :: hv

      natm = size(atm) / ATM_SLOTS
      ! omega may change once a table is made
      om = env(PTR_RANGE_OMEGA)
      env(PTR_RANGE_OMEGA) = 0.0_dp
      call libcint_grad4_pairs_init(pairs, atm, natm, bas, nbas, env)
      call libcint_grad4_pairs_init(empty, atm, natm, bas, nbas, env, max_mb=0)
      env(PTR_RANGE_OMEGA) = om
      nshown = 0
      do sph = 0, 1
      do i = 0, nbas-1, stride
      do j = 0, nbas-1, stride
      do k = 0, nbas-1, stride
      do l = 0, nbas-1, stride
         shls = [i, j, k, l]
         if (.not. libcint_grad4_supported(shls, bas, nbas, env)) error stop "libcint_grad4_supported"
         do x = 0, 3
            if (sph == 1) then
               d(x) = cint_cgto_spheric(shls(x), bas)
            else
               d(x) = cint_cgto_cart(shls(x), bas)
            end if
         end do
         n = product(d)
         allocate(gam(d(0), d(1), d(2), d(3)), g(n))
         call random_number(gam)
         gam = gam - 0.5_dp
         scale = 0.0_dp
         ref = 0.0_dp
         ! the nabla of int2e_ip1 is on the electron: minus the centre's
         call one_centre(sph, natm, [i, j, k, l], d([0, 1, 2, 3]), &
                         reshape(gam, [n]), ref(:, 0), scale)
         call one_centre(sph, natm, [j, i, k, l], d([1, 0, 2, 3]), &
                         reshape(gam, [n]), ref(:, 1), scale, gam, 1)
         call one_centre(sph, natm, [k, l, i, j], d([2, 3, 0, 1]), &
                         reshape(gam, [n]), ref(:, 2), scale, gam, 2)
         call one_centre(sph, natm, [l, k, i, j], d([3, 2, 0, 1]), &
                         reshape(gam, [n]), ref(:, 3), scale, gam, 3)
         limit = merge(TOL_HIGH, TOL, sum(bas(BAS_SLOTS*shls + ANG_OF)) > 12)
         g = reshape(gam, [n])
         if (sph == 1) then
            hv = libcint_2e_grad4_sph(got, g, shls, atm, natm, bas, nbas, env) /= 0
            ret(1) = libcint_2e_grad4_sph(tab(:, :, 1), g, shls, atm, natm, bas, nbas, env, pairs)
            ret(2) = libcint_2e_grad4_sph(tab(:, :, 2), g, shls, atm, natm, bas, nbas, env, empty)
            low = libcint_2e_grad4_sph(tab(:, :, 3), g, shls, atm, natm, bas, nbas, env, pairs, CUT)
         else
            hv = libcint_2e_grad4_cart(got, g, shls, atm, natm, bas, nbas, env) /= 0
            ret(1) = libcint_2e_grad4_cart(tab(:, :, 1), g, shls, atm, natm, bas, nbas, env, pairs)
            ret(2) = libcint_2e_grad4_cart(tab(:, :, 2), g, shls, atm, natm, bas, nbas, env, empty)
            low = libcint_2e_grad4_cart(tab(:, :, 3), g, shls, atm, natm, bas, nbas, env, pairs, CUT)
         end if
         nq = nq + 1
         do x = 0, 3
            do ax = 1, 3
               call compare(ref(ax, x), got(ax, x), scale, label, sph, shls, 3*x + ax, limit)
               call compare(ref(ax, x), tab(ax, x, 1), scale, label // " table", sph, shls, 3*x + ax, limit)
               call compare(ref(ax, x), tab(ax, x, 2), scale, label // " empty table", sph, shls, 3*x + ax, limit)
            end do
         end do
         if (any((ret /= 0) .neqv. hv)) nbad = nbad + 1
         if (low == 0 .and. any(tab(:, :, 3) /= 0.0_dp)) nbad = nbad + 1
         wcut = max(wcut, maxval(abs(tab(:, :, 3) - tab(:, :, 1)))*exp(CUT)/(sum(abs(g))*nprim(shls)))
         deallocate(gam, g)
      end do
      end do
      end do
      end do
      end do
      call libcint_grad4_pairs_free(pairs)
      call libcint_grad4_pairs_free(empty)
   end subroutine sweep

   ! Minus the contraction of int2e_ip1 over shells s, of dimensions d, with
   ! the density: as it stands, or gam with its indices swapped to match.
   subroutine one_centre(sph, natm, s, d, flat, ref, scale, gam, how)
      integer,  intent(in) :: sph, natm, s(0:3), d(0:3)
      real(dp), intent(in) :: flat(0:)
      real(dp), intent(out)   :: ref(3)
      real(dp), intent(inout) :: scale
      real(dp), intent(in), optional :: gam(:,:,:,:)
      integer,  intent(in), optional :: how
      real(dp) :: buf(0:3*product(d)-1), w(0:product(d)-1)
      integer  :: a, b, c, e, m, ax, n
      logical  :: hv
      n = product(d)
      w = flat
      if (present(how)) then
         m = 0
         do e = 1, d(3)
            do c = 1, d(2)
               do b = 1, d(1)
                  do a = 1, d(0)
                     select case (how)
                     case (1); w(m) = gam(b, a, c, e)
                     case (2); w(m) = gam(c, e, a, b)
                     case (3); w(m) = gam(c, e, b, a)
                     end select
                     m = m + 1
                  end do
               end do
            end do
         end do
      end if
      buf = 0.0_dp
      if (sph == 1) then
         hv = int2e_ip1_sph(buf, d, s, atm, natm, bas, nbas, env, ws)
      else
         hv = int2e_ip1_cart(buf, d, s, atm, natm, bas, nbas, env, ws)
      end if
      ref = 0.0_dp
      if (.not. hv) return
      do ax = 1, 3
         ref(ax) = -dot_product(w, buf((ax-1)*n:ax*n-1))
         scale = max(scale, sum(abs(w*buf((ax-1)*n:ax*n-1))))
      end do
   end subroutine one_centre

   ! Primitive quartets of a shell quartet
   pure real(dp) function nprim(shls)
      integer, intent(in) :: shls(0:3)
      nprim = real(product(bas(BAS_SLOTS*shls + NPRIM_OF)), dp)
   end function nprim

   subroutine compare(a, b, scale, label, sph, shls, m, limit)
      real(dp), intent(in) :: a, b, scale, limit
      integer,  intent(in) :: sph, shls(0:3), m
      character(len=*), intent(in) :: label
      real(dp) :: r
      r = abs(a - b) / max(scale, ABS_FLOOR)
      ncmp = ncmp + 1
      if (abs(a - b) <= ABS_FLOOR) r = 0.0_dp
      if (r > worst) then
         worst = r
         write(wat, '(A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') trim(label), " sph=", sph, &
            " quartet (", shls(0), ",", shls(1), ",", shls(2), ",", shls(3), ") m=", m
      end if
      if (.not. r <= limit) then
         nbad = nbad + 1
         nshown = nshown + 1
         if (nshown <= 8) then
            print '(A,A,1X,I0,A,4(I0,1X),A,I0,A,3ES23.15)', "  MISMATCH ", trim(label), sph, &
               " quartet ", shls, " m=", m, " rys/grad4/scale ", a, b, scale
         end if
      end if
   end subroutine compare

end program grad4_check
