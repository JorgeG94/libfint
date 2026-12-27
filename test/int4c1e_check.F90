!
! The four-centre overlap, int4c1e and int4c1e_ip1.
!
! Four references, none of them the code under test:
!   * the polynomial of the four Gaussians expanded about their common centre
!     and integrated term by term in quadruple precision, for primitives;
!   * libcint's int4c1e, a different algorithm, so to a scaled tolerance, up
!     to a total angular momentum of 8.  It gets a scratch buffer of ours: the
!     size it works out for itself leaves out the buffer of CINTg4c1e_ovlp;
!   * int3c1e and int3c1e_ip1, bit-identical to libcint's, which the integral
!     equals when the fourth shell is the constant function (exponent zero);
!   * for an L shell, which none of those take, the same shells written as an
!     s and a p.
! The derivatives on the four centres must also add up to zero.
!
program int4c1e_check
   use iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_loc
   use iso_fortran_env, only: qp => real128
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ANG_OF, NCTR_OF, NPRIM_OF, KAPPA_OF, PTR_EXP, PTR_COEFF, &
                       ATOM_OF, PTR_COORD, CHARGE_OF, KAPPA_SP_SHELL, &
                       cint_cgto_cart, cint_cgto_spheric, cint_gto_norm
   use cint_envs, only: PTR_ENV_START, PTR_RANGE_OMEGA, cint_opt_t
   use cint_workspace, only: cint_ws
   use cint_test_systems
   use cint_2e, only: int2e_optimizer
   use cint_3c1e, only: int3c1e_cart, int3c1e_sph
   use cint_gen_int3c1e, only: int3c1e_ip1_cart, int3c1e_ip1_sph
   use cint_4c1e, only: int4c1e_cart, int4c1e_sph, int4c1e_ip1_cart, int4c1e_ip1_sph
   implicit none

   interface
      function c_int4c1e_sph(o, d, s, a, na, b, nb, e, p, c) bind(C, name='int4c1e_sph') result(r)
         import :: c_int, c_double, c_ptr
         real(c_double) :: o(*); type(c_ptr), value :: d, p, c
         integer(c_int) :: s(*), a(*), b(*); integer(c_int), value :: na, nb
         real(c_double) :: e(*); integer(c_int) :: r
      end function c_int4c1e_sph
      function c_int4c1e_cart(o, d, s, a, na, b, nb, e, p, c) bind(C, name='int4c1e_cart') result(r)
         import :: c_int, c_double, c_ptr
         real(c_double) :: o(*); type(c_ptr), value :: d, p, c
         integer(c_int) :: s(*), a(*), b(*); integer(c_int), value :: na, nb
         real(c_double) :: e(*); integer(c_int) :: r
      end function c_int4c1e_cart
   end interface

   integer, parameter :: MAXBAS = 200, NATM = 8
   integer,  allocatable :: atm(:), bas(:)
   real(dp), allocatable :: env(:)
   real(dp), allocatable, target :: ccache(:)
   integer  :: nbas, iconst
   type(cint_ws) :: ws
   type(cint_opt_t), target :: opt

   ! Scaled to the largest value in the block, absolute below ABS_FLOOR.
   real(dp), parameter :: TOL = 1.0e-12_dp
   real(dp), parameter :: ABS_FLOOR = 1.0e-14_dp
   integer, parameter :: BY_LIBCINT = 1, BY_3C1E = 2, BY_3C1E_IP1 = 3, BY_SUM = 4, BY_SPLIT = 5, BY_EXACT = 6
   character(len=22), parameter :: NAMES(6) = [character(len=22) :: "libcint int4c1e", &
      "int3c1e", "int3c1e_ip1", "translation", "split L shell", "expansion"]
   integer  :: ncmp(6), nbad(6), which_ref
   real(dp) :: worst(6)
   character(len=96) :: wat(6)

   ncmp = 0; nbad = 0; worst = 0.0_dp; wat = "(none)"
   allocate(ccache(20000000))

   call reference_bases()
   call adversarial()
   call l_shells()

   do which_ref = 1, 6
      print '(2X,A,A,I0,A,ES9.2,A,A,A,I0)', NAMES(which_ref), " values ", ncmp(which_ref), &
         "  worst ", worst(which_ref), " at ", trim(wat(which_ref)), "  over tolerance ", nbad(which_ref)
   end do
   if (any(nbad > 0) .or. any(ncmp == 0)) stop 1
   print '(A)', "  RESULT: PASS"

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
         allocate(atm(0:ATM_SLOTS*NATM-1), bas(0:BAS_SLOTS*(nbas+1)-1), env(0:size(cenv)-1))
         do i = 1, NATM
            atm(ATM_SLOTS*(i-1):ATM_SLOTS*i-1) = int(catm(:, i))
         end do
         do i = 1, nbas
            bas(BAS_SLOTS*(i-1):BAS_SLOTS*i-1) = int(cbas(:, i))
         end do
         env = cenv
         call add_constant()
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
         allocate(atm(0:ATM_SLOTS*NATM-1), bas(0:BAS_SLOTS*(nbas+1)-1), env(0:size(cenv)-1))
         do i = 1, NATM
            atm(ATM_SLOTS*(i-1):ATM_SLOTS*i-1) = int(catm(:, i))
         end do
         do i = 1, nbas
            bas(BAS_SLOTS*(i-1):BAS_SLOTS*i-1) = int(cbas(:, i))
         end do
         env = cenv
         call add_constant()
         call sweep(1, "adv:" // trim(adversarial_name(which)))
         deallocate(atm, bas, env)
      end do
   end subroutine adversarial

   ! The packed L-shell basis of l_shell_check: three atoms, L shells that
   ! are segmented, generally contracted and single-primitive, and a d.
   subroutine l_shells()
      integer :: envoff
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

      call add_constant()
      call sweep(1, "Lshells")
      ! the overlap has no range separation, so omega must change nothing
      env(PTR_RANGE_OMEGA) = -0.4_dp
      call sweep(1, "Lshells, omega -0.4")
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

   ! The function 1 as an s shell: exponent zero, and a coefficient that undoes
   ! the sqrt(1/4pi) the integrals fold in.
   subroutine add_constant()
      integer :: b
      b = BAS_SLOTS*nbas
      iconst = nbas
      env(size(env)-2) = 0.0_dp
      env(size(env)-1) = sqrt(16.0_dp*atan(1.0_dp))
      bas(b:b+BAS_SLOTS-1) = 0
      bas(b + NPRIM_OF) = 1
      bas(b + NCTR_OF) = 1
      bas(b + PTR_EXP) = size(env) - 2
      bas(b + PTR_COEFF) = size(env) - 1
      nbas = nbas + 1
   end subroutine add_constant

   logical function is_lshell(i)
      integer, intent(in) :: i
      is_lshell = bas(BAS_SLOTS*i + KAPPA_OF) == KAPPA_SP_SHELL
   end function is_lshell

   integer function dim_of(i, sph) result(d)
      integer, intent(in) :: i, sph
      if (sph == 1) then
         d = cint_cgto_spheric(i, bas)
      else
         d = cint_cgto_cart(i, bas)
      end if
   end function dim_of

   subroutine sweep(stride, label)
      integer, intent(in) :: stride
      character(len=*), intent(in) :: label
      integer :: i, j, k, l, m, sph, shls(0:3), dims(0:3), n, na, x, perm(0:3), pd(0:3)
      integer :: a(0:3)
      real(dp), allocatable :: ref(:), val(:), der(:,:), one(:)
      real(dp) :: size_s
      logical :: hv
      integer(c_int) :: ret

      na = size(atm) / ATM_SLOTS
      ! an optimizer for int2e has other strides and must be refused
      call int2e_optimizer(opt, atm, na, bas, nbas, env)
      ws%opt => opt
      do sph = 0, 1
      do i = 0, iconst-1, stride
      do j = 0, iconst-1, stride
      do k = 0, iconst-1, stride
      do l = 0, iconst, stride
         shls = [i, j, k, l]
         if (l + stride > iconst) shls(3) = iconst
         dims = [dim_of(i, sph), dim_of(j, sph), dim_of(k, sph), dim_of(shls(3), sph)]
         n = product(dims)
         allocate(ref(0:3*n-1), val(0:3*n-1))
         ref = 0.0_dp; val = 0.0_dp
         if (sph == 1) then
            hv = int4c1e_sph(val, dims, shls, atm, na, bas, nbas, env, ws)
         else
            hv = int4c1e_cart(val, dims, shls, atm, na, bas, nbas, env, ws)
         end if
         size_s = maxval(abs(val(0:n-1)))

         if (is_lshell(i) .or. is_lshell(j) .or. is_lshell(k) .or. is_lshell(shls(3))) then
            call split_shells(val, dims, shls, sph, na, label)
         else
            if (sph == 1) then
               ret = c_int4c1e_sph(ref, c_null_ptr, shls, atm, na, bas, nbas, env, c_null_ptr, c_loc(ccache))
            else
               ret = c_int4c1e_cart(ref, c_null_ptr, shls, atm, na, bas, nbas, env, c_null_ptr, c_loc(ccache))
            end if
            ! above this the reference loses 1e-8 to its transfer step
            if (sum(bas(BAS_SLOTS*shls + ANG_OF)) <= 8) &
               call compare(BY_LIBCINT, ref, val, n, label, sph, shls)
            if (sph == 0 .and. all(bas(BAS_SLOTS*shls + NPRIM_OF) == 1)) then
               call expansion(ref, dims, shls)
               call compare(BY_EXACT, ref, val, n, label, sph, shls)
            end if
            if (shls(3) == iconst) then
               ref = 0.0_dp
               if (sph == 1) then
                  hv = int3c1e_sph(ref, dims, shls, atm, na, bas, nbas, env, ws)
               else
                  hv = int3c1e_cart(ref, dims, shls, atm, na, bas, nbas, env, ws)
               end if
               call compare(BY_3C1E, ref, val, n, label, sph, shls)
               ref = 0.0_dp; val = 0.0_dp
               if (sph == 1) then
                  hv = int3c1e_ip1_sph(ref, dims, shls, atm, na, bas, nbas, env, ws)
                  hv = int4c1e_ip1_sph(val, dims, shls, atm, na, bas, nbas, env, ws)
               else
                  hv = int3c1e_ip1_cart(ref, dims, shls, atm, na, bas, nbas, env, ws)
                  hv = int4c1e_ip1_cart(val, dims, shls, atm, na, bas, nbas, env, ws)
               end if
               call compare(BY_3C1E_IP1, ref, val, 3*n, label, sph, shls)
            end if
         end if

         ! each centre moved to the front in turn, and put back
         allocate(der(0:3*n-1, 0:3), one(0:3*n-1))
         do x = 0, 3
            perm = [x, pack([0, 1, 2, 3], [0, 1, 2, 3] /= x)]
            pd = dims(perm)
            one = 0.0_dp
            if (sph == 1) then
               hv = int4c1e_ip1_sph(one, pd, shls(perm), atm, na, bas, nbas, env, ws)
            else
               hv = int4c1e_ip1_cart(one, pd, shls(perm), atm, na, bas, nbas, env, ws)
            end if
            do m = 0, 3*n - 1
               a(perm(0)) = mod(m, pd(0))
               a(perm(1)) = mod(m/pd(0), pd(1))
               a(perm(2)) = mod(m/(pd(0)*pd(1)), pd(2))
               a(perm(3)) = mod(m/(pd(0)*pd(1)*pd(2)), pd(3))
               der(a(0) + dims(0)*(a(1) + dims(1)*(a(2) + dims(2)*a(3))) + n*(m/n), x) = one(m)
            end do
         end do
         one = -(der(:,1) + der(:,2) + der(:,3))
         call compare(BY_SUM, der(:,0), one, 3*n, label, sph, shls, max(maxval(abs(der)), size_s))
         deallocate(ref, val, der, one)
      end do
      end do
      end do
      end do
      end do
      nullify(ws%opt)
   end subroutine sweep

   ! An L shell's block, assembled from an s and a p shell on the same
   ! exponents: columns 1..nctr of the coefficients are s, the rest p.
   subroutine split_shells(val, dims, shls, sph, na, label)
      real(dp), intent(in) :: val(0:)
      integer,  intent(in) :: dims(0:3), shls(0:3), sph, na
      character(len=*), intent(in) :: label
      integer  :: b2(0:BAS_SLOTS*4-1), s(0:3), x, c, m, n2, d2(0:3), lp(0:3), a(0:3), g(0:3), nc
      real(dp), allocatable :: part(:), ref(:)
      logical  :: hv

      allocate(ref(0:product(dims)-1))
      ref = 0.0_dp
      do c = 0, 15
         do x = 0, 3
            lp(x) = ibits(c, x, 1)
         end do
         if (any(lp == 1 .and. .not. [is_lshell(shls(0)), is_lshell(shls(1)), is_lshell(shls(2)), is_lshell(shls(3))])) cycle
         do x = 0, 3
            s(x) = x
            b2(BAS_SLOTS*x:BAS_SLOTS*x+BAS_SLOTS-1) = bas(BAS_SLOTS*shls(x):BAS_SLOTS*shls(x)+BAS_SLOTS-1)
            if (is_lshell(shls(x))) then
               b2(BAS_SLOTS*x + KAPPA_OF) = 0
               b2(BAS_SLOTS*x + ANG_OF) = lp(x)
               b2(BAS_SLOTS*x + PTR_COEFF) = b2(BAS_SLOTS*x + PTR_COEFF) &
                  + lp(x)*b2(BAS_SLOTS*x + NPRIM_OF)*b2(BAS_SLOTS*x + NCTR_OF)
            end if
            if (sph == 1) then
               d2(x) = cint_cgto_spheric(x, b2)
            else
               d2(x) = cint_cgto_cart(x, b2)
            end if
         end do
         n2 = product(d2)
         allocate(part(0:n2-1))
         part = 0.0_dp
         if (sph == 1) then
            hv = int4c1e_sph(part, d2, s, atm, na, b2, 4, env, ws)
         else
            hv = int4c1e_cart(part, d2, s, atm, na, b2, 4, env, ws)
         end if
         do m = 0, n2 - 1
            a = [mod(m, d2(0)), mod(m/d2(0), d2(1)), mod(m/(d2(0)*d2(1)), d2(2)), m/(d2(0)*d2(1)*d2(2))]
            do x = 0, 3
               g(x) = a(x)
               if (is_lshell(shls(x))) then
                  ! an L shell is laid out as s, x, y, z per contraction
                  nc = b2(BAS_SLOTS*x + NCTR_OF)
                  if (lp(x) == 0) then
                     g(x) = 4*a(x)
                  else
                     g(x) = 4*(a(x)/3) + 1 + mod(a(x), 3)
                  end if
                  if (g(x) >= 4*nc) error stop "split_shells: index"
               end if
            end do
            ref(g(0) + dims(0)*(g(1) + dims(1)*(g(2) + dims(2)*g(3)))) = part(m)
         end do
         deallocate(part)
      end do
      call compare(BY_SPLIT, ref, val, size(ref), label, sph, shls)
   end subroutine split_shells

   ! One Cartesian block of uncontracted shells, in quadruple precision.
   subroutine expansion(ref, dims, shls)
      real(dp), intent(out) :: ref(0:)
      integer,  intent(in)  :: dims(0:3), shls(0:3)
      integer, parameter :: LM = 6
      real(qp) :: e(0:3), r(0:2, 0:3), p, c(0:2), pre, poly(0:4*LM), next(0:4*LM), s
      real(qp) :: one_d(0:LM, 0:LM, 0:LM, 0:LM, 0:2)
      integer  :: l(0:3), x, d, a, b, i, j, k, m, n, q, t, nx(28, 0:3), ny(28, 0:3), nz(28, 0:3)
      ref = 0.0_dp
      do x = 0, 3
         b = BAS_SLOTS*shls(x)
         l(x) = bas(b + ANG_OF)
         if (l(x) > LM) error stop "expansion: l"
         e(x) = env(bas(b + PTR_EXP))
         a = atm(ATM_SLOTS*bas(b + ATOM_OF) + PTR_COORD)
         r(:, x) = env(a:a+2)
         m = 0
         do i = l(x), 0, -1
            do j = l(x) - i, 0, -1
               m = m + 1
               nx(m, x) = i; ny(m, x) = j; nz(m, x) = l(x) - i - j
            end do
         end do
      end do
      p = sum(e)
      c = matmul(r, e) / p
      pre = 0.0_qp
      do x = 0, 3
         pre = pre - e(x) * sum((r(:, x) - c)**2)
      end do
      pre = exp(pre) * sqrt(acos(-1.0_qp)/p)**3
      do x = 0, 3
         pre = pre * env(bas(BAS_SLOTS*shls(x) + PTR_COEFF))
         ! the solid-harmonic factor libcint keeps in s and p shells
         if (l(x) <= 1) pre = pre * sqrt((2*l(x) + 1) / (4.0_qp*acos(-1.0_qp)))
      end do
      do d = 0, 2
         do m = 0, l(3); do k = 0, l(2); do j = 0, l(1); do i = 0, l(0)
            poly = 0.0_qp
            poly(0) = 1.0_qp
            n = 0
            do x = 0, 3
               do q = 1, merge(i, merge(j, merge(k, m, x == 2), x == 1), x == 0)
                  next = 0.0_qp
                  next(1:n+1) = poly(0:n)
                  next(0:n) = next(0:n) + (c(d) - r(d, x)) * poly(0:n)
                  poly = next
                  n = n + 1
               end do
            end do
            s = poly(0)
            pre2: block
               real(qp) :: mom
               mom = 1.0_qp
               do t = 2, n, 2
                  mom = mom * (t - 1) / (2.0_qp*p)
                  s = s + mom * poly(t)
               end do
            end block pre2
            one_d(i, j, k, m, d) = s
         end do; end do; end do; end do
      end do
      a = 0
      do m = 1, dims(3); do k = 1, dims(2); do j = 1, dims(1); do i = 1, dims(0)
         ref(a) = real(pre * one_d(nx(i,0), nx(j,1), nx(k,2), nx(m,3), 0) &
                           * one_d(ny(i,0), ny(j,1), ny(k,2), ny(m,3), 1) &
                           * one_d(nz(i,0), nz(j,1), nz(k,2), nz(m,3), 2), dp)
         a = a + 1
      end do; end do; end do; end do
   end subroutine expansion

   subroutine compare(ref, a, b, n, label, sph, shls, size_of)
      integer,  intent(in) :: ref, n, sph, shls(0:3)
      real(dp), intent(in) :: a(0:), b(0:)
      character(len=*), intent(in) :: label
      real(dp), intent(in), optional :: size_of
      real(dp) :: scale, r
      integer :: m
      scale = maxval(abs(a(0:n-1)))
      if (present(size_of)) scale = size_of
      do m = 0, n - 1
         r = abs(a(m) - b(m)) / max(scale, ABS_FLOOR)
         ncmp(ref) = ncmp(ref) + 1
         if (abs(a(m) - b(m)) <= ABS_FLOOR) r = 0.0_dp
         if (r > worst(ref)) then
            worst(ref) = r
            write(wat(ref), '(A,A,I0,A,3(I0,1X),I0,A,I0)') trim(label), " sph=", sph, &
               " shells (", shls, ") m=", m
         end if
         if (.not. r <= TOL) nbad(ref) = nbad(ref) + 1
      end do
   end subroutine compare

end program int4c1e_check
