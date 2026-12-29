!
! The effective core potentials of a whole molecule: the matrix, its
! derivatives, and the gradient and second derivatives already contracted with
! a density.  cint_ecp does the same one shell pair at a time; this module
! shares the work between the pairs.  Written for this library, not translated.
!
! A potential on the nucleus C is
!
!    U = U_loc(r) + sum_lm |lm> U_l(r) <lm|,      U(r) = sum_k d_k r^(n_k - 2) exp(-z_k r^2)
!
! and the two terms are computed in different ways.
!
! THE LOCAL TERM is analytic.  A primitive pair is a sum of Hermite Gaussians
! about P with exponent p (McMurchie and Davidson, J. Comput. Phys. 26, 218
! (1978)), so all that is needed is
!
!    g(R^2) = integral exp(-p (r - P)^2) U_loc(|r - C|) dr,     R = P - C
!
! and its derivatives (2 d/dR^2)^m.  With q = p + z, a = p z/q and b = p^2/q,
! writing 1/r and 1/r^2 as integrals over Gaussians gives
!
!    n = 2 :  (pi/q)^(3/2) exp(-a R^2)
!    n = 1 :  2 pi/q       exp(-a R^2) int_0^1 exp(-b R^2 u^2) du
!    n = 0 :  2 pi^(3/2)/sqrt(q) exp(-a R^2) int_0^1 exp(-b R^2 (1 - v^2)) dv
!
! so each derivative brings down a factor -2 (a + b u^2) or -2 (a + b (1-v^2))
! and is a sum of positive terms over
!
!    F_j(T) = int_0^1 u^(2j)      exp(-T u^2) du        (the Boys function)
!    G_j(T) = int_0^1 (1 - v^2)^j exp(-T (1 - v^2)) dv
!
! both of which are tabulated.  n = 3 and 4 are minus the derivatives of
! n = 1 and 2 with respect to z.
!
! THE PROJECTED TERM separates,
!
!    <i|U_C|j> = sum_lm int r^2 U_l(r) F_i,lm(r) F_j,lm(r) dr,
!    F_i,lm(r) = int S_lm(w) i(r w) dw,
!
! so with one radial grid per nucleus C, F is a table made once per function,
! and the rest is a matrix product.  With A the centre of the function seen
! from C and R_l the contraction of exp(-a (r - A)^2) times the scaled Bessel
! function exp(-x) i_l(x), x = 2 a r A,
!
!    F_lm[1]          = 4 pi R_l(r) S_lm(A/|A|)
!    F_lm[(x-A_x) f]  = r sum_l'm' <lm|w_x|l'm'> F_l'm'[f] - A_x F_lm[f]
!
! where l' = l-1 and l+1 only.  The grid is Gauss-Legendre panels, halved until
! the steepest functions that matter on a panel are resolved.
!
! DERIVATIVES.  A primitive obeys d/dA_x x^i = 2 a x^(i+1) - i x^(i-1).  The
! derivative with respect to C is minus the sum of the other two.  Functions on
! C itself move with the potential and drop out of the projected term.
!
! PARTS.  The work is divided into `nparts` independent parts, so that a caller
! spreads them over threads or processes.  The object is read only after
! `ecp_mol_init`.
!
module cint_ecp_mol
   use cint_const, only: dp
   use cint_bas, only: ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, PTR_EXP, PTR_COEFF, PTR_COORD, &
                       BAS_SLOTS, ATM_SLOTS, cint_len_cart, cint_bas_is_sp
   use cint_cart2sph, only: cint_c2s_bra_sph
   use cint_g1e, only: cint_common_fac_sp
   use cint_ecp_num, only: RADI_POWER, SO_TYPE_OF, AS_ECPBAS_OFFSET, AS_NECPBAS
   implicit none
   private

   public :: ecp_mol_t
   public :: ecp_mol_init, ecp_mol_matrix, ecp_mol_gradient, ecp_mol_hessian, ecp_mol_deriv_matrices
   public :: ecp_mol_atom_parts, ecp_mol_row_derivatives

   real(dp), parameter :: PI = 3.1415926535897932384626433832795029_dp

   !> A product of Gaussians below exp(-REACH) is left out
   real(dp), parameter :: REACH = 42.0_dp
   !> Points in a radial panel, and the most that (half width)^2 times the
   !> exponent of the integrand may be: the rule is then good to 1e-13
   integer, parameter :: NP = 16
   real(dp), parameter :: PANEL = 4.0_dp
   !> Lanes: potentials handled at once in the local term
   integer, parameter :: NL = 4

   !> The table of F and G: Taylor steps of up to half of 1/TAB_INV, to TAB_MAX
   integer, parameter :: TAB_INV = 8, TAB_MAX = 100, TAB_TERMS = 8

   integer, parameter :: DO_MATRIX = 1, DO_GRADIENT = 2, DO_HESSIAN = 3, DO_DERIV = 4, DO_ROWS = 5

   !> Shells that share a nucleus and their exponents
   type :: family_t
      integer :: atom = 0          !! one based
      integer :: nprim = 0
      integer :: nfn = 0           !! contracted functions, each with all its components
      integer :: lmax = 0
      integer :: ncart = 0         !! Cartesian components of all the l present
      integer :: nao = 0
      real(dp) :: r(3) = 0.0_dp
      real(dp), allocatable :: ex(:)
      real(dp), allocatable :: co(:, :)    !! (nprim, nfn), with the s and p factors
      real(dp), allocatable :: cmax(:)     !! the largest coefficient of each primitive
      integer, allocatable :: l(:)         !! of each function
      integer, allocatable :: ao(:)        !! its first place in the matrix, one based
      integer, allocatable :: at(:)        !! its first component in the Cartesian list, less one
      integer, allocatable :: pw(:, :)     !! (3, ncart) powers of x, y and z
   end type family_t

   !> The potential of one nucleus
   type :: centre_t
      integer :: atom = 0
      real(dp) :: r(3) = 0.0_dp
      integer :: nloc = 0, nsemi = 0, lmax = -1
      integer, allocatable :: nl(:), ns(:), ls(:)
      real(dp), allocatable :: zl(:), dl(:), zs(:), ds(:)
      integer :: npanel = 0
      real(dp), allocatable :: panel(:, :) !! (2, npanel) where each begins and ends
   end type centre_t

   type :: ecp_mol_t
      integer :: natm = 0, nao = 0
      logical :: sph = .false.
      integer :: nparts = 0                !! independent parts of the work
      integer :: nfam = 0, ncen = 0, lmax = 0
      type(family_t), allocatable :: fam(:)
      type(centre_t), allocatable :: cen(:)
      logical :: any_local = .false.
      integer, allocatable :: part(:, :)   !! (2, nparts) family and 0, or -centre and panel
      ! Quadrature and tables
      real(dp) :: gx(NP) = 0.0_dp, gw(NP) = 0.0_dp
      integer :: jmax = 0
      real(dp), allocatable :: ftab(:, :), gtab(:, :)
      ! Hermite functions in order of their degree, and how each follows from others
      integer, allocatable :: hidx(:, :, :), hdir(:), hp1(:), hp2(:), hup(:, :)
      real(dp), allocatable :: hfac(:)
      ! <lm|w_x|l'm'>, up to four terms each, l'm' = l^2 + l + m + 1
      integer, allocatable :: nsh(:, :), jsh(:, :, :)
      real(dp), allocatable :: csh(:, :, :)
      ! Cartesian to spherical, (2l+1, ncart, l)
      real(dp), allocatable :: c2s(:, :, :)
   end type ecp_mol_t

contains

   ! ---- Setting up -----------------------------------------------------

   !> Read the shells and the potentials.  `ok` is false for a power of r that
   !> is not covered (n above 4), and the object is then not usable.
   subroutine ecp_mol_init(m, atm, natm, bas, nbas, env, sph, ok)
      type(ecp_mol_t), intent(out) :: m
      integer, intent(in) :: natm, nbas, atm(0:), bas(0:)
      real(dp), intent(in) :: env(0:)
      logical, intent(in) :: sph
      logical, intent(out) :: ok
      integer :: i, j, c, lsem

      m%natm = natm
      m%sph = sph
      call read_families(m, atm, bas, nbas, env)
      call read_centres(m, atm, bas, env, ok)
      if (.not. ok) return

      call gauss_legendre(m%gx, m%gw)
      m%nparts = 0
      if (m%ncen == 0) return

      lsem = 0
      do c = 1, m%ncen
         m%any_local = m%any_local .or. m%cen(c)%nloc > 0
         lsem = max(lsem, m%cen(c)%lmax)
         if (m%cen(c)%nsemi > 0) call make_panels(m, m%cen(c))
         m%nparts = m%nparts + m%cen(c)%npanel
      end do
      if (m%any_local) then
         m%nparts = m%nparts + m%nfam
         call make_tables(m)
      end if
      call make_hermite(m, 2*m%lmax + 2)
      call make_couplings(m, lsem + m%lmax + 2)
      call make_c2s(m)

      allocate (m%part(2, m%nparts))
      j = 0
      if (m%any_local) then
         do i = m%nfam, 1, -1
            j = j + 1
            m%part(:, j) = [i, 0]
         end do
      end if
      do c = 1, m%ncen
         do i = 1, m%cen(c)%npanel
            j = j + 1
            m%part(:, j) = [-c, i]
         end do
      end do
   end subroutine ecp_mol_init

   subroutine read_families(m, atm, bas, nbas, env)
      type(ecp_mol_t), intent(inout) :: m
      integer, intent(in) :: atm(0:), bas(0:), nbas
      real(dp), intent(in) :: env(0:)
      integer :: ish, jsh, k, row, np1, nc, l, sub, nsub, ic, f, n, ao, pe, pc, prow, nf
      integer :: famof(nbas), first(nbas), nfn(nbas), aosh(nbas)

      ! Which shells belong together
      m%nfam = 0
      ao = 1
      do ish = 1, nbas
         row = (ish - 1)*BAS_SLOTS
         np1 = bas(row + NPRIM_OF)
         pe = bas(row + PTR_EXP)
         nc = bas(row + NCTR_OF)
         aosh(ish) = ao
         if (cint_bas_is_sp(ish - 1, bas)) then
            ao = ao + 4*nc
            nc = 2*nc
         else
            ao = ao + nc*nfun(bas(row + ANG_OF), m%sph)
         end if
         famof(ish) = 0
         do f = m%nfam, 1, -1
            jsh = first(f)
            prow = (jsh - 1)*BAS_SLOTS
            if (bas(prow + ATOM_OF) /= bas(row + ATOM_OF)) cycle
            if (bas(prow + NPRIM_OF) /= np1) cycle
            if (any(env(bas(prow + PTR_EXP):bas(prow + PTR_EXP) + np1 - 1) /= env(pe:pe + np1 - 1))) cycle
            famof(ish) = f
            exit
         end do
         if (famof(ish) == 0) then
            m%nfam = m%nfam + 1
            famof(ish) = m%nfam
            first(m%nfam) = ish
            nfn(m%nfam) = 0
         end if
         nfn(famof(ish)) = nfn(famof(ish)) + nc
      end do
      m%nao = ao - 1

      allocate (m%fam(m%nfam))
      m%lmax = 0
      do f = 1, m%nfam
         row = (first(f) - 1)*BAS_SLOTS
         np1 = bas(row + NPRIM_OF)
         pe = bas(row + PTR_EXP)
         m%fam(f)%atom = bas(row + ATOM_OF) + 1
         m%fam(f)%nprim = np1
         m%fam(f)%nfn = nfn(f)
         k = atm(bas(row + ATOM_OF)*ATM_SLOTS + PTR_COORD)
         m%fam(f)%r = env(k:k + 2)
         allocate (m%fam(f)%ex(np1), m%fam(f)%co(np1, nfn(f)), m%fam(f)%cmax(np1))
         allocate (m%fam(f)%l(nfn(f)), m%fam(f)%ao(nfn(f)), m%fam(f)%at(nfn(f)))
         m%fam(f)%ex = env(pe:pe + np1 - 1)
         n = 0
         do ish = first(f), nbas
            if (famof(ish) /= f) cycle
            row = (ish - 1)*BAS_SLOTS
            nc = bas(row + NCTR_OF)
            nsub = 1
            if (cint_bas_is_sp(ish - 1, bas)) nsub = 2
            do sub = 1, nsub
               l = bas(row + ANG_OF)
               nf = nfun(l, m%sph)
               if (nsub == 2) then
                  l = sub - 1
                  nf = 4
               end if
               pc = bas(row + PTR_COEFF) + (sub - 1)*np1*nc
               do ic = 0, nc - 1
                  n = n + 1
                  m%fam(f)%l(n) = l
                  m%fam(f)%ao(n) = aosh(ish) + ic*nf + sub - 1
                  m%fam(f)%co(:, n) = env(pc + ic*np1:pc + ic*np1 + np1 - 1)*cint_common_fac_sp(l)
               end do
            end do
         end do
         do k = 1, np1
            m%fam(f)%cmax(k) = max(maxval(abs(m%fam(f)%co(k, :))), tiny(1.0_dp))
         end do
         m%fam(f)%lmax = maxval(m%fam(f)%l)
         m%lmax = max(m%lmax, m%fam(f)%lmax)
         m%fam(f)%nao = 0
         do n = 1, nfn(f)
            m%fam(f)%nao = m%fam(f)%nao + nfun(m%fam(f)%l(n), m%sph)
         end do
         ! The Cartesian components of every l that occurs
         n = 0
         allocate (m%fam(f)%pw(3, (m%fam(f)%lmax + 1)*(m%fam(f)%lmax + 2)*(m%fam(f)%lmax + 3)/6))
         do l = 0, m%fam(f)%lmax
            if (all(m%fam(f)%l /= l)) cycle
            where (m%fam(f)%l == l) m%fam(f)%at = n
            call powers(l, m%fam(f)%pw(:, n + 1:n + cint_len_cart(l)))
            n = n + cint_len_cart(l)
         end do
         m%fam(f)%ncart = n
      end do
   end subroutine read_families

   subroutine read_centres(m, atm, bas, env, ok)
      type(ecp_mol_t), intent(inout) :: m
      integer, intent(in) :: atm(0:), bas(0:)
      real(dp), intent(in) :: env(0:)
      logical, intent(out) :: ok
      integer :: necp, off, i, row, ia, k, n, c, pe, pc, pass, nloc, nsemi

      ok = .true.
      necp = int(env(AS_NECPBAS))
      off = int(env(AS_ECPBAS_OFFSET))
      m%ncen = 0
      allocate (m%cen(max(1, min(m%natm, max(necp, 0)))))
      do ia = 1, m%natm
         do pass = 1, 2
            nloc = 0
            nsemi = 0
            do i = 0, necp - 1
               row = (off + i)*BAS_SLOTS
               if (bas(row + ATOM_OF) /= ia - 1 .or. bas(row + SO_TYPE_OF) == 1) cycle
               n = bas(row + RADI_POWER)
               if (n < 0 .or. n > 4) then
                  ok = .false.
                  return
               end if
               pe = bas(row + PTR_EXP)
               pc = bas(row + PTR_COEFF)
               do k = 0, bas(row + NPRIM_OF) - 1
                  if (env(pc + k) == 0.0_dp) cycle
                  if (bas(row + ANG_OF) < 0) then
                     nloc = nloc + 1
                     if (pass == 1) cycle
                     m%cen(c)%nl(nloc) = n
                     m%cen(c)%zl(nloc) = env(pe + k)
                     m%cen(c)%dl(nloc) = env(pc + k)
                  else
                     nsemi = nsemi + 1
                     if (pass == 1) cycle
                     m%cen(c)%ns(nsemi) = n
                     m%cen(c)%ls(nsemi) = bas(row + ANG_OF)
                     m%cen(c)%zs(nsemi) = env(pe + k)
                     m%cen(c)%ds(nsemi) = env(pc + k)
                     m%cen(c)%lmax = max(m%cen(c)%lmax, bas(row + ANG_OF))
                  end if
               end do
            end do
            if (nloc + nsemi == 0) exit
            if (pass == 2) cycle
            m%ncen = m%ncen + 1
            c = m%ncen
            m%cen(c)%atom = ia
            k = atm((ia - 1)*ATM_SLOTS + PTR_COORD)
            m%cen(c)%r = env(k:k + 2)
            m%cen(c)%nloc = nloc
            m%cen(c)%nsemi = nsemi
            allocate (m%cen(c)%nl(nloc), m%cen(c)%zl(nloc), m%cen(c)%dl(nloc))
            allocate (m%cen(c)%ns(nsemi), m%cen(c)%ls(nsemi), m%cen(c)%zs(nsemi), m%cen(c)%ds(nsemi))
         end do
      end do
   end subroutine read_centres

   !> Functions of a shell
   pure integer function nfun(l, sph) result(n)
      integer, intent(in) :: l
      logical, intent(in) :: sph
      n = cint_len_cart(l)
      if (sph) n = 2*l + 1
   end function nfun

   !> The components of a shell in libcint's order
   pure subroutine powers(l, pw)
      integer, intent(in) :: l
      integer, intent(out) :: pw(:, :)
      integer :: i, j, n
      n = 0
      do i = l, 0, -1
         do j = l - i, 0, -1
            n = n + 1
            pw(1, n) = i
            pw(2, n) = j
            pw(3, n) = l - i - j
         end do
      end do
   end subroutine powers

   !> Gauss-Legendre points and weights on [-1, 1], by Newton's method
   pure subroutine gauss_legendre(x, w)
      real(dp), intent(out) :: x(:), w(:)
      integer :: n, i, k, it
      real(dp) :: z, p0, p1, p2, d

      n = size(x)
      do i = 1, n
         z = cos(PI*(real(i, dp) - 0.25_dp)/(real(n, dp) + 0.5_dp))
         do it = 1, 20
            p0 = 1.0_dp
            p1 = z
            do k = 2, n
               p2 = (real(2*k - 1, dp)*z*p1 - real(k - 1, dp)*p0)/real(k, dp)
               p0 = p1
               p1 = p2
            end do
            d = real(n, dp)*(z*p1 - p0)/(z*z - 1.0_dp)
            if (abs(p1/d) < 1.0e-15_dp) exit
            z = z - p1/d
         end do
         x(i) = z
         w(i) = 2.0_dp/((1.0_dp - z*z)*d*d)
      end do
   end subroutine gauss_legendre

   !> F_j and G_j at T = 0, 1/TAB_INV, ...: the two highest by quadrature, the
   !> others from them by recursions whose terms do not cancel
   subroutine make_tables(m)
      type(ecp_mol_t), intent(inout) :: m
      integer, parameter :: NQ = 72
      real(dp) :: x(NQ), w(NQ), u(NQ), y(NQ), t, et, f0, f1, g0, g1, e
      integer :: i, j, k

      m%jmax = 2*m%lmax + 2 + TAB_TERMS
      allocate (m%ftab(0:m%jmax, 0:TAB_INV*TAB_MAX), m%gtab(0:m%jmax, 0:TAB_INV*TAB_MAX))
      call gauss_legendre(x, w)
      x = 0.5_dp*(x + 1.0_dp)
      w = 0.5_dp*w
      do k = 1, NQ
         y(k) = w(k)*(1.0_dp - x(k)**2)**(m%jmax - 1)
         u(k) = w(k)*x(k)**(2*m%jmax)
      end do
      do i = 0, TAB_INV*TAB_MAX
         t = real(i, dp)/real(TAB_INV, dp)
         et = exp(-t)
         f1 = 0.0_dp
         g0 = 0.0_dp
         g1 = 0.0_dp
         do k = 1, NQ
            e = exp(-t*x(k)**2)
            f1 = f1 + u(k)*e
            e = exp(-t*(1.0_dp - x(k)**2))*y(k)
            g0 = g0 + e
            g1 = g1 + e*(1.0_dp - x(k)**2)
         end do
         f0 = f1
         m%ftab(m%jmax, i) = f0
         do j = m%jmax - 1, 0, -1
            m%ftab(j, i) = (2.0_dp*t*m%ftab(j + 1, i) + et)/real(2*j + 1, dp)
         end do
         m%gtab(m%jmax, i) = g1
         m%gtab(m%jmax - 1, i) = g0
         do j = m%jmax - 1, 1, -1
            m%gtab(j - 1, i) = (real(2*j + 1, dp)*m%gtab(j, i) &
                                + 2.0_dp*t*(m%gtab(j, i) - m%gtab(j + 1, i)))/real(2*j, dp)
         end do
      end do
   end subroutine make_tables

   !> The recursion R(t+1) = X R(t) + t R(t-1) as a list
   subroutine make_hermite(m, lh)
      type(ecp_mol_t), intent(inout) :: m
      integer, intent(in) :: lh
      integer :: n, d, t(3), p(3), k, i

      n = (lh + 1)*(lh + 2)*(lh + 3)/6
      allocate (m%hidx(0:lh, 0:lh, 0:lh), m%hdir(n), m%hp1(n), m%hp2(n), m%hfac(n), m%hup(3, n))
      m%hidx = 1
      m%hdir = 1
      m%hp1 = 1
      m%hp2 = 1
      m%hfac = 0.0_dp
      m%hup = 1
      n = 0
      do d = 0, lh
         do i = d, 0, -1
            do k = d - i, 0, -1
               n = n + 1
               t = [i, k, d - i - k]
               m%hidx(t(1), t(2), t(3)) = n
            end do
         end do
      end do
      n = 0
      do d = 0, lh
         do i = d, 0, -1
            do k = d - i, 0, -1
               n = n + 1
               t = [i, k, d - i - k]
               if (d < lh) m%hup(:, n) = [m%hidx(t(1) + 1, t(2), t(3)), m%hidx(t(1), t(2) + 1, t(3)), &
                                          m%hidx(t(1), t(2), t(3) + 1)]
               if (d == 0) cycle
               ! A direction with power one needs a single term
               m%hdir(n) = maxloc(t, dim=1)
               if (t(1) == 1) m%hdir(n) = 1
               if (t(2) == 1) m%hdir(n) = 2
               if (t(3) == 1) m%hdir(n) = 3
               p = t
               p(m%hdir(n)) = p(m%hdir(n)) - 1
               m%hp1(n) = m%hidx(p(1), p(2), p(3))
               m%hfac(n) = real(p(m%hdir(n)), dp)
               if (p(m%hdir(n)) == 0) cycle
               p(m%hdir(n)) = p(m%hdir(n)) - 1
               m%hp2(n) = m%hidx(p(1), p(2), p(3))
            end do
         end do
      end do
   end subroutine make_hermite

   !> <lm|w_x|l'm'> of real spherical harmonics S_lm ~ cos(m f) for m > 0 and
   !> sin(|m| f) for m < 0, without the Condon-Shortley phase
   !>
   !> From cos(t) and sin(t) times an associated Legendre function: with
   !> A(l,m)^2 = (l^2 - m^2)/(4l^2 - 1), B(l,m)^2 = (l+m)(l+m-1)/(4l^2 - 1),
   !>
   !>    cos(t) P(l,m) =  A(l+1,m) P(l+1,m)     + A(l,m) P(l-1,m)
   !>    sin(t) P(l,m) =  B(l+1,m+1) P(l+1,m+1) - B(l,-m) P(l-1,m+1)
   !>                  = -B(l+1,1-m) P(l+1,m-1) + B(l,m) P(l-1,m-1)
   subroutine make_couplings(m, lm)
      type(ecp_mol_t), intent(inout) :: m
      integer, intent(in) :: lm
      integer :: l, k, i, n
      real(dp) :: up, dn, h

      n = (lm + 1)**2
      allocate (m%nsh(3, n), m%jsh(4, 3, n), m%csh(4, 3, n))
      m%nsh = 0
      m%jsh = 1
      m%csh = 0.0_dp
      do l = 0, lm
         do k = 0, l
            ! k + 1 : up and dn are the parts with l+1 and l-1
            h = 0.5_dp
            if (k == 0) h = sqrt(0.5_dp)
            up = b(l + 1, k + 1)*h
            dn = -b(l, -k)*h
            call put(1, l, k, k + 1, up, dn)
            call put(2, l, k, -(k + 1), up, dn)
            if (k > 0) then
               call put(1, l, -k, -(k + 1), up, dn)
               call put(2, l, -k, k + 1, -up, -dn)
               ! k - 1
               h = 0.5_dp
               if (k == 1) h = sqrt(0.5_dp)
               up = -b(l + 1, 1 - k)*h
               dn = b(l, k)*h
               call put(1, l, k, k - 1, up, dn)
               call put(2, l, -k, k - 1, up, dn)
               if (k > 1) then
                  call put(1, l, -k, -(k - 1), up, dn)
                  call put(2, l, k, -(k - 1), -up, -dn)
               end if
            end if
            up = sqrt(real((l + 1)**2 - k*k, dp)/real(4*(l + 1)**2 - 1, dp))
            dn = 0.0_dp
            if (l > 0) dn = sqrt(real(l*l - k*k, dp)/real(4*l*l - 1, dp))
            call put(3, l, k, k, up, dn)
            if (k > 0) call put(3, l, -k, -k, up, dn)
         end do
      end do

   contains

      pure real(dp) function b(l1, m1)
         integer, intent(in) :: l1, m1
         b = 0.0_dp
         if (l1 > 0) b = sqrt(real((l1 + m1)*(l1 + m1 - 1), dp)/real(4*l1*l1 - 1, dp))
      end function b

      subroutine put(ax, l1, m1, m2, cup, cdn)
         integer, intent(in) :: ax, l1, m1, m2
         real(dp), intent(in) :: cup, cdn
         i = l1*l1 + l1 + m1 + 1
         if (l1 > 0 .and. abs(m2) <= l1 - 1) then
            m%nsh(ax, i) = m%nsh(ax, i) + 1
            m%jsh(m%nsh(ax, i), ax, i) = (l1 - 1)**2 + l1 - 1 + m2 + 1
            m%csh(m%nsh(ax, i), ax, i) = cdn
         end if
         if (l1 < lm .and. abs(m2) <= l1 + 1) then
            m%nsh(ax, i) = m%nsh(ax, i) + 1
            m%jsh(m%nsh(ax, i), ax, i) = (l1 + 1)**2 + l1 + 1 + m2 + 1
            m%csh(m%nsh(ax, i), ax, i) = cup
         end if
      end subroutine put

   end subroutine make_couplings

   subroutine make_c2s(m)
      type(ecp_mol_t), intent(inout) :: m
      real(dp), allocatable :: unit(:), row(:)
      integer :: l, i, nc, loc

      nc = cint_len_cart(m%lmax)
      allocate (m%c2s(nc, nc, 0:m%lmax), unit(0:nc - 1), row(0:nc - 1))
      m%c2s = 0.0_dp
      do l = 0, m%lmax
         do i = 1, cint_len_cart(l)
            if (l < 2 .or. .not. m%sph) then
               m%c2s(i, i, l) = 1.0_dp
               cycle
            end if
            unit = 0.0_dp
            unit(i - 1) = 1.0_dp
            loc = cint_c2s_bra_sph(row, 1, unit, l)
            m%c2s(1:2*l + 1, i, l) = row(0:2*l)
         end do
      end do
   end subroutine make_c2s

   !> Real spherical harmonics of a unit vector, up to l = lm
   subroutine harmonics(m, u, lm, s)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(in) :: u(3)
      integer, intent(in) :: lm
      real(dp), intent(out) :: s(:)
      integer :: l, k, sg, i, ax, t, j
      real(dp) :: sum, lead

      ! w_x S_i = sum_j c_j S_j, solved for the last j: the others are known by then
      s(1) = sqrt(0.25_dp/PI)
      do l = 0, lm - 1
         do k = 0, l + 1
            do sg = 1, merge(1, 2, k == 0)
               ! m of the target, and a source from which it is reached
               j = (l + 1)**2 + (l + 1) + merge(k, -k, sg == 1) + 1
               if (k <= l) then
                  ax = 3
                  i = l*l + l + merge(k, -k, sg == 1) + 1
               else
                  ! cos(kf): from cos((k-1)f); sin(kf): w_y cos((k-1)f)
                  ax = merge(1, 2, sg == 1)
                  i = l*l + l + (k - 1) + 1
               end if
               sum = u(ax)*s(i)
               lead = 1.0_dp
               do t = 1, m%nsh(ax, i)
                  if (m%jsh(t, ax, i) == j) then
                     lead = m%csh(t, ax, i)
                  else
                     sum = sum - m%csh(t, ax, i)*s(m%jsh(t, ax, i))
                  end if
               end do
               s(j) = sum/lead
            end do
         end do
      end do
   end subroutine harmonics

   ! ---- The radial grid ------------------------------------------------

   !> Panels for one nucleus, each short enough for every primitive that
   !> matters on it
   subroutine make_panels(m, c)
      type(ecp_mol_t), intent(in) :: m
      type(centre_t), intent(inout) :: c
      integer, parameter :: MOST = 4000
      real(dp) :: stack(2, 200), found(2, MOST), a0, a1, rmax, d
      integer :: top, f

      rmax = sqrt((REACH + 10.0_dp)/minval(c%zs))
      ! Functions end too
      a1 = 0.0_dp
      do f = 1, m%nfam
         d = norm2(m%fam(f)%r - c%r)
         a1 = max(a1, d + sqrt((REACH + 10.0_dp)/minval(m%fam(f)%ex)))
      end do
      rmax = min(rmax, a1)

      top = 1
      stack(:, 1) = [0.0_dp, rmax]
      c%npanel = 0
      do while (top > 0)
         a0 = stack(1, top)
         a1 = stack(2, top)
         top = top - 1
         d = sharpness(m, c, a0, a1)
         if (d < 0.0_dp) cycle
         if (0.25_dp*(a1 - a0)**2*d > PANEL .and. top < 198) then
            stack(:, top + 1) = [0.5_dp*(a0 + a1), a1]
            stack(:, top + 2) = [a0, 0.5_dp*(a0 + a1)]
            top = top + 2
         else
            c%npanel = c%npanel + 1
            if (c%npanel > MOST) error stop "libfint: too many radial panels in an ECP"
            found(:, c%npanel) = [a0, a1]
         end if
      end do
      allocate (c%panel(2, c%npanel))
      c%panel = found(:, 1:c%npanel)
   end subroutine make_panels

   !> The exponent of the steepest integrand on a panel, or -1 when there is none
   function sharpness(m, c, a0, a1) result(s)
      type(ecp_mol_t), intent(in) :: m
      type(centre_t), intent(in) :: c
      real(dp), intent(in) :: a0, a1
      real(dp) :: s, xu, xf, d, amax, zmax
      integer :: f, k

      s = -1.0_dp
      xu = minval(c%zs)*a0**2
      xf = huge(1.0_dp)
      do f = 1, m%nfam
         xf = min(xf, minval(m%fam(f)%ex)*away(m%fam(f)%r, c%r, a0, a1)**2)
      end do
      if (xu + 2.0_dp*xf > REACH + 5.0_dp) return
      amax = 0.0_dp
      do f = 1, m%nfam
         d = away(m%fam(f)%r, c%r, a0, a1)**2
         do k = 1, m%fam(f)%nprim
            if (m%fam(f)%ex(k)*d + xf + xu < REACH) amax = max(amax, m%fam(f)%ex(k))
         end do
      end do
      zmax = 0.0_dp
      do k = 1, c%nsemi
         if (c%zs(k)*a0**2 + 2.0_dp*xf < REACH) zmax = max(zmax, c%zs(k))
      end do
      s = 2.0_dp*amax + zmax
   end function sharpness

   !> How far the sphere through a function's centre is from a panel
   pure real(dp) function away(a, c, a0, a1) result(d)
      real(dp), intent(in) :: a(3), c(3), a0, a1
      real(dp) :: r
      r = norm2(a - c)
      d = max(0.0_dp, a0 - r, r - a1)
   end function away

   ! ---- Entry points ---------------------------------------------------

   !> Add the matrix, or one part of it, to `v`
   subroutine ecp_mol_matrix(m, v, part)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(inout) :: v(:, :)
      integer, intent(in), optional :: part
      real(dp) :: g(3, 1), h(3, 1, 3, 1), dv(1, 1, 3, 1), d(1, 1)
      call run(m, DO_MATRIX, d, v, g, h, dv, part)
   end subroutine ecp_mol_matrix

   !> Add the derivatives of tr(D V) with respect to the nuclei to `grad`, for
   !> a symmetric D
   subroutine ecp_mol_gradient(m, d, grad, part)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(in) :: d(:, :)
      real(dp), intent(inout) :: grad(:, :)
      integer, intent(in), optional :: part
      real(dp) :: v(1, 1), h(3, 1, 3, 1), dv(1, 1, 3, 1)
      call run(m, DO_GRADIENT, d, v, grad, h, dv, part)
   end subroutine ecp_mol_gradient

   !> Add the second derivatives of tr(D V) at fixed D to `hess`
   subroutine ecp_mol_hessian(m, d, hess, part)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(in) :: d(:, :)
      real(dp), intent(inout) :: hess(:, :, :, :)
      integer, intent(in), optional :: part
      real(dp) :: v(1, 1), g(3, 1), dv(1, 1, 3, 1)
      call run(m, DO_HESSIAN, d, v, g, hess, dv, part)
   end subroutine ecp_mol_hessian

   !> Add the derivatives of the matrix with respect to each nucleus to
   !> `dv(:, :, 3, natm)`
   subroutine ecp_mol_deriv_matrices(m, dv, part)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(inout) :: dv(:, :, :, :)
      integer, intent(in), optional :: part
      real(dp) :: v(1, 1), g(3, 1), h(3, 1, 3, 1), d(1, 1)
      call run(m, DO_DERIV, d, v, g, h, dv, part)
   end subroutine ecp_mol_deriv_matrices

   !> The parts of the work for the potential of one nucleus, numbered from 1:
   !> 0 when it has none
   pure integer function ecp_mol_atom_parts(m, atom) result(n)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: atom
      integer :: c
      n = 0
      do c = 1, m%ncen
         if (m%cen(c)%atom /= atom) cycle
         n = m%cen(c)%npanel
         if (m%cen(c)%nloc > 0) n = n + m%nfam
      end do
   end function ecp_mol_atom_parts

   !> Add < d mu/dX_mu | U_C | nu > to dv(mu, nu, x), with C the nucleus `atom`,
   !> counted from 1, and X_mu the centre of mu.  Rows of functions on C stay
   !> as they are.
   subroutine ecp_mol_row_derivatives(m, atom, dv, part)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: atom
      real(dp), intent(inout) :: dv(:, :, :)
      integer, intent(in), optional :: part
      integer :: c
      do c = 1, m%ncen
         if (m%cen(c)%atom == atom) call run_rows(m, c, size(dv, 1), size(dv, 2), dv, part)
      end do
   end subroutine ecp_mol_row_derivatives

   subroutine run_rows(m, c, n1, n2, dv, part)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: c, n1, n2
      real(dp), intent(inout) :: dv(n1, n2, 3, 1)
      integer, intent(in), optional :: part
      real(dp) :: v(1, 1), g(3, 1), h(3, 1, 3, 1), d(1, 1)
      integer :: i, i0, i1, j, nloc

      nloc = 0
      if (m%cen(c)%nloc > 0) nloc = m%nfam
      i0 = 1
      i1 = nloc + m%cen(c)%npanel
      if (present(part)) then
         i0 = max(part, 1)
         i1 = min(part, i1)
      end if
      do i = i0, i1
         if (i > nloc) then
            call projected_panel(m, m%cen(c), i - nloc, DO_ROWS, d, v, g, h, dv)
         else
            ! The long rows of pairs first
            do j = 1, m%nfam + 1 - i
               call local_pair(m, m%fam(m%nfam + 1 - i), m%fam(j), j == m%nfam + 1 - i, c, c, DO_ROWS, &
                               d, v, g, h, dv)
            end do
         end if
      end do
   end subroutine run_rows

   subroutine run(m, what, d, v, g, h, dv, part)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: what
      real(dp), intent(in) :: d(:, :)
      real(dp), intent(inout) :: v(:, :), g(:, :), h(:, :, :, :), dv(:, :, :, :)
      integer, intent(in), optional :: part
      integer :: i, i0, i1, j

      i0 = 1
      i1 = m%nparts
      if (present(part)) then
         i0 = max(part, 1)
         i1 = min(part, m%nparts)
      end if
      do i = i0, i1
         if (m%part(1, i) > 0) then
            do j = 1, m%part(1, i)
               call local_pair(m, m%fam(m%part(1, i)), m%fam(j), m%part(1, i) == j, 1, m%ncen, what, &
                               d, v, g, h, dv)
            end do
         else
            call projected_panel(m, m%cen(-m%part(1, i)), m%part(2, i), what, d, v, g, h, dv)
         end if
      end do
   end subroutine run

   ! ---- The local term -------------------------------------------------

   !> The local potentials of nuclei c0 to c1 over one pair of families
   subroutine local_pair(m, fa, fb, same, c0, c1, what, dens, v, grad, hess, dv)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      logical, intent(in) :: same
      integer, intent(in) :: c0, c1, what
      real(dp), intent(in) :: dens(:, :)
      real(dp), intent(inout) :: v(:, :), grad(:, :), hess(:, :, :, :), dv(:, :, :, :)

      integer :: la, lb, lab, ltop, nd, nh, nht, ia, ib, ic, k, n, x, y, i, j, nlane
      integer :: fi, fj, lane(NL), xy, mm
      real(dp) :: ab(3), rr, a, b, p, mu, xk, cm, alpha, f, pc(3), r2, gm(0:2*(m%lmax + 1)), w
      real(dp) :: xl(NL, 3), gl(NL, 0:2*(m%lmax + 1))
      real(dp) :: rh(NL, size(m%hdir), 0:2*(m%lmax + 1))
      real(dp) :: e(0:fa%lmax + fb%lmax, 0:fa%lmax, 0:fb%lmax, 3, 0:2)
      real(dp) :: hs(size(m%hdir)), hd(size(m%hdir), 0:9), hx(size(m%hdir))
      real(dp) :: blk(fa%ncart, fb%ncart), dc(fa%ncart, fb%ncart), hr(size(m%hdir), 3)
      real(dp), allocatable :: dfn(:, :, :, :)
      real(dp) :: fp(3, m%ncen), fr(3), fap(3)
      real(dp) :: pp(6, 0:2, m%ncen), pr(3, 3, 0:1, m%ncen), rrh(6), one(NL)
      real(dp), allocatable :: vb(:, :), vp(:, :, :, :), va(:, :, :), vr(:, :, :)
      logical :: keep
      integer, parameter :: XYA(6) = [1, 1, 1, 2, 2, 3], XYB(6) = [1, 2, 3, 2, 3, 3]

      la = fa%lmax
      lb = fb%lmax
      lab = la + lb
      nd = 0
      if (what == DO_GRADIENT .or. what == DO_DERIV .or. what == DO_ROWS) nd = 1
      if (what == DO_HESSIAN) nd = 2
      ltop = lab + nd
      nh = (lab + 1)*(lab + 2)*(lab + 3)/6
      nht = (ltop + 1)*(ltop + 2)*(ltop + 3)/6
      ab = fa%r - fb%r
      rr = dot_product(ab, ab)
      if (minval(fa%ex)*minval(fb%ex)/(minval(fa%ex) + minval(fb%ex))*rr > REACH + 20.0_dp) return
      f = 2.0_dp
      if (same) f = 1.0_dp

      if (what == DO_GRADIENT .or. what == DO_HESSIAN) then
         allocate (dfn(fa%ncart, fb%ncart, fa%nfn, fb%nfn))
         call cartesian_density(m, fa, fb, dens, dfn)
         if (maxval(abs(dfn)) == 0.0_dp) return
         fp = 0.0_dp
         fr = 0.0_dp
         fap = 0.0_dp
         pp = 0.0_dp
         pr = 0.0_dp
         rrh = 0.0_dp
      else if (what == DO_MATRIX) then
         allocate (vb(fa%nao, fb%nao))
         vb = 0.0_dp
      else
         allocate (vp(fa%nao, fb%nao, 3, c0:c1), va(fa%nao, fb%nao, 3), vr(fa%nao, fb%nao, 3))
         vp = 0.0_dp
         va = 0.0_dp
         vr = 0.0_dp
      end if

      do ib = 1, fb%nprim
         b = fb%ex(ib)
         do ia = 1, fa%nprim
            a = fa%ex(ia)
            p = a + b
            mu = a*b/p
            cm = log(fa%cmax(ia)*fb%cmax(ib))
            xk = mu*rr - cm
            if (xk > REACH) cycle
            alpha = a/p
            pc = alpha*fa%r + (1.0_dp - alpha)*fb%r
            hs = 0.0_dp
            hr = 0.0_dp
            keep = .false.

            ! The densities over Hermite functions first, where there is one
            nlane = 0
            do ic = c0, c1
               if (m%cen(ic)%nloc > 0) then
                  r2 = sum((pc - m%cen(ic)%r)**2)
                  call radial_derivatives(m, m%cen(ic), p, r2, xk, ltop, gm, x)
                  if (x > 0) then
                     if (.not. keep) then
                        keep = .true.
                        call expansion(e, la, lb, ab, a, b, nd)
                        if (what == DO_GRADIENT .or. what == DO_HESSIAN) then
                           call primitive_density(fa, fb, ia, ib, dfn, dc)
                           call hermite_densities(m, fa, fb, e, dc, nd, hd)
                        end if
                     end if
                     nlane = nlane + 1
                     lane(nlane) = ic
                     xl(nlane, :) = pc - m%cen(ic)%r
                     gl(nlane, 0:ltop) = gm(0:ltop)
                  end if
               end if
               if (nlane == 0 .or. (nlane < NL .and. ic < c1)) cycle
               ! Empty lanes hold zeros
               do k = nlane + 1, NL
                  xl(k, :) = 0.0_dp
                  gl(k, 0:ltop) = 0.0_dp
               end do
               call hermite_integrals(m, ltop, xl, gl, rh)
               select case (what)
               case (DO_MATRIX)
                  do n = 1, nh
                     hs(n) = hs(n) + sum(rh(:, n, 0))
                  end do
               case (DO_GRADIENT)
                  do n = 1, nh
                     hs(n) = hs(n) + sum(rh(:, n, 0))
                  end do
                  do x = 1, 3
                     one = 0.0_dp
                     do n = 1, nh
                        k = raised(m, n, x)
                        one = one + hd(n, 0)*rh(:, k, 0)
                     end do
                     do k = 1, nlane
                        fp(x, lane(k)) = fp(x, lane(k)) + f*one(k)
                        fap(x) = fap(x) + f*alpha*one(k)
                     end do
                  end do
               case (DO_HESSIAN)
                  do n = 1, nh
                     hs(n) = hs(n) + sum(rh(:, n, 0))
                  end do
                  do xy = 1, 6
                     one = 0.0_dp
                     do n = 1, nh
                        k = raised(m, raised(m, n, XYA(xy)), XYB(xy))
                        one = one + hd(n, 0)*rh(:, k, 0)
                     end do
                     do k = 1, nlane
                        do mm = 0, 2
                           pp(xy, mm, lane(k)) = pp(xy, mm, lane(k)) + f*alpha**mm*one(k)
                        end do
                     end do
                  end do
                  do y = 1, 3
                     do x = 1, 3
                        one = 0.0_dp
                        do n = 1, nh
                           k = raised(m, n, x)
                           one = one + hd(n, y)*rh(:, k, 0)
                        end do
                        do k = 1, nlane
                           pr(x, y, 0, lane(k)) = pr(x, y, 0, lane(k)) + f*one(k)
                           pr(x, y, 1, lane(k)) = pr(x, y, 1, lane(k)) + f*alpha*one(k)
                        end do
                     end do
                  end do
               case default
                  do n = 1, nh
                     hs(n) = hs(n) + sum(rh(:, n, 0))
                  end do
                  do x = 1, 3
                     do k = 1, nlane
                        do n = 1, nh
                           hx(n) = rh(k, raised(m, n, x), 0)
                           hr(n, x) = hr(n, x) + alpha*hx(n)
                        end do
                        call hermite_to_cart(m, fa, fb, e, [0, 0, 0], hx, blk)
                        call contract(m, fa, fb, ia, ib, blk, vp(:, :, x, lane(k)))
                     end do
                  end do
               end select
               nlane = 0
            end do
            if (.not. keep) cycle

            select case (what)
            case (DO_MATRIX)
               call hermite_to_cart(m, fa, fb, e, [0, 0, 0], hs, blk)
               call contract(m, fa, fb, ia, ib, blk, vb)
            case (DO_GRADIENT)
               do x = 1, 3
                  fr(x) = fr(x) + f*dot_product(hd(1:nh, x), hs(1:nh))
               end do
            case (DO_HESSIAN)
               do xy = 1, 6
                  rrh(xy) = rrh(xy) + f*dot_product(hd(1:nh, 3 + xy), hs(1:nh))
               end do
            case default
               do x = 1, 3
                  call hermite_to_cart(m, fa, fb, e, [0, 0, 0], hr(:, x), blk)
                  call contract(m, fa, fb, ia, ib, blk, va(:, :, x))
                  call hermite_to_cart(m, fa, fb, e, unit3(x), hs, blk)
                  call contract(m, fa, fb, ia, ib, blk, vr(:, :, x))
               end do
            end select
         end do
      end do

      ! d/dA = alpha d/dP + d/d(A-B),  d/dB = (1 - alpha) d/dP - d/d(A-B),  d/dC = -d/dP
      select case (what)
      case (DO_MATRIX)
         i = 0
         do fi = 1, fa%nfn
            j = 0
            do fj = 1, fb%nfn
               do y = 0, nfun(fb%l(fj), m%sph) - 1
                  do x = 0, nfun(fa%l(fi), m%sph) - 1
                     w = vb(i + x + 1, j + y + 1)
                     v(fa%ao(fi) + x, fb%ao(fj) + y) = v(fa%ao(fi) + x, fb%ao(fj) + y) + w
                     if (.not. same) v(fb%ao(fj) + y, fa%ao(fi) + x) = v(fb%ao(fj) + y, fa%ao(fi) + x) + w
                  end do
               end do
               j = j + nfun(fb%l(fj), m%sph)
            end do
            i = i + nfun(fa%l(fi), m%sph)
         end do
      case (DO_GRADIENT)
         do x = 1, 3
            grad(x, fa%atom) = grad(x, fa%atom) + fap(x) + fr(x)
            grad(x, fb%atom) = grad(x, fb%atom) + sum(fp(x, :)) - fap(x) - fr(x)
            do ic = 1, m%ncen
               grad(x, m%cen(ic)%atom) = grad(x, m%cen(ic)%atom) - fp(x, ic)
            end do
         end do
      case (DO_HESSIAN)
         call add_local_hessian()
      case default
         va = va + vr
         vr = -va
         do ic = c0, c1
            if (m%cen(ic)%nloc == 0) cycle
            vr = vr + vp(:, :, :, ic)
            if (what == DO_ROWS) cycle
            do x = 1, 3
               call add_block(m, fa, fb, same, -vp(:, :, x, ic), dv(:, :, x, m%cen(ic)%atom))
            end do
         end do
         if (what == DO_ROWS) then
            ! The rows of functions on the nucleus of the potential stay zero
            do x = 1, 3
               if (fa%atom /= m%cen(c0)%atom) call add_rows(m, fa, fb, va(:, :, x), dv(:, :, x, 1))
               if (.not. same .and. fb%atom /= m%cen(c0)%atom) &
                  call add_rows(m, fb, fa, transpose(vr(:, :, x)), dv(:, :, x, 1))
            end do
            return
         end if
         do x = 1, 3
            call add_block(m, fa, fb, same, va(:, :, x), dv(:, :, x, fa%atom))
            call add_block(m, fa, fb, same, vr(:, :, x), dv(:, :, x, fb%atom))
         end do
      end select

   contains

      subroutine add_local_hessian()
         integer :: i1, i2, iat, jat, c
         real(dp) :: q(3, 3, 0:2), s(3, 3), t(3, 3), rq(3, 3)
         iat = fa%atom
         jat = fb%atom
         do i1 = 1, 6
            rq(XYA(i1), XYB(i1)) = rrh(i1)
            rq(XYB(i1), XYA(i1)) = rrh(i1)
         end do
         hess(:, iat, :, iat) = hess(:, iat, :, iat) + rq
         hess(:, jat, :, jat) = hess(:, jat, :, jat) + rq
         hess(:, iat, :, jat) = hess(:, iat, :, jat) - rq
         hess(:, jat, :, iat) = hess(:, jat, :, iat) - rq
         do c = 1, m%ncen
            if (m%cen(c)%nloc == 0) cycle
            i2 = m%cen(c)%atom
            do i1 = 1, 6
               q(XYA(i1), XYB(i1), :) = pp(i1, :, c)
               q(XYB(i1), XYA(i1), :) = pp(i1, :, c)
            end do
            s = pr(:, :, 1, c)                      ! alpha d2/dP dR
            t = pr(:, :, 0, c) - s                  ! (1 - alpha) d2/dP dR
            hess(:, iat, :, iat) = hess(:, iat, :, iat) + q(:, :, 2) + s + transpose(s)
            hess(:, jat, :, jat) = hess(:, jat, :, jat) + q(:, :, 0) - 2.0_dp*q(:, :, 1) + q(:, :, 2) - t - transpose(t)
            rq = q(:, :, 1) - q(:, :, 2) - s + transpose(t)
            hess(:, iat, :, jat) = hess(:, iat, :, jat) + rq
            hess(:, jat, :, iat) = hess(:, jat, :, iat) + transpose(rq)
            rq = -q(:, :, 1) - transpose(pr(:, :, 0, c))
            hess(:, iat, :, i2) = hess(:, iat, :, i2) + rq
            hess(:, i2, :, iat) = hess(:, i2, :, iat) + transpose(rq)
            rq = q(:, :, 1) - q(:, :, 0) + transpose(pr(:, :, 0, c))
            hess(:, jat, :, i2) = hess(:, jat, :, i2) + rq
            hess(:, i2, :, jat) = hess(:, i2, :, jat) + transpose(rq)
            hess(:, i2, :, i2) = hess(:, i2, :, i2) + q(:, :, 0)
         end do
      end subroutine add_local_hessian

   end subroutine local_pair

   pure function unit3(x) result(u)
      integer, intent(in) :: x
      integer :: u(3)
      u = 0
      u(x) = 1
   end function unit3

   !> The Hermite function with one more in direction x
   pure integer function raised(m, n, x) result(k)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: n, x
      k = m%hup(x, n)
   end function raised

   !> (2 d/dR^2)^k of g, summed over the terms of one local potential.
   !> `n` returns how many of them count; `xk` is the exponent already spent.
   subroutine radial_derivatives(m, c, p, r2, xk, lt, g, n)
      type(ecp_mol_t), intent(in) :: m
      type(centre_t), intent(in) :: c
      real(dp), intent(in) :: p, r2, xk
      integer, intent(in) :: lt
      real(dp), intent(out) :: g(0:)
      integer, intent(out) :: n
      real(dp) :: q, a, b, pre, ex, fj(0:lt + 1), h(0:lt), hh(0:lt), a2, b2, t
      integer :: i, k

      n = 0
      g(0:lt) = 0.0_dp
      do i = 1, c%nloc
         q = p + c%zl(i)
         a = p*c%zl(i)/q
         ex = a*r2
         if (ex + xk > REACH + log(1.0_dp + abs(c%dl(i)))) cycle
         n = n + 1
         b = p*p/q
         ex = c%dl(i)*exp(-ex)
         a2 = -2.0_dp*a
         b2 = -2.0_dp*b
         select case (c%nl(i))
         case (2, 4)
            h(0) = (PI/q)*sqrt(PI/q)*ex
            do k = 1, lt
               h(k) = h(k - 1)*a2
            end do
            if (c%nl(i) == 4) then
               ! D^k (R^2 h) = R^2 D^k h + 2 k D^(k-1) h
               do k = lt, 1, -1
                  h(k) = ((1.5_dp + b*r2)*h(k) + 2.0_dp*real(k, dp)*b*h(k - 1))/q
               end do
               h(0) = (1.5_dp + b*r2)*h(0)/q
            end if
         case (1, 3)
            t = b*r2
            call boys(m, t, lt + 1, fj)
            pre = 2.0_dp*PI/q*ex
            if (c%nl(i) == 3) then
               do k = 0, lt
                  hh(k) = fj(k) - fj(k + 1)
               end do
               call binomials(hh, a2, b2, lt)
            end if
            h(0:lt) = fj(0:lt)
            call binomials(h, a2, b2, lt)
            if (c%nl(i) == 3) then
               do k = lt, 1, -1
                  h(k) = (h(k) + b*(r2*hh(k) + 2.0_dp*real(k, dp)*hh(k - 1)))/q
               end do
               h(0) = (h(0) + b*r2*hh(0))/q
            end if
            h = h*pre
         case default
            call dawson(m, b*r2, lt, h)
            call binomials(h, a2, b2, lt)
            h = h*(2.0_dp*PI*sqrt(PI/q)*ex)
         end select
         g(0:lt) = g(0:lt) + h
      end do
   end subroutine radial_derivatives

   !> From the moments x^j in h(j) to those of (a + b x)^j, in place
   pure subroutine binomials(h, a, b, n)
      integer, intent(in) :: n
      real(dp), intent(inout) :: h(0:n)
      real(dp), intent(in) :: a, b
      integer :: i, k
      ! After pass i, h(k) for k >= i is the moment of (a + b x)^i x^(k-i)
      do i = 1, n
         do k = n, i, -1
            h(k) = a*h(k - 1) + b*h(k)
         end do
      end do
   end subroutine binomials

   pure subroutine boys(m, t, n, f)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(in) :: t
      integer, intent(in) :: n
      real(dp), intent(out) :: f(0:n)
      integer :: j
      real(dp) :: e
      if (t < real(TAB_MAX, dp)) then
         call taylor(m%ftab, t, n, f)
      else
         e = exp(-t)
         f(0) = 0.5_dp*sqrt(PI/t)
         do j = 1, n
            f(j) = (real(2*j - 1, dp)*f(j - 1) - e)/(2.0_dp*t)
         end do
      end if
   end subroutine boys

   !> G_j
   pure subroutine dawson(m, t, n, f)
      type(ecp_mol_t), intent(in) :: m
      real(dp), intent(in) :: t
      integer, intent(in) :: n
      real(dp), intent(out) :: f(0:n)
      integer :: j, k
      real(dp) :: s, term, lead
      if (t < real(TAB_MAX, dp)) then
         call taylor(m%gtab, t, n, f)
      else
         ! dv = dx/(2 sqrt(1-x)), expanded about x = 0
         lead = 0.5_dp/t
         do j = 0, n
            term = lead
            s = term
            do k = 1, 40
               term = term*(real(k, dp) - 0.5_dp)*real(j + k, dp)/(real(k, dp)*t)
               s = s + term
               if (term < 1.0e-17_dp*s) exit
            end do
            f(j) = s
            lead = lead*real(j + 1, dp)/t
         end do
      end if
   end subroutine dawson

   !> Both tables obey df_j/dt = -f_(j+1)
   pure subroutine taylor(tab, t, n, f)
      real(dp), intent(in) :: tab(0:, 0:), t
      integer, intent(in) :: n
      real(dp), intent(out) :: f(0:n)
      integer :: i, j, k
      real(dp) :: d
      real(dp), parameter :: INV(TAB_TERMS) = [1.0_dp, 1.0_dp/2, 1.0_dp/3, 1.0_dp/4, 1.0_dp/5, 1.0_dp/6, &
                                               1.0_dp/7, 1.0_dp/8]
      i = nint(t*TAB_INV)
      d = real(i, dp)/TAB_INV - t
      do j = 0, n
         f(j) = tab(j + TAB_TERMS - 1, i)
      end do
      do k = TAB_TERMS - 1, 1, -1
         do j = 0, n
            f(j) = tab(j + k - 1, i) + d*INV(k)*f(j)
         end do
      end do
   end subroutine taylor

   !> Derivatives of g(R^2) with respect to R, up to order lt, from g(:, k)
   subroutine hermite_integrals(m, lt, x, g, r)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: lt
      real(dp), intent(in) :: x(NL, 3), g(NL, 0:lt)
      real(dp), intent(inout) :: r(NL, size(m%hdir), 0:lt)
      integer :: d, k, n, n0, n1, i, p1, p2, ax
      real(dp) :: f

      do k = 0, lt
         r(:, 1, k) = g(:, k)
      end do
      n1 = 1
      do d = 1, lt
         n0 = n1 + 1
         n1 = (d + 1)*(d + 2)*(d + 3)/6
         do k = 0, lt - d
            do n = n0, n1
               p1 = m%hp1(n)
               p2 = m%hp2(n)
               ax = m%hdir(n)
               f = m%hfac(n)
               if (f == 0.0_dp) then
                  !$omp simd
                  do i = 1, NL
                     r(i, n, k) = x(i, ax)*r(i, p1, k + 1)
                  end do
               else
                  !$omp simd
                  do i = 1, NL
                     r(i, n, k) = x(i, ax)*r(i, p1, k + 1) + f*r(i, p2, k + 1)
                  end do
               end if
            end do
         end do
      end do
   end subroutine hermite_integrals

   !> The expansion of x_A^i x_B^j exp(-a x_A^2 - b x_B^2) in Hermite Gaussians,
   !> and its derivatives with respect to A - B at fixed P
   pure subroutine expansion(e, la, lb, ab, a, b, nd)
      integer, intent(in) :: la, lb, nd
      real(dp), intent(out) :: e(0:la + lb, 0:la, 0:lb, 3, 0:2)
      real(dp), intent(in) :: ab(3), a, b
      real(dp) :: p, mu, h, pa, pb, da, db
      integer :: ax, i, j, t, k

      p = a + b
      mu = a*b/p
      h = 0.5_dp/p
      da = -b/p
      db = a/p
      do k = 0, nd
         do ax = 1, 3
            e(:, :, :, ax, k) = 0.0_dp
         end do
      end do
      do ax = 1, 3
         pa = da*ab(ax)
         pb = db*ab(ax)
         e(0, 0, 0, ax, 0) = exp(-mu*ab(ax)**2)
         if (nd > 0) e(0, 0, 0, ax, 1) = -2.0_dp*mu*ab(ax)*e(0, 0, 0, ax, 0)
         if (nd > 1) e(0, 0, 0, ax, 2) = (4.0_dp*(mu*ab(ax))**2 - 2.0_dp*mu)*e(0, 0, 0, ax, 0)
         do k = 0, nd
            do j = 0, lb
               do i = 0, la
                  if (i > 0) then
                     do t = 0, i + j
                        e(t, i, j, ax, k) = pa*e(t, i - 1, j, ax, k)
                        if (t > 0) e(t, i, j, ax, k) = e(t, i, j, ax, k) + h*e(t - 1, i - 1, j, ax, k)
                        if (t < i + j) e(t, i, j, ax, k) = e(t, i, j, ax, k) + real(t + 1, dp)*e(t + 1, i - 1, j, ax, k)
                        if (k > 0) e(t, i, j, ax, k) = e(t, i, j, ax, k) + real(k, dp)*da*e(t, i - 1, j, ax, k - 1)
                     end do
                  else if (j > 0) then
                     do t = 0, j
                        e(t, 0, j, ax, k) = pb*e(t, 0, j - 1, ax, k)
                        if (t > 0) e(t, 0, j, ax, k) = e(t, 0, j, ax, k) + h*e(t - 1, 0, j - 1, ax, k)
                        if (t < j) e(t, 0, j, ax, k) = e(t, 0, j, ax, k) + real(t + 1, dp)*e(t + 1, 0, j - 1, ax, k)
                        if (k > 0) e(t, 0, j, ax, k) = e(t, 0, j, ax, k) + real(k, dp)*db*e(t, 0, j - 1, ax, k - 1)
                     end do
                  end if
               end do
            end do
         end do
      end do
   end subroutine expansion

   !> The primitive block of a pair of families from sums over Hermite functions
   pure subroutine hermite_to_cart(m, fa, fb, e, o, h, blk)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      real(dp), intent(in) :: e(0:fa%lmax + fb%lmax, 0:fa%lmax, 0:fb%lmax, 3, 0:2)
      integer, intent(in) :: o(3)          !! order of the derivative in each direction
      real(dp), intent(in) :: h(:)
      real(dp), intent(out) :: blk(fa%ncart, fb%ncart)
      integer :: i, j, ix, iy, iz, jx, jy, jz, t, u, w
      real(dp) :: s, sy, sz

      do j = 1, fb%ncart
         jx = fb%pw(1, j)
         jy = fb%pw(2, j)
         jz = fb%pw(3, j)
         do i = 1, fa%ncart
            ix = fa%pw(1, i)
            iy = fa%pw(2, i)
            iz = fa%pw(3, i)
            s = 0.0_dp
            do w = 0, iz + jz
               sz = 0.0_dp
               do u = 0, iy + jy
                  sy = 0.0_dp
                  do t = 0, ix + jx
                     sy = sy + e(t, ix, jx, 1, o(1))*h(m%hidx(t, u, w))
                  end do
                  sz = sz + e(u, iy, jy, 2, o(2))*sy
               end do
               s = s + e(w, iz, jz, 3, o(3))*sz
            end do
            blk(i, j) = s
         end do
      end do
   end subroutine hermite_to_cart

   !> The other way: the density over Hermite functions, in hd(:, 0), its first
   !> derivatives with respect to A - B in 1..3 and its second ones in 4..9
   subroutine hermite_densities(m, fa, fb, e, d, nd, hd)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      real(dp), intent(in) :: e(0:fa%lmax + fb%lmax, 0:fa%lmax, 0:fb%lmax, 3, 0:2)
      real(dp), intent(in) :: d(fa%ncart, fb%ncart)
      integer, intent(in) :: nd
      real(dp), intent(inout) :: hd(:, 0:)
      integer, parameter :: O(3, 0:9) = reshape([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, &
                                                 2, 0, 0, 1, 1, 0, 1, 0, 1, 0, 2, 0, 0, 1, 1, 0, 0, 2], [3, 10])
      integer :: i, j, t, u, w, k, last, nh, l, ox, oy, oz
      integer :: ix, iy, iz, jx, jy, jz
      real(dp) :: fz, fy

      l = fa%lmax + fb%lmax
      nh = (l + 1)*(l + 2)*(l + 3)/6
      last = 0
      if (nd == 1) last = 3
      if (nd == 2) last = 9
      do k = 0, last
         hd(1:nh, k) = 0.0_dp
         ox = O(1, k)
         oy = O(2, k)
         oz = O(3, k)
         do j = 1, fb%ncart
            jx = fb%pw(1, j)
            jy = fb%pw(2, j)
            jz = fb%pw(3, j)
            do i = 1, fa%ncart
               if (d(i, j) == 0.0_dp) cycle
               ix = fa%pw(1, i)
               iy = fa%pw(2, i)
               iz = fa%pw(3, i)
               do w = 0, iz + jz
                  fz = d(i, j)*e(w, iz, jz, 3, oz)
                  do u = 0, iy + jy
                     fy = fz*e(u, iy, jy, 2, oy)
                     do t = 0, ix + jx
                        hd(m%hidx(t, u, w), k) = hd(m%hidx(t, u, w), k) + fy*e(t, ix, jx, 1, ox)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine hermite_densities

   !> The density of each pair of functions, over Cartesian components
   subroutine cartesian_density(m, fa, fb, d, dfn)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      real(dp), intent(in) :: d(:, :)
      real(dp), intent(out) :: dfn(fa%ncart, fb%ncart, fa%nfn, fb%nfn)
      integer :: fi, fj, i, j, ii, jj, li, lj
      real(dp) :: t(cint_len_cart(fa%lmax))

      dfn = 0.0_dp
      do fj = 1, fb%nfn
         lj = fb%l(fj)
         do fi = 1, fa%nfn
            li = fa%l(fi)
            do jj = 1, nfun(lj, m%sph)
               do i = 1, cint_len_cart(li)
                  t(i) = 0.0_dp
                  do ii = 1, nfun(li, m%sph)
                     t(i) = t(i) + m%c2s(ii, i, li)*d(fa%ao(fi) + ii - 1, fb%ao(fj) + jj - 1)
                  end do
               end do
               do j = 1, cint_len_cart(lj)
                  if (m%c2s(jj, j, lj) == 0.0_dp) cycle
                  do i = 1, cint_len_cart(li)
                     dfn(fa%at(fi) + i, fb%at(fj) + j, fi, fj) = dfn(fa%at(fi) + i, fb%at(fj) + j, fi, fj) &
                                                                 + m%c2s(jj, j, lj)*t(i)
                  end do
               end do
            end do
         end do
      end do
   end subroutine cartesian_density

   !> ... and the density of one pair of primitives
   pure subroutine primitive_density(fa, fb, ia, ib, dfn, d)
      type(family_t), intent(in) :: fa, fb
      integer, intent(in) :: ia, ib
      real(dp), intent(in) :: dfn(fa%ncart, fb%ncart, fa%nfn, fb%nfn)
      real(dp), intent(out) :: d(fa%ncart, fb%ncart)
      integer :: fi, fj, i, j

      d = 0.0_dp
      do fj = 1, fb%nfn
         do fi = 1, fa%nfn
            do j = fb%at(fj) + 1, fb%at(fj) + cint_len_cart(fb%l(fj))
               do i = fa%at(fi) + 1, fa%at(fi) + cint_len_cart(fa%l(fi))
                  d(i, j) = d(i, j) + fa%co(ia, fi)*fb%co(ib, fj)*dfn(i, j, fi, fj)
               end do
            end do
         end do
      end do
   end subroutine primitive_density

   !> Add a primitive block to the contracted one, with the transformation
   subroutine contract(m, fa, fb, ia, ib, blk, v)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      integer, intent(in) :: ia, ib
      real(dp), intent(in) :: blk(fa%ncart, fb%ncart)
      real(dp), intent(inout) :: v(fa%nao, fb%nao)
      integer :: fi, fj, i, j, ii, jj, li, lj, oi, oj, ni, nj
      real(dp) :: c, s, t(cint_len_cart(fa%lmax))

      oj = 0
      do fj = 1, fb%nfn
         lj = fb%l(fj)
         nj = nfun(lj, m%sph)
         oi = 0
         do fi = 1, fa%nfn
            li = fa%l(fi)
            ni = nfun(li, m%sph)
            c = fa%co(ia, fi)*fb%co(ib, fj)
            if (.not. m%sph .or. (li < 2 .and. lj < 2)) then
               do j = 1, nj
                  do i = 1, ni
                     v(oi + i, oj + j) = v(oi + i, oj + j) + c*blk(fa%at(fi) + i, fb%at(fj) + j)
                  end do
               end do
            else
               do jj = 1, nj
                  do i = 1, cint_len_cart(li)
                     t(i) = 0.0_dp
                     do j = 1, cint_len_cart(lj)
                        t(i) = t(i) + m%c2s(jj, j, lj)*blk(fa%at(fi) + i, fb%at(fj) + j)
                     end do
                  end do
                  do ii = 1, ni
                     s = 0.0_dp
                     do i = 1, cint_len_cart(li)
                        s = s + m%c2s(ii, i, li)*t(i)
                     end do
                     v(oi + ii, oj + jj) = v(oi + ii, oj + jj) + c*s
                  end do
               end do
            end if
            oi = oi + ni
         end do
         oj = oj + nj
      end do
   end subroutine contract

   !> Put the block of a pair of families in its place, and its transpose
   subroutine add_block(m, fa, fb, same, b, v)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      logical, intent(in) :: same
      real(dp), intent(in) :: b(fa%nao, fb%nao)
      real(dp), intent(inout) :: v(:, :)
      integer :: fi, fj, i, j, x, y

      j = 0
      do fj = 1, fb%nfn
         do y = fb%ao(fj), fb%ao(fj) + nfun(fb%l(fj), m%sph) - 1
            j = j + 1
            i = 0
            do fi = 1, fa%nfn
               do x = fa%ao(fi), fa%ao(fi) + nfun(fa%l(fi), m%sph) - 1
                  i = i + 1
                  v(x, y) = v(x, y) + b(i, j)
                  if (.not. same) v(y, x) = v(y, x) + b(i, j)
               end do
            end do
         end do
      end do
   end subroutine add_block

   !> The block of a pair of families, without the transpose
   subroutine add_rows(m, fa, fb, b, v)
      type(ecp_mol_t), intent(in) :: m
      type(family_t), intent(in) :: fa, fb
      real(dp), intent(in) :: b(fa%nao, fb%nao)
      real(dp), intent(inout) :: v(:, :)
      call add_block(m, fa, fb, .true., b, v)
   end subroutine add_rows

   ! ---- The projected term ---------------------------------------------

   !> The projected potential of nucleus `c` on one of its radial panels
   subroutine projected_panel(m, c, ip, what, d, v, grad, hess, dv)
      type(ecp_mol_t), intent(in) :: m
      type(centre_t), intent(in) :: c
      integer, intent(in) :: ip, what
      real(dp), intent(in) :: d(:, :)
      real(dp), intent(inout) :: v(:, :), grad(:, :), hess(:, :, :, :), dv(:, :, :, :)

      integer :: nact, nrow, nd, i, j, k, l, at, ncol, n, r0, r1
      integer :: iao(m%nao), iat(m%nao), list(m%nao)
      real(dp) :: r(NP), wt(NP, 0:c%lmax), a0, a1, half, xu, xf, own(m%nfam)
      ! Allocated and not automatic, here and below: with g functions they are
      ! too large for the stack of a thread
      real(dp), allocatable :: f(:, :), df(:, :, :), ddf(:, :, :), t(:, :, :, :), fl(:, :), dfl(:, :, :)

      a0 = c%panel(1, ip)
      a1 = c%panel(2, ip)
      half = 0.5_dp*(a1 - a0)
      r = 0.5_dp*(a0 + a1) + half*m%gx
      wt = 0.0_dp
      do k = 1, c%nsemi
         l = c%ls(k)
         wt(:, l) = wt(:, l) + half*m%gw*c%ds(k)*r**c%ns(k)*exp(-c%zs(k)*r*r)
      end do

      ! The functions that reach this panel, atom by atom
      xu = minval(c%zs)*a0**2
      do i = 1, m%nfam
         own(i) = minval(m%fam(i)%ex)*away(m%fam(i)%r, c%r, a0, a1)**2
      end do
      xf = minval(own) + xu
      nact = 0
      n = 0
      do i = 1, m%nfam
         if (own(i) + xf > REACH) cycle
         nact = nact + m%fam(i)%nao
         if (m%fam(i)%atom /= c%atom) n = n + 1
      end do
      if (nact == 0 .or. (n == 0 .and. what /= DO_MATRIX)) return
      nd = 0
      if (what == DO_GRADIENT .or. what == DO_DERIV .or. what == DO_ROWS) nd = 1
      if (what == DO_HESSIAN) nd = 2
      nrow = NP*(c%lmax + 1)**2
      allocate (f(nrow, nact), df(nrow, merge(nact, 0, nd > 0), 3), ddf(nrow, merge(nact, 0, nd > 1), 6))
      k = m%lmax + nd
      allocate (t(NP, (c%lmax + k + 1)**2, (k + 1)*(k + 2)*(k + 3)/6, 0:nd))
      ncol = 0
      do at = 1, m%natm
         do i = 1, m%nfam
            if (m%fam(i)%atom /= at .or. own(i) + xf > REACH) cycle
            call family_values(m, c, m%fam(i), r, a0, a1, REACH - xf, nd, ncol, t, f, df, ddf)
            do k = 1, m%fam(i)%nfn
               do j = 1, nfun(m%fam(i)%l(k), m%sph)
                  ncol = ncol + 1
                  iao(ncol) = m%fam(i)%ao(k) + j - 1
                  iat(ncol) = at
               end do
            end do
         end do
      end do

      do l = 0, c%lmax
         if (maxval(abs(wt(:, l)))*exp(-2.0_dp*minval(own)) < exp(-REACH)) cycle
         r0 = l*l*NP + 1
         r1 = (l + 1)**2*NP
         ! A function on the nucleus itself has few l
         n = 0
         do i = 1, nact
            if (iat(i) == c%atom) then
               if (all(f(r0:r1, i) == 0.0_dp)) cycle
            end if
            n = n + 1
            list(n) = i
         end do
         if (n == 0) cycle
         allocate (fl(r1 - r0 + 1, n))
         do i = 1, n
            fl(:, i) = f(r0:r1, list(i))
         end do
         if (what == DO_MATRIX .or. what == DO_DERIV .or. what == DO_ROWS) then
            call channel_matrix(c, l, n, wt(:, l), fl, df(r0:r1, :, :), list, iao, iat, what, v, dv)
         else
            allocate (dfl(r1 - r0 + 1, n, 3))
            do k = 1, 3
               do i = 1, n
                  dfl(:, i, k) = df(r0:r1, list(i), k)
               end do
            end do
            call channel_density(m, c, l, n, wt(:, l), fl, dfl, ddf(r0:r1, :, :), list, iao, iat, what, d, grad, hess)
            deallocate (dfl)
         end if
         deallocate (fl)
      end do
   end subroutine projected_panel

   !> The matrix, or its derivatives, from one l of the projector
   subroutine channel_matrix(c, l, n, wt, f, df, list, iao, iat, what, v, dv)
      type(centre_t), intent(in) :: c
      integer, intent(in) :: l, n, what
      integer, intent(in) :: list(:), iao(:), iat(:)
      real(dp), intent(in) :: wt(NP)
      real(dp), intent(in) :: f(NP*(2*l + 1), n)      !! packed: column i is function list(i)
      real(dp), intent(in) :: df(:, :, :)             !! not packed
      real(dp), intent(inout) :: v(:, :), dv(:, :, :, :)

      integer :: i, j, k, x, ig, jg, at, nmove
      integer :: move(n)
      real(dp), allocatable :: z(:, :), g(:, :), p(:, :)

      allocate (z(NP*(2*l + 1), n))
      do i = 1, n
         do k = 0, 2*l
            z(k*NP + 1:(k + 1)*NP, i) = wt*f(k*NP + 1:(k + 1)*NP, i)
         end do
      end do

      if (what == DO_MATRIX) then
         allocate (p(n + 1, n))
         call products(f, z, .true., p)
         do j = 1, n
            jg = iao(list(j))
            do i = 1, j - 1
               ig = iao(list(i))
               v(ig, jg) = v(ig, jg) + p(i, j)
               v(jg, ig) = v(jg, ig) + p(i, j)
            end do
            v(jg, jg) = v(jg, jg) + p(j, j)
         end do
         return
      end if

      nmove = 0
      do i = 1, n
         if (iat(list(i)) == c%atom) cycle
         nmove = nmove + 1
         move(nmove) = i
      end do
      if (nmove == 0) return
      allocate (g(NP*(2*l + 1), nmove), p(n, nmove))
      do x = 1, 3
         do j = 1, nmove
            g(:, j) = df(:, list(move(j)), x)
         end do
         call products(z, g, .false., p)
         do j = 1, nmove
            at = iat(list(move(j)))
            jg = iao(list(move(j)))
            if (what == DO_ROWS) then
               do i = 1, n
                  dv(jg, iao(list(i)), x, 1) = dv(jg, iao(list(i)), x, 1) + p(i, j)
               end do
               cycle
            end if
            do i = 1, n
               ig = iao(list(i))
               dv(ig, jg, x, at) = dv(ig, jg, x, at) + p(i, j)
               dv(ig, jg, x, c%atom) = dv(ig, jg, x, c%atom) - p(i, j)
            end do
            do i = 1, n
               ig = iao(list(i))
               dv(jg, ig, x, at) = dv(jg, ig, x, at) + p(i, j)
               dv(jg, ig, x, c%atom) = dv(jg, ig, x, c%atom) - p(i, j)
            end do
         end do
      end do
   end subroutine channel_matrix

   !> The first or second derivatives of the energy from one l of the projector
   subroutine channel_density(m, c, l, n, wt, f, df, ddf, list, iao, iat, what, d, grad, hess)
      type(ecp_mol_t), intent(in) :: m
      type(centre_t), intent(in) :: c
      integer, intent(in) :: l, n, what
      integer, intent(in) :: list(:), iao(:), iat(:)
      real(dp), intent(in) :: wt(NP)
      real(dp), intent(in) :: f(NP*(2*l + 1), n), df(NP*(2*l + 1), n, 3) !! packed
      real(dp), intent(in) :: ddf(:, :, :)                              !! not packed
      real(dp), intent(in) :: d(:, :)
      real(dp), intent(inout) :: grad(:, :), hess(:, :, :, :)

      integer :: i, j, k, kk, x, y, xy, bt, nat, i0, i1
      integer :: first(m%natm + 1), atom(m%natm)
      real(dp) :: s, b(3, 3), w2(NP*(2*l + 1)), dd2(NP*(2*l + 1))
      real(dp), allocatable :: z(:, :), dd(:, :), hb(:, :, :, :)
      integer, parameter :: XYA(6) = [1, 1, 1, 2, 2, 3], XYB(6) = [1, 2, 3, 2, 3, 3]

      do k = 0, 2*l
         w2(k*NP + 1:(k + 1)*NP) = 2.0_dp*wt
      end do
      bt = c%atom
      nat = 0
      do i = 1, n
         if (nat > 0) then
            if (atom(nat) == iat(list(i))) cycle
         end if
         nat = nat + 1
         atom(nat) = iat(list(i))
         first(nat) = i
      end do
      first(nat + 1) = n + 1

      allocate (z(NP*(2*l + 1), n), dd(n, n))
      do j = 1, n
         do i = 1, n
            dd(i, j) = d(iao(list(i)), iao(list(j)))
         end do
      end do

      if (what == DO_HESSIAN) then
         ! Between the nuclei of the functions; the rest follows by translation
         allocate (hb(3, 3, nat, nat))
         hb = 0.0_dp
      end if
      do k = 1, nat
         if (atom(k) == bt) cycle
         i0 = first(k)
         i1 = first(k + 1) - 1
         call combine(f, dd(:, i0:i1), w2, z(:, i0:i1))
         if (what == DO_GRADIENT) then
            do x = 1, 3
               s = 0.0_dp
               do j = i0, i1
                  s = s + dotp(df(:, j, x), z(:, j))
               end do
               grad(x, atom(k)) = grad(x, atom(k)) + s
               grad(x, bt) = grad(x, bt) - s
            end do
         else
            do xy = 1, 6
               s = 0.0_dp
               do j = i0, i1
                  dd2 = ddf(:, list(j), xy)
                  s = s + dotp(dd2, z(:, j))
               end do
               hb(XYA(xy), XYB(xy), k, k) = s
               hb(XYB(xy), XYA(xy), k, k) = s
            end do
         end if
      end do
      if (what == DO_GRADIENT) return

      do kk = 1, nat
         if (atom(kk) == bt) cycle
         i0 = first(kk)
         i1 = first(kk + 1) - 1
         do y = 1, 3
            call combine(df(:, i0:i1, y), dd(i0:i1, 1:i1), w2, z(:, 1:i1))
            do k = 1, kk
               if (atom(k) == bt) cycle
               do x = 1, 3
                  s = 0.0_dp
                  do i = first(k), first(k + 1) - 1
                     s = s + dotp(df(:, i, x), z(:, i))
                  end do
                  hb(x, y, k, kk) = hb(x, y, k, kk) + s
                  if (k /= kk) hb(y, x, kk, k) = hb(y, x, kk, k) + s
               end do
            end do
         end do
      end do
      do kk = 1, nat
         do k = 1, nat
            b = hb(:, :, k, kk)
            hess(:, atom(k), :, atom(kk)) = hess(:, atom(k), :, atom(kk)) + b
            hess(:, atom(k), :, bt) = hess(:, atom(k), :, bt) - b
            hess(:, bt, :, atom(kk)) = hess(:, bt, :, atom(kk)) - b
            hess(:, bt, :, bt) = hess(:, bt, :, bt) + b
         end do
      end do
   end subroutine channel_density

   real(dp) function dotp(a, b) result(s)
      real(dp), intent(in), contiguous :: a(:), b(:)
      integer :: i
      s = 0.0_dp
      !$omp simd reduction(+:s)
      do i = 1, size(a)
         s = s + a(i)*b(i)
      end do
   end function dotp

   !> p = a^T b, of which only the upper triangle when `upper`
   subroutine products(a, b, upper, p)
      real(dp), intent(in), contiguous :: a(:, :), b(:, :)
      logical, intent(in) :: upper
      real(dp), intent(out) :: p(:, :)
      integer :: i, j, k, n, top
      real(dp) :: s1, s2, s3, s4, t1, t2, t3, t4

      n = size(a, 2)
      do j = 1, size(b, 2) - 1, 2
         top = n
         if (upper) top = j + 1
         do i = 1, top - 3, 4
            s1 = 0.0_dp; s2 = 0.0_dp; s3 = 0.0_dp; s4 = 0.0_dp
            t1 = 0.0_dp; t2 = 0.0_dp; t3 = 0.0_dp; t4 = 0.0_dp
            !$omp simd reduction(+:s1,s2,s3,s4,t1,t2,t3,t4)
            do k = 1, size(a, 1)
               s1 = s1 + a(k, i)*b(k, j)
               s2 = s2 + a(k, i + 1)*b(k, j)
               s3 = s3 + a(k, i + 2)*b(k, j)
               s4 = s4 + a(k, i + 3)*b(k, j)
               t1 = t1 + a(k, i)*b(k, j + 1)
               t2 = t2 + a(k, i + 1)*b(k, j + 1)
               t3 = t3 + a(k, i + 2)*b(k, j + 1)
               t4 = t4 + a(k, i + 3)*b(k, j + 1)
            end do
            p(i, j) = s1; p(i + 1, j) = s2; p(i + 2, j) = s3; p(i + 3, j) = s4
            p(i, j + 1) = t1; p(i + 1, j + 1) = t2; p(i + 2, j + 1) = t3; p(i + 3, j + 1) = t4
         end do
         do i = 4*(top/4) + 1, top
            p(i, j) = dotp(a(:, i), b(:, j))
            p(i, j + 1) = dotp(a(:, i), b(:, j + 1))
         end do
      end do
      if (mod(size(b, 2), 2) == 1) then
         j = size(b, 2)
         do i = 1, n
            p(i, j) = dotp(a(:, i), b(:, j))
         end do
      end if
   end subroutine products

   !> c = w a d, with w a factor for each row
   subroutine combine(a, d, w, c)
      real(dp), intent(in), contiguous :: a(:, :), d(:, :), w(:)
      real(dp), intent(out), contiguous :: c(:, :)
      integer :: i, j, k, n
      real(dp) :: d1, d2, d3, d4

      n = size(a, 2)
      do i = 1, size(d, 2)
         c(:, i) = 0.0_dp
         do j = 1, n - 3, 4
            d1 = d(j, i); d2 = d(j + 1, i); d3 = d(j + 2, i); d4 = d(j + 3, i)
            !$omp simd
            do k = 1, size(a, 1)
               c(k, i) = c(k, i) + d1*a(k, j) + d2*a(k, j + 1) + d3*a(k, j + 2) + d4*a(k, j + 3)
            end do
         end do
         do j = 4*(n/4) + 1, n
            d1 = d(j, i)
            !$omp simd
            do k = 1, size(a, 1)
               c(k, i) = c(k, i) + d1*a(k, j)
            end do
         end do
         c(:, i) = w*c(:, i)
      end do
   end subroutine combine

   !> F_lm(r) of the functions of a family, and its derivatives with respect to
   !> their centre, in the columns from n0 + 1 on
   subroutine family_values(m, c, fam, r, a0, a1, xmax, nd, n0, t, f, df, ddf)
      type(ecp_mol_t), intent(in) :: m
      type(centre_t), intent(in) :: c
      type(family_t), intent(in) :: fam
      real(dp), intent(in) :: r(NP), a0, a1, xmax
      integer, intent(in) :: nd, n0
      real(dp), intent(inout) :: t(:, :, :, 0:) !! workspace
      real(dp), intent(inout) :: f(:, :), df(:, :, :), ddf(:, :, :)

      integer :: norder, lb, ip, k, n, l, i, ii, col, nc, qi, x, y, xy, nlm, pw(3)
      real(dp) :: av(3), d, u(3), dist2, a, ck
      real(dp) :: bes(NP, 0:c%lmax + fam%lmax + nd), g(NP)
      real(dp) :: rad(NP, 0:c%lmax + fam%lmax + nd, 0:nd, fam%nfn)
      real(dp) :: sh((c%lmax + fam%lmax + nd + 1)**2)
      real(dp) :: val(NP, (c%lmax + 1)**2)
      integer, parameter :: XYA(6) = [1, 1, 1, 2, 2, 3], XYB(6) = [1, 2, 3, 2, 3, 3]

      ! What sits on the nucleus itself moves with the potential
      norder = nd
      if (fam%atom == c%atom) norder = 0
      do k = norder + 1, nd
         col = n0 + fam%nao
         if (k == 1) df(:, n0 + 1:col, :) = 0.0_dp
         if (k == 2) ddf(:, n0 + 1:col, :) = 0.0_dp
      end do

      nlm = (c%lmax + 1)**2
      lb = c%lmax + fam%lmax + norder
      av = fam%r - c%r
      d = norm2(av)
      u = [0.0_dp, 0.0_dp, 1.0_dp]
      if (d > 0.0_dp) u = av/d
      call harmonics(m, u, lb, sh)
      dist2 = away(fam%r, c%r, a0, a1)**2

      rad(:, 0:lb, 0:norder, :) = 0.0_dp
      do ip = 1, fam%nprim
         a = fam%ex(ip)
         if (a*dist2 > xmax) cycle
         call bessel(2.0_dp*a*d*r, lb, bes)
         g = 4.0_dp*PI*exp(-a*(r - d)**2)
         do l = 0, lb
            bes(:, l) = bes(:, l)*g
         end do
         do n = 1, fam%nfn
            ck = fam%co(ip, n)
            if (ck == 0.0_dp) cycle
            do k = 0, norder
               do l = 0, lb
                  rad(:, l, k, n) = rad(:, l, k, n) + ck*bes(:, l)
               end do
               ck = ck*2.0_dp*a
            end do
         end do
      end do

      col = n0
      do n = 1, fam%nfn
         l = fam%l(n)
         nc = cint_len_cart(l)
         do k = 0, norder
            call ladder(m, c%lmax, l + k, r, av, sh, rad(:, :, k, n), t(:, :, :, k))
         end do
         ii = nfun(l, m%sph)
         f(:, col + 1:col + ii) = 0.0_dp
         if (norder > 0) df(:, col + 1:col + ii, :) = 0.0_dp
         if (norder > 1) ddf(:, col + 1:col + ii, :) = 0.0_dp
         do i = 1, nc
            qi = l*(l + 1)*(l + 2)/6 + i
            pw = fam%pw(:, fam%at(n) + i)
            call spread(t(:, 1:nlm, qi, 0), f)
            if (norder == 0) cycle
            do x = 1, 3
               val = t(:, 1:nlm, m%hup(x, qi), 1)
               if (pw(x) > 0) val = val - real(pw(x), dp)*t(:, 1:nlm, lowered(pw, x, 0), 0)
               call spread(val, df(:, :, x))
            end do
            if (norder == 1) cycle
            do xy = 1, 6
               x = XYA(xy)
               y = XYB(xy)
               val = t(:, 1:nlm, m%hup(x, m%hup(y, qi)), 2)
               if (x == y) then
                  val = val - real(2*pw(x) + 1, dp)*t(:, 1:nlm, qi, 1)
                  if (pw(x) > 1) val = val + real(pw(x)*(pw(x) - 1), dp)*t(:, 1:nlm, lowered(pw, x, x), 0)
               else
                  if (pw(y) > 0) val = val - real(pw(y), dp)*t(:, 1:nlm, m%hup(x, lowered(pw, y, 0)), 1)
                  if (pw(x) > 0) val = val - real(pw(x), dp)*t(:, 1:nlm, m%hup(y, lowered(pw, x, 0)), 1)
                  if (pw(x) > 0 .and. pw(y) > 0) &
                     val = val + real(pw(x)*pw(y), dp)*t(:, 1:nlm, lowered(pw, x, y), 0)
               end if
               call spread(val, ddf(:, :, xy))
            end do
         end do
         col = col + ii
      end do

   contains

      !> The place of a component with one less in x, and in y unless that is 0
      integer function lowered(p, x1, y1)
         integer, intent(in) :: p(3), x1, y1
         integer :: o(3)
         o = p
         o(x1) = o(x1) - 1
         if (y1 > 0) o(y1) = o(y1) - 1
         lowered = m%hidx(o(1), o(2), o(3))
      end function lowered

      !> Add one Cartesian component to the functions it is part of
      subroutine spread(vals, to)
         real(dp), intent(in) :: vals(:, :)
         real(dp), intent(inout) :: to(:, :)
         integer :: jj, kk, lm, o
         real(dp) :: cc
         do jj = 1, ii
            cc = m%c2s(jj, i, l)
            if (cc == 0.0_dp) cycle
            do lm = 1, nlm
               o = (lm - 1)*NP
               !$omp simd
               do kk = 1, NP
                  to(o + kk, col + jj) = to(o + kk, col + jj) + cc*vals(kk, lm)
               end do
            end do
         end do
      end subroutine spread

   end subroutine family_values

   !> int S_lm(w) x_A^i y_A^j z_A^k R(...) dw for all i + j + k <= deg, in the
   !> order of `hidx`; l up to lm, and higher on the lower steps
   subroutine ladder(m, lm, deg, r, av, sh, rad, t)
      type(ecp_mol_t), intent(in) :: m
      integer, intent(in) :: lm, deg
      real(dp), intent(in) :: r(NP), av(3), sh(:), rad(NP, 0:*)
      real(dp), intent(inout) :: t(:, :, :)
      integer :: l, k, n, q, q0, q1, dg, par, ax, i, j
      real(dp) :: a, cc

      do l = 0, lm + deg
         do k = l*l + 1, (l + 1)**2
            t(:, k, 1) = sh(k)*rad(:, l)
         end do
      end do
      q1 = 1
      do dg = 1, deg
         q0 = q1 + 1
         q1 = (dg + 1)*(dg + 2)*(dg + 3)/6
         do q = q0, q1
            par = m%hp1(q)
            ax = m%hdir(q)
            a = av(ax)
            do k = 1, (lm + deg - dg + 1)**2
               !$omp simd
               do i = 1, NP
                  t(i, k, q) = -a*t(i, k, par)
               end do
               do n = 1, m%nsh(ax, k)
                  j = m%jsh(n, ax, k)
                  cc = m%csh(n, ax, k)
                  !$omp simd
                  do i = 1, NP
                     t(i, k, q) = t(i, k, q) + cc*r(i)*t(i, j, par)
                  end do
               end do
            end do
         end do
      end do
   end subroutine ladder

   !> exp(-x) i_l(x), l = 0..lm, the scaled modified spherical Bessel functions
   !>
   !> Large x: upwards from l = 0 and 1.  Otherwise the ratios i_l/i_(l-1)
   !> downwards from a high order, all positive, and the scale from
   !> sum_l (2l+1) exp(-x) i_l(x) = 1.
   subroutine bessel(x, lm, b)
      real(dp), intent(in) :: x(NP)
      integer, intent(in) :: lm
      real(dp), intent(out) :: b(NP, 0:lm)
      integer, parameter :: LTOP = 200
      real(dp) :: far, y(NP), ratio(NP, LTOP), s(NP), up(NP, 0:max(lm, 1)), e
      integer :: l, n, i

      far = max(4.0_dp, 0.5_dp*real(lm*(lm + 1), dp))
      if (minval(x) < far) then
         y = min(x, far)
         ! exp(-n^2/2x) is what is left out
         e = maxval(y)
         n = min(LTOP, lm + 6 + int(sqrt(90.0_dp*e)))
         do i = 1, NP
            ratio(i, n) = y(i)/real(2*n + 1, dp)
         end do
         do l = n - 1, 1, -1
            !$omp simd
            do i = 1, NP
               ratio(i, l) = y(i)/(real(2*l + 1, dp) + y(i)*ratio(i, l + 1))
            end do
         end do
         ! 1 + rho_1 (3 + rho_2 (5 + ...)) from the inside out
         s = real(2*n + 1, dp)
         do l = n, 1, -1
            !$omp simd
            do i = 1, NP
               s(i) = real(2*l - 1, dp) + ratio(i, l)*s(i)
            end do
         end do
         b(:, 0) = 1.0_dp/s
         do l = 1, lm
            b(:, l) = b(:, l - 1)*ratio(:, l)
         end do
      end if
      if (maxval(x) >= far) then
         y = max(x, far)
         do i = 1, NP
            e = exp(-2.0_dp*y(i))
            up(i, 0) = (1.0_dp - e)/(2.0_dp*y(i))
            up(i, 1) = (1.0_dp + e - 2.0_dp*up(i, 0))/(2.0_dp*y(i))
         end do
         do l = 1, lm - 1
            !$omp simd
            do i = 1, NP
               up(i, l + 1) = up(i, l - 1) - real(2*l + 1, dp)/y(i)*up(i, l)
            end do
         end do
         do l = 0, lm
            where (x >= far) b(:, l) = up(:, l)
         end do
      end if
   end subroutine bessel

end module cint_ecp_mol
