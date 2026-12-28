!
! One-electron integrals of many point operators at once.
!
! The operator is a sum over g = 1..npt of terms centred at C_g,
!
!    rank >= 0 :  exp(-a_g r^2) sum_c w(c,g) d^c (1/r),      r = |r1 - C_g|
!    rank = -1 :  w(1,g) exp(-a_g r^2)
!
! where c runs over the Cartesian derivatives d/dx, d/dy, d/dz (with respect
! to the electron) of order 0..rank, in the order 1; x y z; xx xy xz yy yz zz;
! xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz.  Each distinct derivative is listed
! once, so a caller folds the 2 of an xy pair into its weight.  a_g = 0 is the
! bare point multipole.  That covers a model core potential's local part
! (Huzinaga and Cantu, J. Chem. Phys. 55, 5543 (1971)) and damped distributed
! multipoles (Freitag, Gordon, Jensen and Stevens, J. Chem. Phys. 112, 7300
! (2000)): (1 - b exp(-a r^2)) V is the term with a_g = 0, and once more with
! a_g = a and the weights times -b.
!
! Method, from McMurchie and Davidson, J. Comput. Phys. 26, 218 (1978).  The
! product of a primitive pair is a polynomial about P times exp(-p (r-P)^2).
! The factor exp(-a r^2) is moved into it, which leaves a Gaussian p' = p + a
! about P' = (p P + a C)/p', and every d^c (1/r) over its Hermite Gaussians is
! a derivative R of the Boys function.  With t, u, v the Hermite orders,
!
!    H(tuv) = sum_c w(c) R(tuv + c)                    one point
!    V(klm) = < (x-P)^k (y-P)^l (z-P)^m ... >          from H, by powers of
!             (x-P) L_t = t L_{t-1} + (P'-P) L_t + L_{t+1}/2p'
!
! V no longer refers to the point, so it is summed over the points before the
! shells' angular momenta appear, and they enter once per primitive pair.
! For a_g = 0 the second step is the same for all points and H is summed.
! The other two entry points run the same steps backwards from a density.
!
! PTR_RANGE_OMEGA is not read.
!
module cint_1e_points
   use cint_const,     only: dp
   use cint_envs
   use cint_workspace, only: cint_ws, ws_ensure, ws_alloc_d, ws_alloc_i
   use cint_bas,       only: NPRIM_OF, PTR_EXP, PTR_COEFF, cint_cart_comp
   use cint_fmt_dp,    only: gamma_inc_like, fmt1_gamma_inc_like
   use cint_g1e,       only: cint_init_int1e_envvars, cint_common_fac_sp
   use cint_1e,        only: apply_c2s_cart_1e, apply_c2s_sph_1e
   use cint_cart2sph,  only: cint_s2c_bra_sph
   implicit none
   private

   public :: int1e_points_cart, int1e_points_sph
   public :: int1e_points_pot_cart, int1e_points_pot_sph
   public :: int1e_points_grad_cart, int1e_points_grad_sph
   public :: points_ncomp
   ! for cint_1e_moments, which takes the same steps with other integrals
   public :: ntri, make_tables, to_moments, shift_polynomials

   real(dp), parameter :: PI = 3.1415926535897932384626433832795029_dp
   integer,  parameter :: NBLK = 32      ! points per block
   integer,  parameter :: NLANE = 4      ! a block is filled up to a multiple of this
   real(dp), parameter :: FAR = 40.0_dp  ! F_m(t) from here on is (2m-1)!!/(2t)^m sqrt(pi/4t)
   integer,  parameter :: NG1E(0:7) = [0, 0, 0, 0, 0, 1, 0, 1]

   integer, parameter :: DO_MATRIX = 1, DO_POT = 2, DO_GRAD = 3

contains

   ! How many weights a rank takes.
   pure integer function points_ncomp(rank) result(n)
      integer, intent(in) :: rank
      n = max(1, ntri(rank))
   end function points_ncomp

   ! Monomials of three variables up to order n.
   pure integer function ntri(n) result(m)
      integer, intent(in) :: n
      m = (n+1)*(n+2)*(n+3)/6
   end function ntri

   ! ---- entry points ---------------------------------------------------

   ! The matrix block <i| operator |j>.
   function int1e_points_cart(out, dims, shls, atm, natm, bas, nbas, env, ws, &
                              npt, xyz, a, rank, w) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas, npt, rank
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: xyz(3, npt), a(npt), w(points_ncomp(rank), npt)
      logical :: has_value
      has_value = matrix_drv(.true., out, dims, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank, w)
   end function int1e_points_cart

   function int1e_points_sph(out, dims, shls, atm, natm, bas, nbas, env, ws, &
                             npt, xyz, a, rank, w) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas, npt, rank
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: xyz(3, npt), a(npt), w(points_ncomp(rank), npt)
      logical :: has_value
      has_value = matrix_drv(.false., out, dims, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank, w)
   end function int1e_points_sph

   ! For a density block dens(i,j), pot(c,g) += sum_ij dens(i,j) <i| O_cg |j>,
   ! with O_cg one component of one point, no weight.  Second derivatives
   ! carry the delta function of 1/r: xx + yy + zz is -4 pi times the density
   ! at the point.
   function int1e_points_pot_cart(pot, dens, shls, atm, natm, bas, nbas, env, ws, &
                                  npt, xyz, a, rank) result(has_value)
      integer,  intent(in)    :: shls(0:), natm, nbas, npt, rank
      real(dp), intent(inout) :: pot(points_ncomp(rank), npt)
      real(dp), intent(in)    :: dens(0:), xyz(3, npt), a(npt)
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      has_value = pot_drv(.true., pot, dens, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank)
   end function int1e_points_pot_cart

   function int1e_points_pot_sph(pot, dens, shls, atm, natm, bas, nbas, env, ws, &
                                 npt, xyz, a, rank) result(has_value)
      integer,  intent(in)    :: shls(0:), natm, nbas, npt, rank
      real(dp), intent(inout) :: pot(points_ncomp(rank), npt)
      real(dp), intent(in)    :: dens(0:), xyz(3, npt), a(npt)
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      has_value = pot_drv(.false., pot, dens, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank)
   end function int1e_points_pot_sph

   ! The derivatives of sum_ij dens(i,j) <i| operator |j> with respect to the
   ! two shells' centres, gi and gj, and to each point, gpt; all are added to.
   function int1e_points_grad_cart(gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, ws, &
                                   npt, xyz, a, rank, w) result(has_value)
      integer,  intent(in)    :: shls(0:), natm, nbas, npt, rank
      real(dp), intent(inout) :: gi(3), gj(3), gpt(3, npt)
      real(dp), intent(in)    :: dens(0:), xyz(3, npt), a(npt), w(points_ncomp(rank), npt)
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      has_value = grad_drv(.true., gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank, w)
   end function int1e_points_grad_cart

   function int1e_points_grad_sph(gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, ws, &
                                  npt, xyz, a, rank, w) result(has_value)
      integer,  intent(in)    :: shls(0:), natm, nbas, npt, rank
      real(dp), intent(inout) :: gi(3), gj(3), gpt(3, npt)
      real(dp), intent(in)    :: dens(0:), xyz(3, npt), a(npt), w(points_ncomp(rank), npt)
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      has_value = grad_drv(.false., gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank, w)
   end function int1e_points_grad_sph

   ! ---- drivers --------------------------------------------------------

   function matrix_drv(cart, out, dims, shls, atm, natm, bas, nbas, env, ws, &
                       npt, xyz, a, rank, w) result(has_value)
      logical,  intent(in)    :: cart
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas, npt, rank
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: xyz(3, npt), a(npt), w(points_ncomp(rank), npt)
      logical  :: has_value
      type(cint_env_vars) :: envs
      integer  :: ogctr, n

      call cint_init_int1e_envvars(envs, NG1E, shls, atm, natm, bas, nbas, env)
      n = envs%nf * envs%x_ctr(0) * envs%x_ctr(1)
      call reserve(envs, ws, DO_MATRIX, npt, rank)
      call ws_alloc_d(ws, n, ogctr)
      ws%d(ogctr:ogctr+n-1) = 0.0_dp
      has_value = pair_loop(DO_MATRIX, envs, ws, ogctr, npt, xyz, a, rank, w=w)
      if (cart) then
         call apply_c2s_cart_1e(out, ws%d(ogctr:), dims, envs)
      else
         call apply_c2s_sph_1e(out, ws%d(ogctr:), dims, envs, ws)
      end if
   end function matrix_drv

   function pot_drv(cart, pot, dens, shls, atm, natm, bas, nbas, env, ws, npt, xyz, a, rank) &
         result(has_value)
      logical,  intent(in)    :: cart
      integer,  intent(in)    :: shls(0:), natm, nbas, npt, rank
      real(dp), intent(inout) :: pot(points_ncomp(rank), npt)
      real(dp), intent(in)    :: dens(0:), xyz(3, npt), a(npt)
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical  :: has_value
      type(cint_env_vars) :: envs
      integer  :: ogctr

      call cint_init_int1e_envvars(envs, NG1E, shls, atm, natm, bas, nbas, env)
      call reserve(envs, ws, DO_POT, npt, rank)
      call cart_density(cart, dens, envs, ws, ogctr)
      has_value = pair_loop(DO_POT, envs, ws, ogctr, npt, xyz, a, rank, pot=pot)
   end function pot_drv

   function grad_drv(cart, gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, ws, &
                     npt, xyz, a, rank, w) result(has_value)
      logical,  intent(in)    :: cart
      integer,  intent(in)    :: shls(0:), natm, nbas, npt, rank
      real(dp), intent(inout) :: gi(3), gj(3), gpt(3, npt)
      real(dp), intent(in)    :: dens(0:), xyz(3, npt), a(npt), w(points_ncomp(rank), npt)
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical  :: has_value
      type(cint_env_vars) :: envs
      integer  :: ogctr

      call cint_init_int1e_envvars(envs, NG1E, shls, atm, natm, bas, nbas, env)
      call reserve(envs, ws, DO_GRAD, npt, rank)
      call cart_density(cart, dens, envs, ws, ogctr)
      has_value = pair_loop(DO_GRAD, envs, ws, ogctr, npt, xyz, a, rank, w=w, gi=gi, gj=gj, gpt=gpt)
   end function grad_drv

   ! Everything the call will take from the workspace, in one go: ws_alloc_*
   ! may not grow it.
   subroutine reserve(envs, ws, what, npt, rank)
      type(cint_env_vars), intent(in) :: envs
      type(cint_ws), intent(inout) :: ws
      integer, intent(in) :: what, npt, rank
      integer :: lo, no, nd
      lo = envs%i_l + envs%j_l + merge(1, 0, what == DO_GRAD)
      no = lo + max(rank, 0)
      nd = envs%nf * (envs%x_ctr(0)*envs%x_ctr(1) + 6) &
         + 9*(envs%i_l+2)*(envs%j_l+2)*(lo+1) + 14*ntri(lo) &
         + NBLK*(ntri(no) + ntri(lo)) + 64
      call ws_ensure(ws, nd, (no+1)**3 + 7*ntri(no) + npt + 64)
   end subroutine reserve

   ! The density on Cartesian components, laid out as the contracted integrals
   ! are: (component i, component j, contraction i, contraction j).
   subroutine cart_density(cart, dens, envs, ws, ogctr)
      logical,  intent(in) :: cart
      real(dp), intent(in) :: dens(0:)
      type(cint_env_vars), intent(in) :: envs
      type(cint_ws), intent(inout) :: ws
      integer,  intent(out) :: ogctr
      integer :: di, dj, ic, jc, i, j, o, o1, o2, nfi, nfj, ni

      nfi = envs%nfi; nfj = envs%nfj
      di = merge(nfi, 2*envs%i_l + 1, cart)
      dj = merge(nfj, 2*envs%j_l + 1, cart)
      ni = di * envs%x_ctr(0)
      call ws_alloc_d(ws, envs%nf * envs%x_ctr(0) * envs%x_ctr(1), ogctr)
      call ws_alloc_d(ws, envs%nf, o1)
      call ws_alloc_d(ws, envs%nf, o2)
      o = ogctr
      do jc = 0, envs%x_ctr(1) - 1
         do ic = 0, envs%x_ctr(0) - 1
            do j = 0, dj - 1
               do i = 0, di - 1
                  ws%d(o1 + j*di + i) = dens((jc*dj + j)*ni + ic*di + i)
               end do
            end do
            ! s and p are the same functions either way
            if (.not. cart .and. envs%i_l > 1) then
               call cint_s2c_bra_sph(ws%d(o1:o1+di*dj-1), dj, ws%d(o2:o2+nfi*dj-1), envs%i_l)
               ws%d(o1:o1+nfi*dj-1) = ws%d(o2:o2+nfi*dj-1)
            end if
            do j = 0, dj - 1
               do i = 0, nfi - 1
                  ws%d(o2 + i*dj + j) = ws%d(o1 + j*nfi + i)
               end do
            end do
            if (.not. cart .and. envs%j_l > 1) then
               call cint_s2c_bra_sph(ws%d(o2:o2+dj*nfi-1), nfi, ws%d(o1:o1+envs%nf-1), envs%j_l)
            else
               ws%d(o1:o1+envs%nf-1) = ws%d(o2:o2+envs%nf-1)
            end if
            do j = 0, nfj - 1
               do i = 0, nfi - 1
                  ws%d(o + j*nfi + i) = ws%d(o1 + i*nfj + j)
               end do
            end do
            o = o + envs%nf
         end do
      end do
   end subroutine cart_density

   ! ---- the primitive pairs --------------------------------------------

   function pair_loop(what, envs, ws, ogctr, npt, xyz, a, rank, w, pot, gi, gj, gpt) result(has_value)
      integer,  intent(in)    :: what, ogctr, npt, rank
      type(cint_env_vars), intent(in) :: envs
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: xyz(3, npt), a(npt)
      real(dp), intent(in),    optional :: w(points_ncomp(rank), npt)
      real(dp), intent(inout), optional :: pot(points_ncomp(rank), npt)
      real(dp), intent(inout), optional :: gi(3), gj(3), gpt(3, npt)
      logical :: has_value

      integer  :: li, lj, lo, no, nc, nt, ntl, nf, nd, i, k, g, n, first, last, full, ip, jp, pass
      integer  :: oidx, opow, orec, olist, obp, obd, odm, odh, ovm, ohs, or, oh, ocb, nbp
      integer  :: i_prim, j_prim, i_ctr, j_ctr, ic, jc, ai_o, aj_o, ci_o, cj_o
      real(dp) :: ai, aj, p, eij, cc, fac, rp(3), rpc2, cut, zero(1, 3), half(1), gs(3), ga(3)
      real(dp) :: xb(3, NBLK), ab(NBLK), wb(NBLK, 20), pb(NBLK, 20), gb(NBLK, 3)

      has_value = .false.
      li = envs%i_l; lj = envs%j_l; nf = envs%nf
      lo = li + lj + merge(1, 0, what == DO_GRAD)
      no = lo + max(rank, 0)
      nc = points_ncomp(rank)
      nt = ntri(no); ntl = ntri(lo)
      nd = merge(6, 1, what == DO_GRAD)
      i_prim = bas_of(envs, NPRIM_OF, envs%shls(0)); j_prim = bas_of(envs, NPRIM_OF, envs%shls(1))
      i_ctr = envs%x_ctr(0); j_ctr = envs%x_ctr(1)
      ai_o = bas_of(envs, PTR_EXP, envs%shls(0));   aj_o = bas_of(envs, PTR_EXP, envs%shls(1))
      ci_o = bas_of(envs, PTR_COEFF, envs%shls(0)); cj_o = bas_of(envs, PTR_COEFF, envs%shls(1))
      cut = envs%expcutoff
      zero = 0.0_dp

      call ws_alloc_i(ws, (no+1)**3, oidx)
      call ws_alloc_i(ws, 3*nt, opow)
      call ws_alloc_i(ws, 4*nt, orec)
      call ws_alloc_i(ws, npt, olist)
      call make_tables(no, nt, ws%i(oidx:), ws%i(opow:), ws%i(orec:))

      nbp = 3*(li+2)*(lj+2)*(lo+1)
      call ws_alloc_d(ws, nbp, obp)
      call ws_alloc_d(ws, 2*nbp, obd)
      call ws_alloc_d(ws, 6*ntl, odm)
      call ws_alloc_d(ws, 6*ntl, odh)
      call ws_alloc_d(ws, ntl, ovm)
      call ws_alloc_d(ws, ntl, ohs)
      call ws_alloc_d(ws, NBLK*nt, or)
      call ws_alloc_d(ws, NBLK*ntl, oh)
      call ws_alloc_d(ws, nf, ocb)

      do jp = 0, j_prim - 1
      do ip = 0, i_prim - 1
         ai = envs%env(ai_o + ip); aj = envs%env(aj_o + jp)
         p = ai + aj
         eij = ai*aj/p * sum((envs%ri - envs%rj)**2)
         if (eij > cut) cycle
         has_value = .true.
         rp = (ai*envs%ri + aj*envs%rj) / p
         half = 0.5_dp / p
         fac = exp(-eij) * cint_common_fac_sp(li) * cint_common_fac_sp(lj)
         call shift_polynomials(li, lj, lo, rp - envs%ri, rp - envs%rj, ws%d(obp:))

         if (what /= DO_MATRIX) then
            ws%d(ocb:ocb+nf-1) = 0.0_dp
            do jc = 0, j_ctr - 1
               do ic = 0, i_ctr - 1
                  cc = fac * envs%env(ci_o + ic*i_prim + ip) * envs%env(cj_o + jc*j_prim + jp)
                  k = ogctr + nf*(jc*i_ctr + ic)
                  ws%d(ocb:ocb+nf-1) = ws%d(ocb:ocb+nf-1) + cc * ws%d(k:k+nf-1)
               end do
            end do
            ws%d(odm:odm+nd*ntl-1) = 0.0_dp
            if (what == DO_POT) then
               call density_moments(li, lj, lo, no, ntl, ws%i(oidx:), ws%d(ocb:), &
                                    ws%d(obp:), ws%d(obp:), 0, ws%d(odm:))
            else
               call shift_derivatives(li, lj, lo, 2.0_dp*ai, 2.0_dp*aj, ws%d(obp:), ws%d(obd:))
               do i = 1, 3
                  ! 1..3 both shells moved, 4..6 the first alone
                  call density_moments(li, lj, lo, no, ntl, ws%i(oidx:), ws%d(ocb:), &
                                       ws%d(obp:), ws%d(obd:), i, ws%d(odm + (i+2)*ntl:))
                  k = odm + (i-1)*ntl
                  call density_moments(li, lj, lo, no, ntl, ws%i(oidx:), ws%d(ocb:), &
                                       ws%d(obp:), ws%d(obd+nbp:), i, ws%d(k:))
                  ws%d(k:k+ntl-1) = ws%d(k:k+ntl-1) + ws%d(k+3*ntl:k+4*ntl-1)
               end do
            end if
            ! about a bare point the steps from here on do not see the point
            ws%d(odh:odh+nd*ntl-1) = ws%d(odm:odm+nd*ntl-1)
            do i = 0, merge(3, 1, what == DO_GRAD) - 1
               call moments_transposed(1, 1, lo, no, ntl, ws%i(oidx:), half, zero, ws%d(odh+i*ntl:))
            end do
         end if

         ws%d(ovm:ovm+ntl-1) = 0.0_dp
         ws%d(ohs:ohs+ntl-1) = 0.0_dp
         do pass = 1, 2           ! bare points, then damped ones
            n = 0
            do g = 1, npt
               if ((a(g) == 0.0_dp) .neqv. (pass == 1)) cycle
               if (pass == 2) then
                  rpc2 = sum((rp - xyz(:, g))**2)
                  if (eij + p*a(g)/(p + a(g))*rpc2 > cut) cycle
               end if
               ws%i(olist + n) = g
               n = n + 1
            end do
            do first = 0, n - 1, NBLK
               last = min(first + NBLK, n) - 1
               k = last - first + 1
               do i = 1, k
                  g = ws%i(olist + first + i - 1)
                  xb(:, i) = xyz(:, g)
                  ab(i) = a(g)
                  if (what /= DO_POT) wb(i, 1:nc) = w(:, g)
               end do
               full = min((k + NLANE - 1)/NLANE*NLANE, NBLK)
               do i = k + 1, full
                  xb(:, i) = xb(:, k)
                  ab(i) = ab(k)
                  wb(i, 1:nc) = 0.0_dp
               end do
               call points_block(what, pass == 1, full, lo, no, nt, ntl, nc, rank, &
                                 ws%i(oidx:), ws%i(opow:), ws%i(orec:), p, rp, xb, ab, wb, pb, gb, &
                                 ws%d(odm:), ws%d(odh:), ws%d(ovm:), ws%d(ohs:), ws%d(or:), ws%d(oh:))
               do i = 1, k
                  g = ws%i(olist + first + i - 1)
                  if (what == DO_POT) then
                     pot(:, g) = pot(:, g) + pb(i, 1:nc)
                  else if (what == DO_GRAD) then
                     gpt(:, g) = gpt(:, g) - gb(i, :)
                  end if
               end do
            end do
         end do
         if (what == DO_POT) cycle

         call to_moments(1, 1, lo, no, ntl, ws%i(oidx:), half, zero, ws%d(ohs:))
         ws%d(ovm:ovm+ntl-1) = ws%d(ovm:ovm+ntl-1) + ws%d(ohs:ohs+ntl-1)

         if (what == DO_GRAD) then
            do i = 1, 3
               k = odm + (i-1)*ntl
               gs(i) = dot_product(ws%d(k:k+ntl-1), ws%d(ovm:ovm+ntl-1))
               ga(i) = dot_product(ws%d(k+3*ntl:k+4*ntl-1), ws%d(ovm:ovm+ntl-1))
            end do
            gi = gi + ga
            gj = gj + (gs - ga)
         else
            call shell_block(li, lj, lo, no, ntl, ws%i(oidx:), ws%d(ovm:), ws%d(obp:), ws%d(ocb:))
            do jc = 0, j_ctr - 1
               do ic = 0, i_ctr - 1
                  cc = fac * envs%env(ci_o + ic*i_prim + ip) * envs%env(cj_o + jc*j_prim + jp)
                  k = ogctr + nf*(jc*i_ctr + ic)
                  ws%d(k:k+nf-1) = ws%d(k:k+nf-1) + cc * ws%d(ocb:ocb+nf-1)
               end do
            end do
         end if
      end do
      end do
   end function pair_loop

   ! One block of n points against one primitive pair.
   subroutine points_block(what, bare, n, lo, no, nt, ntl, nc, rank, idx, pow, rec, &
                           p, rp, xb, ab, wb, pb, gb, dm, dh, vm, hs, r, h)
      integer,  intent(in)    :: what, n, lo, no, nt, ntl, nc, rank
      logical,  intent(in)    :: bare
      integer,  intent(in)    :: idx(0:no, 0:no, 0:no), pow(3, 0:nt-1), rec(4, 0:nt-1)
      real(dp), intent(in)    :: p, rp(3), xb(3, NBLK), ab(NBLK), wb(NBLK, 20)
      real(dp), intent(inout) :: pb(NBLK, 20), gb(NBLK, 3)
      real(dp), intent(in)    :: dm(0:ntl-1, 6), dh(0:ntl-1, 6)
      real(dp), intent(inout) :: vm(0:ntl-1), hs(0:ntl-1)
      real(dp), intent(inout) :: r(NBLK, 0:nt-1), h(NBLK, 0:ntl-1)
      real(dp) :: pq(NBLK), half(NBLK), d(NBLK, 3), x(NBLK, 3), pref(NBLK), s(NBLK, 0:no), f(0:no)
      real(dp) :: pc1, pc2, pc3, q, tt(NBLK)
      integer  :: g, t, c, m, i

      !$omp simd private(q, pc1, pc2, pc3)
      do g = 1, n
         q = p + ab(g)
         pc1 = rp(1) - xb(1, g)
         pc2 = rp(2) - xb(2, g)
         pc3 = rp(3) - xb(3, g)
         pq(g) = q
         half(g) = 0.5_dp / q
         d(g, 1) = -ab(g)/q * pc1         ! P' - P
         d(g, 2) = -ab(g)/q * pc2
         d(g, 3) = -ab(g)/q * pc3
         x(g, 1) = p/q * pc1              ! P' - C
         x(g, 2) = p/q * pc2
         x(g, 3) = p/q * pc3
         tt(g) = pc1**2 + pc2**2 + pc3**2
      end do
      if (bare) then
         pref(1:n) = 1.0_dp
      else
         do g = 1, n
            pref(g) = exp(-p*ab(g)/pq(g) * tt(g))
         end do
      end if

      if (rank < 0) then
         pref(1:n) = pref(1:n) * sqrt(PI/pq(1:n))**3
      else
         !$omp simd
         do g = 1, n
            pref(g) = pref(g) * 2.0_dp*PI/pq(g)
            tt(g) = pq(g) * (x(g, 1)**2 + x(g, 2)**2 + x(g, 3)**2)
            ! from FAR on exp(-t) and erfc(sqrt(t)) are below the rounding
            s(g, 0) = pref(g) * sqrt(0.25_dp*PI/max(tt(g), FAR))
         end do
         do m = 1, no
            !$omp simd
            do g = 1, n
               s(g, m) = s(g, m-1) * (m - 0.5_dp)/max(tt(g), FAR)
            end do
         end do
         do g = 1, n
            if (tt(g) >= FAR) cycle
            ! the upward recursion gamma_inc_like takes for F_1 divides by t
            if (tt(g) < 1.0_dp) then
               call fmt1_gamma_inc_like(f, tt(g), no)
            else
               call gamma_inc_like(f, tt(g), no)
            end if
            s(g, :) = f * pref(g)
         end do
         ! (-2q)^m F_m
         do m = 1, no
            do i = m, no
               s(1:n, i) = -2.0_dp * pq(1:n) * s(1:n, i)
            end do
         end do
         call hermite_potentials(n, no, nt, rec, x, s, r)
      end if

      if (what == DO_POT) then
         if (bare) then
            do t = 0, ntl - 1
               h(1:n, t) = dh(t, 1)
            end do
         else
            do t = 0, ntl - 1
               h(1:n, t) = dm(t, 1)
            end do
            call moments_transposed(NBLK, n, lo, no, ntl, idx, half, d, h)
         end if
         pb(1:n, 1:nc) = 0.0_dp
         if (rank < 0) then
            pb(1:n, 1) = pref(1:n) * h(1:n, 0)
            return
         end if
         do c = 0, nc - 1
            do t = 0, ntl - 1
               i = idx(pow(1,t)+pow(1,c), pow(2,t)+pow(2,c), pow(3,t)+pow(3,c))
               pb(1:n, c+1) = pb(1:n, c+1) + h(1:n, t) * r(1:n, i)
            end do
         end do
         return
      end if

      h(1:n, :) = 0.0_dp
      if (rank < 0) then
         h(1:n, 0) = wb(1:n, 1) * pref(1:n)
      else
         do t = 0, ntl - 1
            do c = 0, nc - 1
               i = idx(pow(1,t)+pow(1,c), pow(2,t)+pow(2,c), pow(3,t)+pow(3,c))
               h(1:n, t) = h(1:n, t) + wb(1:n, c+1) * r(1:n, i)
            end do
         end do
      end if
      if (.not. bare) call to_moments(NBLK, n, lo, no, ntl, idx, half, d, h)
      if (what == DO_GRAD) then
         gb(1:n, :) = 0.0_dp
         do i = 1, 3
            do t = 0, ntl - 1
               if (bare) then
                  gb(1:n, i) = gb(1:n, i) + dh(t, i) * h(1:n, t)
               else
                  gb(1:n, i) = gb(1:n, i) + dm(t, i) * h(1:n, t)
               end if
            end do
         end do
      end if
      do t = 0, ntl - 1
         if (bare) then
            hs(t) = hs(t) + sum(h(1:n, t))
         else
            vm(t) = vm(t) + sum(h(1:n, t))
         end if
      end do
   end subroutine points_block

   ! ---- the steps ------------------------------------------------------

   ! Orders (t,u,v) up to n, by total order and then as Cartesian components
   ! are ordered; and for each the direction it is raised in, the entries one
   ! and two orders below, and the factor of the second.
   pure subroutine make_tables(n, nt, idx, pow, rec)
      integer, intent(in)  :: n, nt
      integer, intent(out) :: idx(0:n, 0:n, 0:n), pow(3, 0:nt-1), rec(4, 0:nt-1)
      integer :: l, i, j, e, d, q(3)
      idx = 0
      e = 0
      do l = 0, n
         do i = l, 0, -1
            do j = l - i, 0, -1
               idx(i, j, l-i-j) = e
               pow(:, e) = [i, j, l-i-j]
               e = e + 1
            end do
         end do
      end do
      rec(:, 0) = 0
      do e = 1, nt - 1
         ! the lowest power, which often has no second term
         d = minloc(pow(:, e), dim=1, mask=pow(:, e) > 0)
         q = pow(:, e)
         q(d) = q(d) - 1
         rec(1, e) = d
         rec(2, e) = idx(q(1), q(2), q(3))
         rec(3, e) = 0
         rec(4, e) = q(d)
         if (q(d) > 0) then
            q(d) = q(d) - 1
            rec(3, e) = idx(q(1), q(2), q(3))
         end if
      end do
   end subroutine make_tables

   ! Not pure: nvfortran takes no directives in pure procedures.
   ! R(tuv), from s(m) = (-2q)^m F_m: R^m(t+1) = x R^{m+1}(t) + t R^{m+1}(t-1).
   subroutine hermite_potentials(n, no, nt, rec, x, s, r)
      integer,  intent(in)    :: n, no, nt, rec(4, 0:nt-1)
      real(dp), intent(in)    :: x(NBLK, 3), s(NBLK, 0:no)
      real(dp), intent(inout) :: r(NBLK, 0:nt-1)
      integer :: m, e, g, d, e1, e2, c
      r(1:n, 0) = s(1:n, no)
      do m = no - 1, 0, -1
         ! downwards, so that what is read is still the level above
         do e = ntri(no - m) - 1, 1, -1
            d = rec(1, e); e1 = rec(2, e); e2 = rec(3, e); c = rec(4, e)
            if (c == 0) then
               !$omp simd
               do g = 1, n
                  r(g, e) = x(g, d) * r(g, e1)
               end do
            else
               !$omp simd
               do g = 1, n
                  r(g, e) = x(g, d) * r(g, e1) + c * r(g, e2)
               end do
            end if
         end do
         r(1:n, 0) = s(1:n, m)
      end do
   end subroutine hermite_potentials

   ! Hermite orders to powers of r-P, in place, one direction at a time.
   ! half is 1/2p' and d is P'-P.
   pure subroutine to_moments(ld, n, lo, no, ntl, idx, half, d, h)
      integer,  intent(in)    :: ld, n, lo, no, ntl, idx(0:no, 0:no, 0:no)
      real(dp), intent(in)    :: half(ld), d(ld, 3)
      real(dp), intent(inout) :: h(ld, 0:ntl-1)
      integer :: dir, u, v, k, q, line(0:lo), len, a, b, c
      do dir = 1, 3
         do v = 0, lo
            do u = 0, lo - v
               len = lo - u - v
               call line_of(dir, u, v, len, no, idx, line)
               do k = 0, len - 1
                  ! entry q holds order q-k of the Hermite expansion of (x-P)^k
                  do q = len, k + 1, -1
                     a = line(q); b = line(q-1)
                     if (q > k + 1) then
                        c = line(q-2)
                        h(1:n, a) = half(1:n)*h(1:n, a) + d(1:n, dir)*h(1:n, b) + (q-k-1)*h(1:n, c)
                     else
                        h(1:n, a) = half(1:n)*h(1:n, a) + d(1:n, dir)*h(1:n, b)
                     end if
                  end do
               end do
            end do
         end do
      end do
   end subroutine to_moments

   ! The transpose of to_moments: coefficients of powers to those of Hermites.
   pure subroutine moments_transposed(ld, n, lo, no, ntl, idx, half, d, h)
      integer,  intent(in)    :: ld, n, lo, no, ntl, idx(0:no, 0:no, 0:no)
      real(dp), intent(in)    :: half(ld), d(ld, 3)
      real(dp), intent(inout) :: h(ld, 0:ntl-1)
      integer :: dir, u, v, k, q, line(0:lo), len, a, b, c
      do dir = 1, 3
         do v = 0, lo
            do u = 0, lo - v
               len = lo - u - v
               call line_of(dir, u, v, len, no, idx, line)
               do k = len - 1, 0, -1
                  do q = k + 1, len
                     a = line(q); b = line(q-1)
                     h(1:n, b) = h(1:n, b) + d(1:n, dir)*h(1:n, a)
                     if (q > k + 1) then
                        c = line(q-2)
                        h(1:n, c) = h(1:n, c) + (q-k-1)*h(1:n, a)
                     end if
                     h(1:n, a) = half(1:n)*h(1:n, a)
                  end do
               end do
            end do
         end do
      end do
   end subroutine moments_transposed

   pure subroutine line_of(dir, u, v, len, no, idx, line)
      integer, intent(in)  :: dir, u, v, len, no, idx(0:no, 0:no, 0:no)
      integer, intent(out) :: line(0:len)
      select case (dir)
      case (1);     line = idx(0:len, u, v)
      case (2);     line = idx(u, 0:len, v)
      case default; line = idx(u, v, 0:len)
      end select
   end subroutine line_of

   ! b(k,i,j,x): the coefficient of (x-P)^k in (x-A)^i (x-B)^j.
   pure subroutine shift_polynomials(li, lj, lo, pa, pb, b)
      integer,  intent(in)  :: li, lj, lo
      real(dp), intent(in)  :: pa(3), pb(3)
      real(dp), intent(out) :: b(0:lo, 0:li+1, 0:lj+1, 3)
      integer :: i, j, x
      b = 0.0_dp
      do x = 1, 3
         b(0, 0, 0, x) = 1.0_dp
         do j = 0, lj + 1
            if (j > 0) then
               b(:, 0, j, x) = pb(x) * b(:, 0, j-1, x)
               b(1:, 0, j, x) = b(1:, 0, j, x) + b(:lo-1, 0, j-1, x)
            end if
            do i = 1, li + 1
               b(:, i, j, x) = pa(x) * b(:, i-1, j, x)
               b(1:, i, j, x) = b(1:, i, j, x) + b(:lo-1, i-1, j, x)
            end do
         end do
      end do
   end subroutine shift_polynomials

   ! The same for the derivative on A (last index 1) and on B (2).
   pure subroutine shift_derivatives(li, lj, lo, ai2, aj2, b, db)
      integer,  intent(in)  :: li, lj, lo
      real(dp), intent(in)  :: ai2, aj2, b(0:lo, 0:li+1, 0:lj+1, 3)
      real(dp), intent(out) :: db(0:lo, 0:li+1, 0:lj+1, 3, 2)
      integer :: i, j
      db = 0.0_dp
      do j = 0, lj
         do i = 0, li
            db(:, i, j, :, 1) = ai2 * b(:, i+1, j, :)
            db(:, i, j, :, 2) = aj2 * b(:, i, j+1, :)
            if (i > 0) db(:, i, j, :, 1) = db(:, i, j, :, 1) - i * b(:, i-1, j, :)
            if (j > 0) db(:, i, j, :, 2) = db(:, i, j, :, 2) - j * b(:, i, j-1, :)
         end do
      end do
   end subroutine shift_derivatives

   ! The shell block from the moments about P.
   pure subroutine shell_block(li, lj, lo, no, ntl, idx, vm, b, out)
      integer,  intent(in)  :: li, lj, lo, no, ntl, idx(0:no, 0:no, 0:no)
      real(dp), intent(in)  :: vm(0:ntl-1), b(0:lo, 0:li+1, 0:lj+1, 3)
      real(dp), intent(out) :: out(0:*)
      integer  :: nx(0:CART_MAX-1, 2), ny(0:CART_MAX-1, 2), nz(0:CART_MAX-1, 2)
      integer  :: i, j, n, kx, ky, kz, ix, iy, iz, jx, jy, jz
      real(dp) :: sx, sy, sz
      call cint_cart_comp(nx(:,1), ny(:,1), nz(:,1), li)
      call cint_cart_comp(nx(:,2), ny(:,2), nz(:,2), lj)
      n = 0
      do j = 0, (lj+1)*(lj+2)/2 - 1
         jx = nx(j,2); jy = ny(j,2); jz = nz(j,2)
         do i = 0, (li+1)*(li+2)/2 - 1
            ix = nx(i,1); iy = ny(i,1); iz = nz(i,1)
            sz = 0.0_dp
            do kz = 0, iz + jz
               sy = 0.0_dp
               do ky = 0, iy + jy
                  sx = 0.0_dp
                  do kx = 0, ix + jx
                     sx = sx + b(kx, ix, jx, 1) * vm(idx(kx, ky, kz))
                  end do
                  sy = sy + b(ky, iy, jy, 2) * sx
               end do
               sz = sz + b(kz, iz, jz, 3) * sy
            end do
            out(n) = sz
            n = n + 1
         end do
      end do
   end subroutine shell_block

   ! Its transpose: a density block to coefficients of the powers.  dir names
   ! the direction that takes its polynomials from db, 0 for none.
   pure subroutine density_moments(li, lj, lo, no, ntl, idx, dens, b, db, dir, dm)
      integer,  intent(in)    :: li, lj, lo, no, ntl, idx(0:no, 0:no, 0:no), dir
      real(dp), intent(in)    :: dens(0:*), b(0:lo, 0:li+1, 0:lj+1, 3), db(0:lo, 0:li+1, 0:lj+1, 3)
      real(dp), intent(inout) :: dm(0:ntl-1)
      integer  :: nx(0:CART_MAX-1, 2), ny(0:CART_MAX-1, 2), nz(0:CART_MAX-1, 2)
      integer  :: i, j, n, kx, ky, kz, ix(3), jx(3), top(3), x
      real(dp) :: px(0:lo, 3), sy, sz
      call cint_cart_comp(nx(:,1), ny(:,1), nz(:,1), li)
      call cint_cart_comp(nx(:,2), ny(:,2), nz(:,2), lj)
      n = 0
      do j = 0, (lj+1)*(lj+2)/2 - 1
         jx = [nx(j,2), ny(j,2), nz(j,2)]
         do i = 0, (li+1)*(li+2)/2 - 1
            ix = [nx(i,1), ny(i,1), nz(i,1)]
            top = ix + jx
            do x = 1, 3
               if (x == dir) then
                  px(:, x) = db(:, ix(x), jx(x), x)
                  top(x) = top(x) + 1
               else
                  px(:, x) = b(:, ix(x), jx(x), x)
               end if
            end do
            do kz = 0, top(3)
               sz = dens(n) * px(kz, 3)
               do ky = 0, top(2)
                  sy = sz * px(ky, 2)
                  do kx = 0, top(1)
                     dm(idx(kx, ky, kz)) = dm(idx(kx, ky, kz)) + sy * px(kx, 1)
                  end do
               end do
            end do
            n = n + 1
         end do
      end do
   end subroutine density_moments

end module cint_1e_points
