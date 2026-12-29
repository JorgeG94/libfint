!
! The gradient of a shell quartet contracted with its block of the
! two-particle density, on all four centres in one pass, for spherical or
! Cartesian shells and erf(omega r)/r.  The kernels are for s, p, L and d;
! a quartet with a higher shell goes to cint_grad4_rys.  See doc/GRAD4.md.
!
module cint_grad4_2e
   use, intrinsic :: iso_fortran_env, only: int64
   use cint_const, only: dp
   use cint_bas, only: ANG_OF, BAS_SLOTS, cint_bas_is_sp
   use cint_envs, only: PTR_RANGE_OMEGA, PTR_EXPCUTOFF, EXPCUTOFF, MIN_EXPCUTOFF
   use cint_rotaxis_lanes, only: VL
   use cint_pair_lanes, only: shell_t, load_shells, prim_pairs, sort_pairs, pair_weights, &
                              NF_KIND, KIND_L, KIND_D
   use cint_hgp_steps, only: d_from_sph
   use cint_grad4_pairs, only: to_mono, to_hermite, PAIR_L, PAIR_NCOL, PAIR_NMAIN
   use cint_grad4_kernels, only: grad4_kernel
   use cint_grad4_rys, only: grad4_rys
   implicit none
   private

   public :: int2e_grad4_cart, int2e_grad4_sph, grad4_supported
   public :: grad4_pairs_t, grad4_pairs_init, grad4_pairs_free, int2e_grad4_pairs

   ! One shell pair, the higher kind first.  `n` is the number of primitive
   ! pairs that survive the cutoff, or -1 for a pair that is not in the table.
   type :: pair_t
      integer  :: n = -1
      integer  :: first = 0
      integer  :: rank(2) = 0, nctr(2) = 0
      real(dp) :: r(3) = 0.0_dp, ab(3) = 0.0_dp
      integer(int64) :: at = 0
   end type pair_t

   ! What the gradient needs of every shell pair, computed once.  Read-only
   ! after grad4_pairs_init, so one table serves all threads.  It holds for the
   ! atm, bas and env it was made from; only omega may change after.
   type :: grad4_pairs_t
      private
      real(dp) :: cutoff = 0.0_dp
      type(pair_t), allocatable :: pair(:)
      real(dp),     allocatable :: data(:)
   end type grad4_pairs_t

   ! Numbers per primitive pair, see pair_lanes
   integer, parameter :: NCOL = 8

   integer, parameter :: LMAX = 2
   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: TWO_PI_52 = 2.0_dp * PI**2 * sqrt(PI)
   real(dp), parameter :: ONES(VL, 1, 1) = 1.0_dp

contains

   ! Not the short-range operator.
   pure logical function grad4_supported(env) result(yes)
      real(dp), intent(in) :: env(0:)
      yes = env(PTR_RANGE_OMEGA) >= 0.0_dp
   end function grad4_supported

   ! Whether the kernels reach these shells
   pure logical function shells_supported(shls, bas) result(yes)
      integer, intent(in) :: shls(:), bas(0:)
      integer :: x
      yes = .true.
      do x = 1, size(shls)
         if (cint_bas_is_sp(shls(x), bas)) cycle
         yes = yes .and. bas(BAS_SLOTS*shls(x) + ANG_OF) <= LMAX
      end do
   end function shells_supported

   ! grad(:,x) = sum over the quartet of gam(i,j,k,l) d(ij|kl)/dR_x, R_x the
   ! centre of shell shls(x).  gam is the size of the quartet's block of
   ! integrals.  `cutoff` as in int2e_grad4_pairs, for a quartet of higher shells.
   function int2e_grad4_cart(grad, gam, shls, atm, natm, bas, nbas, env, cutoff) result(has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:)
      integer,  intent(in)  :: shls(0:), natm, nbas
      integer,  intent(in)  :: atm(0:), bas(0:)
      real(dp), intent(in)  :: env(0:)
      real(dp), intent(in), optional :: cutoff
      logical :: has_value
      if (shells_supported(shls, bas)) then
         has_value = grad4_drv(grad, gam, shls, atm, bas, env, .false.)
      else
         call beyond_kernels(grad, gam, shls, atm, natm, bas, nbas, env, .false., cutoff, has_value)
      end if
   end function int2e_grad4_cart

   function int2e_grad4_sph(grad, gam, shls, atm, natm, bas, nbas, env, cutoff) result(has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:)
      integer,  intent(in)  :: shls(0:), natm, nbas
      integer,  intent(in)  :: atm(0:), bas(0:)
      real(dp), intent(in)  :: env(0:)
      real(dp), intent(in), optional :: cutoff
      logical :: has_value
      if (shells_supported(shls, bas)) then
         has_value = grad4_drv(grad, gam, shls, atm, bas, env, .true.)
      else
         call beyond_kernels(grad, gam, shls, atm, natm, bas, nbas, env, .true., cutoff, has_value)
      end if
   end function int2e_grad4_sph

   subroutine beyond_kernels(grad, gam, shls, atm, natm, bas, nbas, env, sph, cutoff, has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:)
      integer,  intent(in)  :: shls(0:), natm, nbas
      integer,  intent(in)  :: atm(0:), bas(0:)
      real(dp), intent(in)  :: env(0:)
      logical,  intent(in)  :: sph
      real(dp), intent(in), optional :: cutoff
      logical,  intent(out) :: has_value
      real(dp) :: cut
      if (env(PTR_RANGE_OMEGA) < 0.0_dp) error stop "libfint: no gradient of the short-range operator here"
      cut = EXPCUTOFF
      if (env(PTR_EXPCUTOFF) /= 0.0_dp) cut = max(MIN_EXPCUTOFF, env(PTR_EXPCUTOFF)) + 1.0_dp
      if (present(cutoff)) cut = min(cut, cutoff)
      call grad4_rys(grad, gam, shls, atm, natm, bas, nbas, env, sph, cut, has_value)
   end subroutine beyond_kernels

   function grad4_drv(grad, gam, shls, atm, bas, env, sph) result(has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: shls(0:3)
      integer,  intent(in)  :: atm(0:*), bas(0:*)
      real(dp), intent(in)  :: env(0:*)
      logical,  intent(in)  :: sph
      logical :: has_value

      type(shell_t) :: sh(0:3)
      real(dp) :: cutoff
      integer  :: perm(0:3)

      if (env(PTR_RANGE_OMEGA) < 0.0_dp) error stop "libfint: no gradient of the short-range operator here"
      call load_shells(shls, atm, bas, env, LMAX, sh, cutoff)

      ! Canonical order: the higher kind first in each pair, the higher pair first.
      perm = [0, 1, 2, 3]
      if (sh(0)%rank < sh(1)%rank) perm(0:1) = [1, 0]
      if (sh(2)%rank < sh(3)%rank) perm(2:3) = [3, 2]
      if (4*sh(perm(0))%rank + sh(perm(1))%rank < 4*sh(perm(2))%rank + sh(perm(3))%rank) perm = perm([2, 3, 0, 1])
      call direct(sh(perm(0)), sh(perm(1)), sh(perm(2)), sh(perm(3)), &
                  pair_words(sh(perm(0)), sh(perm(1))), pair_words(sh(perm(2)), sh(perm(3))))

   contains

      subroutine direct(a, b, c, d, nwb, nwk)
         type(shell_t), intent(in) :: a, b, c, d
         integer, intent(in) :: nwb, nwk
         type(pair_t) :: p, q
         real(dp) :: bra(nwb), ket(nwk)
         has_value = .false.
         grad = 0.0_dp
         call make_pair(a, b, env, cutoff, .false., p, bra)
         if (p%n == 0) return
         call make_pair(c, d, env, cutoff, .false., q, ket)
         if (q%n == 0) return
         call quartet(grad, gam, perm, p, q, bra, ket, cutoff, inv_omega2(env(PTR_RANGE_OMEGA)), sph, has_value)
      end subroutine direct

   end function grad4_drv

   ! The table of all shell pairs i >= j.  A pair beyond d is left out, and so
   ! is every pair past `max_words` numbers of data; int2e_grad4_pairs says so
   ! for a quartet that needs one.
   subroutine grad4_pairs_init(pairs, atm, bas, nbas, env, max_words)
      type(grad4_pairs_t), intent(out) :: pairs
      integer,  intent(in) :: nbas
      integer,  intent(in) :: atm(0:), bas(0:)
      real(dp), intent(in) :: env(0:)
      integer(int64), intent(in) :: max_words
      real(dp), allocatable :: grown(:)
      type(shell_t) :: sh(0:3)
      integer  :: i, j, ij, a, b, need
      integer(int64) :: used

      allocate (pairs%pair(nbas*(nbas + 1)/2))
      allocate (pairs%data(min(max_words, 4096_int64)))
      used = 0
      do i = 0, nbas - 1
         do j = 0, i
            ij = pair_index(i, j)
            if (.not. shells_supported([i, j], bas)) cycle
            call load_shells([i, j, i, j], atm, bas, env, LMAX, sh, pairs%cutoff)
            a = 0; b = 1
            if (sh(0)%rank < sh(1)%rank) then
               a = 1; b = 0
            end if
            need = pair_words(sh(a), sh(b))
            if (used + need > max_words) return
            if (used + need > size(pairs%data, kind=int64)) then
               allocate (grown(min(max_words, 2*(used + need))))
               grown(:used) = pairs%data(:used)
               call move_alloc(grown, pairs%data)
            end if
            call make_pair(sh(a), sh(b), env, pairs%cutoff, .true., pairs%pair(ij), pairs%data(used + 1:used + need))
            pairs%pair(ij)%first = merge(i, j, a == 0)
            pairs%pair(ij)%at = used
            used = used + words(pairs%pair(ij))
         end do
      end do
   end subroutine grad4_pairs_init

   subroutine grad4_pairs_free(pairs)
      type(grad4_pairs_t), intent(inout) :: pairs
      if (allocated(pairs%pair)) deallocate (pairs%pair)
      if (allocated(pairs%data)) deallocate (pairs%data)
   end subroutine grad4_pairs_free

   ! The quartet from the table.  False for a quartet the table cannot serve,
   ! which is then left to int2e_grad4_cart/sph.  Primitive quartets whose estimated size
   ! is below exp(-cutoff) are left out, if it is given and below the table's
   ! own; see sort_pairs.
   function int2e_grad4_pairs(grad, gam, shls, pairs, omega, sph, has_value, cutoff) result(done)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: shls(0:3)
      type(grad4_pairs_t), intent(in) :: pairs
      real(dp), intent(in)  :: omega
      logical,  intent(in)  :: sph
      logical,  intent(out) :: has_value
      real(dp), intent(in), optional :: cutoff
      logical  :: done
      real(dp) :: cut
      integer  :: bra, ket, perm(0:3)

      has_value = .false.
      done = .false.
      grad = 0.0_dp
      if (.not. allocated(pairs%pair) .or. omega < 0.0_dp) return
      bra = pair_index(shls(0), shls(1))
      ket = pair_index(shls(2), shls(3))
      if (pairs%pair(bra)%n < 0 .or. pairs%pair(ket)%n < 0) return
      done = .true.
      cut = pairs%cutoff
      if (present(cutoff)) cut = min(cut, cutoff)
      if (pairs%pair(bra)%n == 0 .or. pairs%pair(ket)%n == 0) return

      perm = [0, 1, 2, 3]
      if (pairs%pair(bra)%first /= shls(0)) perm(0:1) = [1, 0]
      if (pairs%pair(ket)%first /= shls(2)) perm(2:3) = [3, 2]
      if (pair_code(pairs%pair(bra)%rank) < pair_code(pairs%pair(ket)%rank)) then
         perm = perm([2, 3, 0, 1])
         call swap(bra, ket)
      end if
      associate (p => pairs%pair(bra), q => pairs%pair(ket))
         call quartet(grad, gam, perm, p, q, pairs%data(p%at + 1:p%at + words(p)), &
                      pairs%data(q%at + 1:q%at + words(q)), cut, inv_omega2(omega), sph, has_value)
      end associate
   end function int2e_grad4_pairs

   pure subroutine swap(i, j)
      integer, intent(inout) :: i, j
      integer :: t
      t = i; i = j; j = t
   end subroutine swap

   pure integer function pair_index(i, j) result(ij)
      integer, intent(in) :: i, j
      ij = max(i, j)*(max(i, j) + 1)/2 + min(i, j) + 1
   end function pair_index

   pure integer function pair_code(rank)
      integer, intent(in) :: rank(2)
      pair_code = 4*rank(1) + rank(2)
   end function pair_code

   ! 1/omega**2 for erf(omega r)/r, 0 for the full Coulomb operator
   pure real(dp) function inv_omega2(omega) result(ow)
      real(dp), intent(in) :: omega
      ow = 0.0_dp
      if (omega > 0.0_dp) ow = 1.0_dp/omega**2
   end function inv_omega2

   ! Coefficient columns of a pair, an L shell having two
   pure integer function type_pairs(rank) result(nt)
      integer, intent(in) :: rank(2)
      nt = merge(2, 1, rank(1) == KIND_L)*merge(2, 1, rank(2) == KIND_L)
   end function type_pairs

   ! Size of a pair's data, as made and at most
   pure integer function words(p)
      type(pair_t), intent(in) :: p
      words = VL*((p%n + VL - 1)/VL)*(NCOL + 1 + type_pairs(p%rank)*product(p%nctr))
   end function words

   pure integer function pair_words(a, b)
      type(shell_t), intent(in) :: a, b
      pair_words = VL*((a%nprim*b%nprim + VL - 1)/VL)*(NCOL + 1 + a%ntype*b%ntype*a%nctr*b%nctr)
   end function pair_words

   ! The canonical quartet of bra pair p and ket pair q.
   subroutine quartet(grad, gam, perm, p, q, bra, ket, cutoff, ow, sph, has_value)
      real(dp), intent(inout) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: perm(0:3)
      type(pair_t), intent(in) :: p, q
      real(dp), intent(in), contiguous :: bra(:), ket(:)
      real(dp), intent(in)  :: cutoff, ow
      logical,  intent(in)  :: sph
      logical,  intent(out) :: has_value
      real(dp) :: g(3, 4)
      integer  :: nb, nk, eb, ek

      nb = (p%n + VL - 1)/VL
      nk = (q%n + VL - 1)/VL
      eb = VL*NCOL*nb
      ek = VL*NCOL*nk
      call contract(g, gam, perm, p, q, type_pairs(p%rank), product(p%nctr), nb, &
                    bra(:eb), bra(eb + 1:eb + VL*nb), bra(eb + VL*nb + 1:), &
                    type_pairs(q%rank), product(q%nctr), nk, &
                    ket(:ek), ket(ek + 1:ek + VL*nk), ket(ek + VL*nk + 1:), cutoff, ow, sph, has_value)
      if (has_value) grad(:, perm) = g
   end subroutine quartet

   ! nt type pairs, nc contraction pairs and nl lane blocks, for the bra (b)
   ! and the ket (k), and their data as pair_lanes has it.
   subroutine contract(g, gam, perm, p, q, ntb, ncb, nlb, bp, be, bw, &
                       ntk, nck, nlk, kp, ke, kw, cutoff, ow, sph, has_value)
      real(dp), intent(out) :: g(3, 4)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: perm(0:3)
      type(pair_t), intent(in) :: p, q
      integer,  intent(in)  :: ntb, ncb, nlb, ntk, nck, nlk
      real(dp), intent(in)  :: bp(VL, NCOL, nlb), be(VL, nlb), bw(VL, ntb, nlb, ncb)
      real(dp), intent(in)  :: kp(VL, NCOL, nlk), ke(VL, nlk), kw(VL, ntk, nlk, nck)
      real(dp), intent(in)  :: cutoff, ow
      logical,  intent(in)  :: sph
      logical,  intent(out) :: has_value

      real(dp) :: bl(VL, NCOL), wl(VL, ntb, ncb)
      real(dp) :: pl(VL, NCOL), kl(VL, 10, q%n), el(q%n), ul(VL, ntk, q%n, nck)
      real(dp) :: acc(VL, 17), s(17), ca(3), emin, x
      integer  :: rk(0:3), nc(0:3)
      integer  :: bc, kc, lb, nkc, nm, nab, ncd, n1, n2, nbb, nkb, ib, ik, i, k, ck, cc
      integer  :: m, kk, nfold, np, nq
      logical  :: overbra, fold

      has_value = .false.
      np = last_within(p%n, be, cutoff - minval(ke))
      if (np == 0) return
      nq = last_within(q%n, ke, cutoff - minval(be))
      ca = q%r - p%r
      rk = [p%rank, q%rank]
      nc = [p%nctr, q%nctr]
      bc = pair_code(p%rank)
      kc = pair_code(q%rank)
      lb = PAIR_L(bc)
      nkc = PAIR_NCOL(kc)
      nm = PAIR_NMAIN(kc)
      nab = NF_KIND(rk(0))*NF_KIND(rk(1))
      ncd = NF_KIND(rk(2))*NF_KIND(rk(3))
      n1 = VL*((nab + VL - 1)/VL)
      n2 = VL*((nkc + VL - 1)/VL)

      ! Lanes hold VL primitives of whichever pair leaves fewer blocks, and
      ! VL copies of one primitive of the other.
      overbra = ((np + VL - 1)/VL)*nq <= np*((nq + VL - 1)/VL)
      if (overbra) then
         nbb = (np + VL - 1)/VL
         nkb = nq
      else
         nbb = np
         nkb = (nq + VL - 1)/VL
      end if

      ! Without L shells the ket's contractions share one kernel call.
      fold = nck > 1 .and. ntk == 1
      nfold = 1
      if (fold) nfold = nck
      do ik = 1, nkb
         call lanes(ik, .not. overbra, nlk, kp, ke, pl, el(ik))
         do ck = 1, nck
            call lane_weights(ik, .not. overbra, ntk, nlk, kw(:, :, :, ck), ul(:, :, ik, ck))
         end do
         !$omp simd
         do i = 1, VL
            kl(i, 1, ik) = pl(i, 1)
            kl(i, 2, ik) = pl(i, 2)
            kl(i, 3, ik) = pl(i, 3)
            kl(i, 4, ik) = pl(i, 4)
            kl(i, 5, ik) = pl(i, 5)
            kl(i, 6, ik) = ca(1) + pl(i, 3)
            kl(i, 7, ik) = ca(2) + pl(i, 4)
            kl(i, 8, ik) = ca(3) + pl(i, 5)
            kl(i, 9, ik) = pl(i, 6)
            kl(i, 10, ik) = pl(i, 8)
         end do
      end do
      acc = 0.0_dp
      do ck = 0, nck - 1, nfold
         call body
      end do
      if (.not. has_value) return

      do k = 1, 17
         x = 0.0_dp
         do i = 1, VL
            x = x + acc(i, k)
         end do
         s(k) = TWO_PI_52*x
      end do
      do k = 1, 3
         g(k, 2) = s(k + 3) + p%ab(k)*s(16) + s(k + 9)
         g(k, 1) = s(k) - g(k, 2)
         g(k, 4) = -s(k + 6) + q%ab(k)*s(17) + s(k + 12)
         g(k, 3) = -s(k) - g(k, 4)
      end do

   contains

      subroutine body
         integer, parameter :: NH(0:4) = [1, 4, 10, 20, 35]
         real(dp) :: gc(n1*ncd), gk(n1*nkc), gt(n2*nab), ge(n2*PAIR_NCOL(bc), ncb, nfold)
         real(dp) :: h(VL, NH(lb)*nkc, nfold), y(VL, NH(max(lb-1, 0))*3*nm, nfold)
         real(dp) :: hs(VL, NH(lb)*nkc), ys(VL, NH(max(lb-1, 0))*3*nm)

         do m = 1, nfold
            kk = ck + m - 1
            do cc = 0, ncb - 1
               call gather(gam, perm, rk, nc, sph, mod(cc, nc(0)), cc/nc(0), mod(kk, nc(2)), kk/nc(2), n1, gc)
               call to_mono(kc, n1, q%ab, gc, gk)
               call turn(gk, n1, nab, nkc, n2, gt)
               call to_mono(bc, n2, p%ab, gt, ge(:, cc + 1, m))
            end do
         end do
         do ib = 1, nbb
            call lanes(ib, overbra, nlb, bp, be, bl, emin)
            if (emin + minval(el(1:nkb)) > cutoff) cycle
            do cc = 1, ncb
               call lane_weights(ib, overbra, ntb, nlb, bw(:, :, :, cc), wl(:, :, cc))
            end do
            has_value = .true.
            do m = 1, nfold
               call to_hermite(bc, n2, nkc, nm, ncb, ge(:, :, m), wl, bl, h(:, :, m), y(:, :, m))
            end do
            if (.not. fold) then
               call grad4_kernel(lb, kc, nkb, bl, emin, h, y, kl, el, ul(:, :, :, ck + 1), ow, cutoff, acc)
               cycle
            end if
            do ik = 1, nkb
               if (emin + el(ik) > cutoff) cycle
               call add_up(size(hs, 2), nfold, h, ul(:, :, ik, :), hs)
               if (lb > 0) call add_up(size(ys, 2), nfold, y, ul(:, :, ik, :), ys)
               call grad4_kernel(lb, kc, 1, bl, emin, hs, ys, kl(:, :, ik:ik), el(ik:ik), ONES, ow, cutoff, acc)
            end do
         end do
      end subroutine body

   end subroutine contract

   ! s = sum_m w(:,m) a(:,:,m)
   subroutine add_up(n, nm, a, w, s)
      integer,  intent(in)  :: n, nm
      real(dp), intent(in)  :: a(VL, n, nm), w(VL, nm)
      real(dp), intent(out) :: s(VL, n)
      integer :: i, j, m
      do j = 1, n
         !$omp simd
         do i = 1, VL
            s(i, j) = w(i, 1)*a(i, j, 1)
         end do
      end do
      do m = 2, nm
         do j = 1, n
            !$omp simd
            do i = 1, VL
               s(i, j) = s(i, j) + w(i, m)*a(i, j, m)
            end do
         end do
      end do
   end subroutine add_up

   ! The last of n primitive pairs with e no more than emax
   pure integer function last_within(n, e, emax) result(m)
      integer,  intent(in) :: n
      real(dp), intent(in) :: e(*), emax
      do m = n, 1, -1
         if (e(m) <= emax) return
      end do
      m = 0
   end function last_within

   ! Pair block ib in lanes.  wide: VL successive primitive pairs.  Otherwise
   ! VL copies of primitive pair ib, to go with a wide block of the other pair.
   subroutine lanes(ib, wide, nl, p, e, pl, emin)
      integer,  intent(in)  :: ib, nl
      logical,  intent(in)  :: wide
      real(dp), intent(in)  :: p(VL, NCOL, nl), e(VL, nl)
      real(dp), intent(out) :: pl(VL, NCOL), emin
      integer :: k, m, i
      if (wide) then
         do k = 1, NCOL
            !$omp simd
            do i = 1, VL
               pl(i, k) = p(i, k, ib)
            end do
         end do
         emin = minval(e(:, ib))
      else
         m = (ib - 1)/VL + 1
         i = ib - VL*(m - 1)
         do k = 1, NCOL
            pl(:, k) = p(i, k, m)
         end do
         emin = e(i, m)
      end if
   end subroutine lanes

   subroutine lane_weights(ib, wide, nt, nl, w, wl)
      integer,  intent(in)  :: ib, nt, nl
      logical,  intent(in)  :: wide
      real(dp), intent(in)  :: w(VL, nt, nl)
      real(dp), intent(out) :: wl(VL, nt)
      integer :: k, m, i
      if (wide) then
         do k = 1, nt
            !$omp simd
            do i = 1, VL
               wl(i, k) = w(i, k, ib)
            end do
         end do
      else
         m = (ib - 1)/VL + 1
         i = ib - VL*(m - 1)
         do k = 1, nt
            wl(:, k) = w(i, k, m)
         end do
      end if
   end subroutine lane_weights

   ! One contraction's block of the density, in canonical order and Cartesian:
   ! g(ab, cd), the ab index padded to n1.
   subroutine gather(gam, perm, rk, nctr, sph, ca, cb, cc, cd, n1, g)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: perm(0:3), rk(0:3), nctr(0:3), ca, cb, cc, cd, n1
      logical,  intent(in)  :: sph
      real(dp), intent(out) :: g(n1, *)
      integer :: nf(0:3), dims(0:3), ostr(0:3), s(0:3), ia, ib, ic, id, o, ob, m, n, nab, ncd
      real(dp) :: u(36*36)

      nf = NF_KIND(rk)
      if (sph) where (rk == KIND_D) nf = 5
      dims(perm) = nf*nctr
      ostr = [1, dims(0), dims(0)*dims(1), dims(0)*dims(1)*dims(2)]
      s = ostr(perm)
      nab = nf(0)*nf(1)
      ncd = nf(2)*nf(3)
      o = ca*nf(0)*s(0) + cb*nf(1)*s(1) + cc*nf(2)*s(2) + cd*nf(3)*s(3)
      if (.not. any(nf == 5)) then
         n = 0
         do id = 0, nf(3) - 1
            do ic = 0, nf(2) - 1
               n = n + 1
               m = 0
               do ib = 0, nf(1) - 1
                  ob = o + ib*s(1) + ic*s(2) + id*s(3)
                  do ia = 0, nf(0) - 1
                     m = m + 1
                     g(m, n) = gam(ob + ia*s(0))
                  end do
               end do
               do m = nab + 1, n1
                  g(m, n) = 0.0_dp
               end do
            end do
         end do
         return
      end if
      n = 0
      do id = 0, nf(3) - 1
         do ic = 0, nf(2) - 1
            do ib = 0, nf(1) - 1
               ob = o + ib*s(1) + ic*s(2) + id*s(3)
               do ia = 0, nf(0) - 1
                  n = n + 1
                  u(n) = gam(ob + ia*s(0))
               end do
            end do
         end do
      end do
      if (nf(0) == 5) call d_from_sph(u, 1, nf(1)*ncd)
      if (nf(0) == 5) nf(0) = 6
      if (nf(1) == 5) call d_from_sph(u, nf(0), ncd)
      if (nf(1) == 5) nf(1) = 6
      nab = nf(0)*nf(1)
      n = 0
      do ic = 1, ncd
         do m = 1, nab
            n = n + 1
            g(m, ic) = u(n)
         end do
         do m = nab + 1, n1
            g(m, ic) = 0.0_dp
         end do
      end do
      if (nf(2) == 5) call d_from_sph(g, n1, nf(3))
      if (nf(2) == 5) nf(2) = 6
      if (nf(3) == 5) call d_from_sph(g, n1*nf(2), 1)
   end subroutine gather

   ! The transpose of a(n1, nc), nr rows of it, to b(n2, nr), padded.
   subroutine turn(a, n1, nr, nc, n2, b)
      integer,  intent(in)  :: n1, nr, nc, n2
      real(dp), intent(in)  :: a(n1, nc)
      real(dp), intent(out) :: b(n2, nr)
      integer :: i, j
      do j = 1, nr
         do i = 1, nc
            b(i, j) = a(j, i)
         end do
         do i = nc + 1, n2
            b(i, j) = 0.0_dp
         end do
      end do
   end subroutine turn

   ! Pair p of shells a and b, and its data.
   subroutine make_pair(a, b, env, cutoff, sorted, p, data)
      type(shell_t), intent(in) :: a, b
      real(dp), intent(in)  :: env(0:*)
      real(dp), intent(in)  :: cutoff
      logical,  intent(in)  :: sorted
      type(pair_t), intent(inout) :: p
      real(dp), intent(out), contiguous :: data(:)
      p%rank = [a%rank, b%rank]
      p%nctr = [a%nctr, b%nctr]
      p%r = a%r
      p%ab = a%r - b%r
      call pair_lanes(a, b, env, cutoff, sorted, a%nprim*b%nprim, a%ntype*b%ntype*a%nctr*b%nctr, data, p%n)
   end subroutine make_pair

   ! A pair's data over the primitive pairs, filled to whole lanes, those past
   ! the last with no weight:
   !   t(VL, NCOL, blocks)  p, 1/(2p), P - A, b/p, 2b, 2ab/p
   !   e(VL, blocks)        mu R^2, in a table -ln(size) of sort_pairs
   !   w(VL, types, blocks, contractions)
   subroutine pair_lanes(sa, sb, env, cutoff, sorted, np, nw, data, n)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)  :: env(0:*)
      real(dp), intent(in)  :: cutoff
      logical,  intent(in)  :: sorted
      integer,  intent(in)  :: np, nw
      real(dp), intent(out) :: data(*)
      integer,  intent(out) :: n
      integer  :: i, j, k, l, m, nt, at, ja(np + VL), jb(np + VL)
      real(dp) :: a(np + VL), b(np + VL), rp(np + VL), e(np + VL), w(np + VL), kw(np + VL, nw), ba(3), y

      ba = sb%r - sa%r
      call prim_pairs(sa, sb, env, sum(ba*ba), cutoff, n, ja, jb, a, b, rp, e, w)
      if (n == 0) return
      if (sorted) call sort_pairs(sa, sb, env, sum(ba*ba), .true., n, ja, jb, a, b, rp, e, w)
      m = VL*((n + VL - 1)/VL)
      do i = n + 1, m
         a(i) = a(n); b(i) = b(n); rp(i) = rp(n); e(i) = e(n)
         ja(i) = ja(n); jb(i) = jb(n); w(i) = 0.0_dp
      end do
      do j = 0, m - 1, VL
         at = NCOL*j
         !$omp simd private(y)
         do i = 1, VL
            y = b(j + i)*rp(j + i)
            data(at + i) = a(j + i) + b(j + i)
            data(at + VL + i) = 0.5_dp*rp(j + i)
            data(at + 2*VL + i) = y*ba(1)
            data(at + 3*VL + i) = y*ba(2)
            data(at + 4*VL + i) = y*ba(3)
            data(at + 5*VL + i) = y
            data(at + 6*VL + i) = 2.0_dp*b(j + i)
            data(at + 7*VL + i) = 2.0_dp*a(j + i)*y
         end do
      end do
      at = NCOL*m
      data(at + 1:at + m) = e(:m)
      at = at + m
      call pair_weights(sa, sb, env, m, ja, jb, w, np + VL, kw)
      nt = sa%ntype*sb%ntype
      do l = 0, nw/nt - 1
         do j = 0, m - 1, VL
            do k = 1, nt
               do i = 1, VL
                  data(at + i) = kw(j + i, k + nt*l)
               end do
               at = at + VL
            end do
         end do
      end do
   end subroutine pair_lanes

end module cint_grad4_2e
