!
! The gradient of a shell quartet contracted with its block of the
! two-particle density, on all four centres in one pass.
!
! int2e_ip1 gives d/dA of every integral of a quartet, so a gradient wants
! three of them, on permuted quartets, and contracts what comes back.  Here
! the density goes in and twelve numbers come out, which is worth more than
! any tuning of the other: the density is carried towards the integrals
! instead of the integrals towards the density, once per pair of shells, and
! what is left to do per primitive quartet is small.  scripts/grad4/emit.py
! has the derivation.  The method is McMurchie and Davidson's, J. Comput.
! Phys. 26, 218 (1978).
!
! s, p, L and d shells, spherical or Cartesian in libcint's order, any
! contraction, and the attenuated operator erf(omega r)/r.  grad4_check holds
! it to int2e_ip1.
!
module cint_grad4_2e
   use cint_const, only: dp
   use cint_bas, only: ANG_OF, BAS_SLOTS, cint_bas_is_sp
   use cint_envs, only: PTR_RANGE_OMEGA
   use cint_rotaxis_lanes, only: VL
   use cint_pair_lanes, only: shell_t, load_shells, prim_pairs, pair_weights, NF_KIND, KIND_D
   use cint_hgp_steps, only: d_from_sph
   use cint_grad4_pairs, only: to_mono, to_hermite, PAIR_L, PAIR_NCOL, PAIR_NMAIN
   use cint_grad4_kernels, only: grad4_kernel
   implicit none
   private

   public :: int2e_grad4_cart, int2e_grad4_sph, grad4_supported

   integer, parameter :: LMAX = 2
   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: TWO_PI_52 = 2.0_dp * PI**2 * sqrt(PI)
   real(dp), parameter :: ONES(VL, 1, 1) = 1.0_dp

contains

   ! Every shell s, p, L or d, and not the short-range operator.
   pure logical function grad4_supported(shls, bas, env) result(yes)
      integer,  intent(in) :: shls(0:), bas(0:)
      real(dp), intent(in) :: env(0:)
      integer :: x
      yes = env(PTR_RANGE_OMEGA) >= 0.0_dp
      do x = 0, 3
         if (cint_bas_is_sp(shls(x), bas)) cycle
         yes = yes .and. bas(BAS_SLOTS*shls(x) + ANG_OF) <= LMAX
      end do
   end function grad4_supported

   ! grad(:,x) = sum over the quartet of gam(i,j,k,l) d(ij|kl)/dR_x, R_x the
   ! centre of shell shls(x).  gam is the size of the quartet's block of
   ! integrals.
   function int2e_grad4_cart(grad, gam, shls, atm, natm, bas, nbas, env) result(has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:)
      integer,  intent(in)  :: shls(0:), natm, nbas
      integer,  intent(in)  :: atm(0:), bas(0:)
      real(dp), intent(in)  :: env(0:)
      logical :: has_value
      has_value = grad4_drv(grad, gam, shls, atm, bas, env, .false.)
   end function int2e_grad4_cart

   function int2e_grad4_sph(grad, gam, shls, atm, natm, bas, nbas, env) result(has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:)
      integer,  intent(in)  :: shls(0:), natm, nbas
      integer,  intent(in)  :: atm(0:), bas(0:)
      real(dp), intent(in)  :: env(0:)
      logical :: has_value
      has_value = grad4_drv(grad, gam, shls, atm, bas, env, .true.)
   end function int2e_grad4_sph

   ! ---------------------------------------------------------------------
   !
   ! Assumed-size from here down, as in cint_hgp_2e.

   function grad4_drv(grad, gam, shls, atm, bas, env, sph) result(has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: shls(0:3)
      integer,  intent(in)  :: atm(0:*), bas(0:*)
      real(dp), intent(in)  :: env(0:*)
      logical,  intent(in)  :: sph
      logical :: has_value

      type(shell_t) :: sh(0:3)
      real(dp) :: cutoff, ow, g(3, 4)
      integer  :: a, b, c, d, t, npb, npk

      call load_shells(shls, atm, bas, env, LMAX, sh, cutoff)
      ow = 0.0_dp
      if (env(PTR_RANGE_OMEGA) < 0.0_dp) error stop "libfint: no gradient of the short-range operator here"
      if (env(PTR_RANGE_OMEGA) > 0.0_dp) ow = 1.0_dp/env(PTR_RANGE_OMEGA)**2

      ! Canonical order: the higher kind first in each pair, and the higher
      ! pair first.
      a = 0; b = 1; c = 2; d = 3
      if (sh(a)%rank < sh(b)%rank) then
         a = 1; b = 0
      end if
      if (sh(c)%rank < sh(d)%rank) then
         c = 3; d = 2
      end if
      if (4*sh(a)%rank + sh(b)%rank < 4*sh(c)%rank + sh(d)%rank) then
         t = a; a = c; c = t
         t = b; b = d; d = t
      end if
      npb = sh(a)%nprim*sh(b)%nprim
      npk = sh(c)%nprim*sh(d)%nprim
      call quartet(g, gam, [a, b, c, d], sh, sh(a), sh(b), sh(c), sh(d), env, cutoff, ow, sph, &
                   sh(a)%ntype*sh(b)%ntype, sh(a)%nctr*sh(b)%nctr, npb, &
                   sh(c)%ntype*sh(d)%ntype, sh(c)%nctr*sh(d)%nctr, npk, has_value)
      grad = 0.0_dp
      if (.not. has_value) return
      grad(:, a) = g(:, 1); grad(:, b) = g(:, 2); grad(:, c) = g(:, 3); grad(:, d) = g(:, 4)
   end function grad4_drv

   ! nt type pairs, nc contraction pairs and np primitive pairs, for the bra
   ! (b) and the ket (k).
   subroutine quartet(g, gam, perm, sh, a, b, c, d, env, cutoff, ow, sph, &
                      ntb, ncb, npb, ntk, nck, npk, has_value)
      real(dp), intent(out) :: g(3, 4)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: perm(0:3)
      type(shell_t), intent(in) :: sh(0:3), a, b, c, d
      real(dp), intent(in)  :: env(0:*)
      real(dp), intent(in)  :: cutoff, ow
      logical,  intent(in)  :: sph
      integer,  intent(in)  :: ntb, ncb, npb, ntk, nck, npk
      logical,  intent(out) :: has_value

      real(dp) :: bp((npb + VL)*8), be(npb + VL), bw((npb + VL)*ntb*ncb)
      real(dp) :: kp((npk + VL)*10), ke(npk + VL), kw((npk + VL)*ntk*nck)
      real(dp) :: bl(VL, 8), wl(VL, ntb*ncb), kl(VL, 10, npk + VL), el(npk + VL), ul(VL, ntk, npk + VL, nck)
      real(dp) :: acc(VL, 17), s(17), ab(3), cd(3), emin
      integer  :: bc, kc, lb, nkc, nm, nab, ncd, n1, n2, nbra, nket, nbb, nkb, ib, ik, i, k, ck, cc
      integer  :: m, kk, nfold
      logical  :: overbra, fold

      has_value = .false.
      ab = a%r - b%r
      cd = c%r - d%r
      call pair_table(a, b, a%r, env, cutoff, npb, .true., bp, be, bw, nbra)
      if (nbra == 0) return
      call pair_table(c, d, a%r, env, cutoff, npk, .false., kp, ke, kw, nket)
      if (nket == 0) return

      bc = 4*a%rank + b%rank
      kc = 4*c%rank + d%rank
      lb = PAIR_L(bc)
      nkc = PAIR_NCOL(kc)
      nm = PAIR_NMAIN(kc)
      nab = NF_KIND(a%rank)*NF_KIND(b%rank)
      ncd = NF_KIND(c%rank)*NF_KIND(d%rank)
      n1 = VL*((nab + VL - 1)/VL)
      n2 = VL*((nkc + VL - 1)/VL)

      ! Lanes hold VL primitives of whichever pair leaves fewer blocks, and
      ! VL copies of one primitive of the other.
      overbra = ((nbra + VL - 1)/VL)*nket <= nbra*((nket + VL - 1)/VL)
      if (overbra) then
         nbb = (nbra + VL - 1)/VL
         nkb = nket
      else
         nbb = nbra
         nkb = (nket + VL - 1)/VL
      end if

      ! A generally contracted ket without L shells is folded: under one block
      ! of primitives the densities of its contractions are added up, and the
      ! kernel runs once and not once for each.
      fold = nck > 1 .and. ntk == 1
      nfold = 1
      if (fold) nfold = nck
      do ck = 1, nck
         do ik = 1, nkb
            call lanes(ik, .not. overbra, nket, 10, ntk, 1, ck - 1, kp, ke, kw, npk + VL, &
                       kl(:, :, ik), ul(:, :, ik, ck), el(ik))
         end do
      end do
      acc = 0.0_dp
      do ck = 0, nck - 1, nfold
         call body
      end do
      if (.not. has_value) return

      do k = 1, 17
         s(k) = 0.0_dp
         do i = 1, VL
            s(k) = s(k) + acc(i, k)
         end do
      end do
      do k = 1, 3
         g(k, 2) = s(k + 3) + ab(k)*s(16) + s(k + 9)
         g(k, 1) = s(k) - g(k, 2)
         g(k, 4) = -s(k + 6) + cd(k)*s(17) + s(k + 12)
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
               call gather(gam, perm, sh, sph, mod(cc, a%nctr), cc/a%nctr, mod(kk, c%nctr), kk/c%nctr, n1, gc)
               call to_mono(kc, n1, cd, gc, gk)
               call turn(gk, n1, nab, nkc, n2, gt)
               call to_mono(bc, n2, ab, gt, ge(:, cc + 1, m))
            end do
         end do
         do ib = 1, nbb
            call lanes(ib, overbra, nbra, 8, ntb, ncb, 0, bp, be, bw, npb + VL, bl, wl, emin)
            if (emin + minval(el(1:nkb)) > cutoff) cycle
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

   end subroutine quartet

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

   ! Block ib of a pair table, in lanes.  wide: VL successive primitive pairs,
   ! those past the last with no weight.  Otherwise VL copies of pair ib, to
   ! go with a wide block of the other table.
   subroutine lanes(ib, wide, n, ncol, nt, nc, c0, p, e, w, ld, pl, wl, emin)
      integer,  intent(in)  :: ib, n, ncol, nt, nc, c0, ld
      logical,  intent(in)  :: wide
      real(dp), intent(in)  :: p(ld, ncol), e(ld), w(ld, nt, 0:*)
      real(dp), intent(out) :: pl(VL, ncol), wl(VL, nt, nc), emin
      integer :: i, k, m, c
      if (wide) then
         m = VL*(ib - 1)
         do k = 1, ncol
            do i = 1, VL
               pl(i, k) = p(m + i, k)
            end do
         end do
         do c = 1, nc
            do k = 1, nt
               do i = 1, VL
                  wl(i, k, c) = w(m + i, k, c0 + c - 1)
               end do
            end do
         end do
         emin = minval(e(m + 1:min(n, m + VL)))
      else
         do k = 1, ncol
            do i = 1, VL
               pl(i, k) = p(ib, k)
            end do
         end do
         do c = 1, nc
            do k = 1, nt
               do i = 1, VL
                  wl(i, k, c) = w(ib, k, c0 + c - 1)
               end do
            end do
         end do
         emin = e(ib)
      end if
   end subroutine lanes

   ! One contraction's block of the density, in canonical order and Cartesian:
   ! g(ab, cd), the ab index padded to n1.
   subroutine gather(gam, perm, sh, sph, ca, cb, cc, cd, n1, g)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: perm(0:3), ca, cb, cc, cd, n1
      type(shell_t), intent(in) :: sh(0:3)
      logical,  intent(in)  :: sph
      real(dp), intent(out) :: g(n1, *)
      integer :: nf(0:3), dims(0:3), ostr(0:3), s(0:3), ia, ib, ic, id, o, ob, m, n, nab, ncd
      real(dp) :: u(36*36)

      nf = NF_KIND(sh%rank)
      if (sph) where (sh%rank == KIND_D) nf = 5
      dims = nf*sh%nctr
      ostr = [1, dims(0), dims(0)*dims(1), dims(0)*dims(1)*dims(2)]
      nf = nf(perm)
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

   ! A pair's table, a column each over the primitive pairs, filled to whole
   ! lanes.  Both: p, 1/(2p), P - A.  A bra goes on with b/p, 2b, 2ab/p; a ket,
   ! whose letters are q, c, d, with Q - o, d/q, 2cd/q.  e is mu R^2, and k the
   ! weights, a ket's with 2 pi^(5/2) in them.
   subroutine pair_table(sa, sb, o, env, cutoff, np, bra, t, e, k, n)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)  :: o(3), env(0:*)
      real(dp), intent(in)  :: cutoff
      integer,  intent(in)  :: np
      logical,  intent(in)  :: bra
      real(dp), intent(out) :: t(np + VL, *), e(np + VL), k(*)
      integer,  intent(out) :: n
      integer  :: i, m, ja(np + VL), jb(np + VL)
      real(dp) :: a(np + VL), b(np + VL), rp(np + VL), w(np + VL), ba(3), ao(3), y

      ba = sb%r - sa%r
      ao = sa%r - o
      call prim_pairs(sa, sb, env, sum(ba*ba), cutoff, n, ja, jb, a, b, rp, e, w)
      if (n == 0) return
      m = VL*((n + VL - 1)/VL)
      do i = n + 1, m
         a(i) = a(n); b(i) = b(n); rp(i) = rp(n); e(i) = e(n)
         ja(i) = ja(n); jb(i) = jb(n); w(i) = 0.0_dp
      end do
      !$omp simd private(y)
      do i = 1, m
         y = b(i)*rp(i)
         t(i, 1) = a(i) + b(i)
         t(i, 2) = 0.5_dp*rp(i)
         t(i, 3) = y*ba(1)
         t(i, 4) = y*ba(2)
         t(i, 5) = y*ba(3)
      end do
      if (bra) then
         !$omp simd
         do i = 1, m
            t(i, 6) = b(i)*rp(i)
            t(i, 7) = 2.0_dp*b(i)
            t(i, 8) = 2.0_dp*a(i)*b(i)*rp(i)
         end do
      else
         !$omp simd
         do i = 1, m
            t(i, 6) = ao(1) + t(i, 3)
            t(i, 7) = ao(2) + t(i, 4)
            t(i, 8) = ao(3) + t(i, 5)
            t(i, 9) = b(i)*rp(i)
            t(i, 10) = 2.0_dp*a(i)*b(i)*rp(i)
            w(i) = TWO_PI_52*w(i)
         end do
      end if
      call pair_weights(sa, sb, env, m, ja, jb, w, np + VL, k)
   end subroutine pair_table

end module cint_grad4_2e
