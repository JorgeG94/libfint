!
! Two-electron Coulomb integrals by rotated-axis McMurchie-Davidson.
!
! A second way to the same numbers int2e_cart/int2e_sph produce by Rys
! quadrature, for the low angular momenta where the rotated frame pays:
! with z along A->B and CD in the xz plane, every bra pair's product centre
! is a scalar on the z axis and every ket pair's is a point in a plane, so
! the Hermite expansions in x and y collapse to their ladder terms and the
! primitive loop of an (sp|sp) class is a handful of multiply-adds on top
! of the Boys function.  doc/ROT_AXIS_MMD.md has the derivation; the
! kernels themselves are generated from it by scripts/rotaxis_mmd.
!
! This driver takes exactly the shell-quartet interface of int2e_cart: the
! same shls/atm/bas/env, the same dims-strided output block, the same
! contraction-major component layout, L shells included.  What it does is
!
!   1. permute the quartet into the canonical class order the generated
!      kernels are written for -- shell KINDS s < p < L < d ascending within
!      each pair and between the pairs, where an L shell is one four-
!      component slot whose s and p share the primitive loops;
!   2. build the local frame and the two primitive-pair tables;
!      ket pairs come in lanes, blocks of VL primitives side by side, which
!      is what the kernels run SIMD over;
!   3. run the kernel, which returns the local-frame Cartesian block;
!   4. rotate each index back to the lab frame -- composed with the
!      Cartesian-to-spherical transform when a spherical block was asked
!      for -- and scatter into the caller's layout.
!
! On an (ss|LL) of a few primitives the kernel is a few hundred
! nanoseconds, so everything here is written to cost less than that: no
! allocation, no libm call per primitive pair, no division per element.
!
! It is NOT bit-identical to the Rys path and cannot be: it is a different
! algorithm.  rotaxis_check holds it to the Rys path at a tolerance that is
! documented there.
!
! The attenuated operator erf(omega r)/r goes through the same kernels; the
! short-range one, omega < 0, is handed to Rys.
!
module cint_rotaxis_2e
   use cint_const, only: dp
   use cint_bas, only: ANG_OF, BAS_SLOTS, cint_bas_is_sp
   use cint_tab_cart2sph, only: g_trans_cart2sph
   use cint_envs, only: PTR_RANGE_OMEGA
   use cint_2e, only: int2e_cart, int2e_sph
   use cint_workspace, only: cint_ws
   use cint_rotaxis_lanes, only: VL
   use cint_pair_lanes, only: shell_t, load_shells, zero_block, prim_pairs, pair_weights, NF_KIND
   use cint_rotaxis_kernels, only: rotaxis_kernel, rotaxis_has_class, ROTAXIS_LMAX, &
                                   ROTAXIS_KIND_D
   implicit none
   private

   public :: int2e_rotaxis_cart, int2e_rotaxis_sph, rotaxis_supported

   ! Where the d block starts in g_trans_cart2sph, (m, f) at offset + 6 m + f.
   integer, parameter :: C2S_D = 10

   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: TWO_PI_52 = 2.0_dp * PI**2 * sqrt(PI)

contains

   ! Can this quartet go through the rotated-axis path at all?  An L shell
   ! counts as p for the purpose.
   pure logical function rotaxis_supported(shls, bas) result(yes)
      integer, intent(in) :: shls(0:), bas(0:)
      integer :: x, l(0:3)
      do x = 0, 3
         l(x) = bas(BAS_SLOTS*shls(x) + ANG_OF)
         if (cint_bas_is_sp(shls(x), bas)) l(x) = 1
      end do
      yes = all(l <= ROTAXIS_LMAX)
   end function rotaxis_supported

   function int2e_rotaxis_cart(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas
      integer,  intent(in)    :: atm(0:), bas(0:)
      real(dp), intent(in)    :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      if (env(PTR_RANGE_OMEGA) < 0.0_dp) then
         has_value = int2e_cart(out, dims, shls, atm, natm, bas, nbas, env, ws)
         return
      end if
      has_value = rotaxis_drv(out, dims, shls, atm, bas, env, .false.)
   end function int2e_rotaxis_cart

   function int2e_rotaxis_sph(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas
      integer,  intent(in)    :: atm(0:), bas(0:)
      real(dp), intent(in)    :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      if (env(PTR_RANGE_OMEGA) < 0.0_dp) then
         has_value = int2e_sph(out, dims, shls, atm, natm, bas, nbas, env, ws)
         return
      end if
      has_value = rotaxis_drv(out, dims, shls, atm, bas, env, .true.)
   end function int2e_rotaxis_sph

   ! ---------------------------------------------------------------------
   !
   ! From here down the caller's arrays are assumed-size, so that no index is
   ! multiplied by a stride.  An actual argument that is contiguous, as every
   ! one is in practice, is passed on as it is.

   function rotaxis_drv(out, dims, shls, atm, bas, env, sph) result(has_value)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in)    :: dims(0:3), shls(0:3)
      integer,  intent(in)    :: atm(0:*), bas(0:*)
      real(dp), intent(in)    :: env(0:*)
      logical,  intent(in)    :: sph
      logical :: has_value

      type(shell_t) :: sh(0:3)
      real(dp) :: cutoff, ow

      call load_shells(shls, atm, bas, env, ROTAXIS_LMAX, sh, cutoff)
      ! 1/omega**2 for erf(omega r)/r, which is all the kernels need to know:
      ! 1/(p+q) becomes 1/(p + q + pq/omega**2) wherever it stands
      ow = 0.0_dp
      if (env(PTR_RANGE_OMEGA) > 0.0_dp) ow = 1.0_dp/env(PTR_RANGE_OMEGA)**2
      call one_block(out, dims, sh, env, cutoff, ow, sph, has_value)
      ! the scatter writes every element of the block; only a screened-out
      ! quartet needs zeroing
      if (.not. has_value) call zero_block(out, dims, sh, sph)
   end function rotaxis_drv

   ! The quartet, computed in canonical order and scattered into `out`.
   subroutine one_block(out, dims, sh, env, cutoff, ow, sph, has_value)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in)    :: dims(0:3)
      type(shell_t), intent(in) :: sh(0:3)
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)    :: cutoff, ow
      logical,  intent(in)    :: sph
      logical,  intent(out)   :: has_value
      integer :: a, b, c, d, t, npb, npk

      ! canonical order: ranks ascend within each pair, then the pairs.
      a = 0; b = 1; c = 2; d = 3
      if (sh(a)%rank > sh(b)%rank) then
         a = 1; b = 0
      end if
      if (sh(c)%rank > sh(d)%rank) then
         c = 3; d = 2
      end if
      npb = sh(a)%nprim*sh(b)%nprim
      npk = sh(c)%nprim*sh(d)%nprim
      t = (4*sh(a)%rank + sh(b)%rank) - (4*sh(c)%rank + sh(d)%rank)
      ! A class of two equal pairs may be run either way round.  A block of
      ! VL ket primitives costs about as much as 1.5 bra primitives under it.
      if (t == 0) t = pair_cost(npb, npk) - pair_cost(npk, npb)
      if (t > 0) then
         t = a; a = c; c = t
         t = b; b = d; d = t
         t = npb; npb = npk; npk = t
      end if
      call quartet(out, dims, [a, b, c, d], sh(a), sh(b), sh(c), sh(d), env, cutoff, ow, sph, &
                   sh(a)%ntype*sh(b)%ntype, sh(a)%nctr*sh(b)%nctr, npb, &
                   sh(c)%ntype*sh(d)%ntype, sh(c)%nctr*sh(d)%nctr, npk, has_value)
   end subroutine one_block

   ! Split off so that the automatic arrays take their sizes from the
   ! canonical quartet (ab|cd): nt type pairs, nc contraction pairs and np
   ! primitive pairs, for the bra (b) and the ket (k).
   subroutine quartet(out, dims, perm, a, b, c, d, env, cutoff, ow, sph, &
                      ntb, ncb, npb, ntk, nck, npk, has_value)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in)    :: dims(0:3), perm(0:3)
      type(shell_t), intent(in) :: a, b, c, d
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)    :: cutoff, ow
      logical,  intent(in)    :: sph
      integer,  intent(in)    :: ntb, ncb, npb, ntk, nck, npk
      logical,  intent(out)   :: has_value

      real(dp) :: bp(5*npb), kab(npb*ntb*ncb)
      real(dp) :: kp(6*(npk + VL - 1)), emin((npk + VL - 1)/VL), kcd((npk + VL - 1)*ntk*nck)
      ! three elements of slack: rotate_first stores four at a time
      real(dp) :: blk(NF_KIND(a%rank)*NF_KIND(b%rank)*NF_KIND(c%rank)*NF_KIND(d%rank)*ncb*nck + 3)
      real(dp) :: work(size(blk)), dmat(6, 6), rot(3, 3), gc(3), cl(3), rab2, rcd2
      integer  :: rk(0:3), nf(0:3), nctr(0:3), nbra, nket, nkb, nb, na, m, code, nfd
      logical  :: in_work

      has_value = .false.
      rk = [a%rank, b%rank, c%rank, d%rank]
      code = 1000*rk(0) + 100*rk(1) + 10*rk(2) + rk(3)
      if (.not. rotaxis_has_class(code)) then
         error stop "cint_rotaxis_2e: quartet beyond the generated classes"
      end if

      call local_frame(a%r, b%r, c%r, d%r, rot, rab2, rcd2, gc, cl)
      call bra_pairs(a, b, env, rab2, cutoff, npb, bp, kab, nbra)
      if (nbra == 0) return
      call ket_pairs(c, d, env, rcd2, gc, cl, cutoff, npk, kp, emin, kcd, nket)
      if (nket == 0) return
      nkb = (nket + VL - 1)/VL

      ! the local-frame block, (a,b,c,d) with a fastest, then the
      ! contraction columns (cA, cB, cC, cD) with cA fastest
      call rotaxis_kernel(code, nbra, ncb, bp, kab, nkb, nck, nket, kp, emin, kcd, &
                          gc, cutoff, ow, blk, has_value)
      if (.not. has_value) return

      ! Each index back to the lab frame, composed with the spherical
      ! transform where asked for.  An s index is the identity.
      nfd = 6
      if (rk(1) == ROTAXIS_KIND_D .or. rk(3) == ROTAXIS_KIND_D) call d_matrix(rot, sph, dmat, nfd)
      in_work = .false.
      nf = NF_KIND(rk)
      nb = 1
      na = nf(1)*nf(2)*nf(3)*ncb*nck
      do m = 0, 3
         if (rk(m) == ROTAXIS_KIND_D) then
            if (in_work) then
               call transform_d(work, blk, nb, nfd, na, dmat)
            else
               call transform_d(blk, work, nb, nfd, na, dmat)
            end if
            in_work = .not. in_work
            nf(m) = nfd
         else if (nf(m) > 1) then
            if (nb > 1) then
               if (in_work) then
                  call rotate_p(work, nb, nf(m), na, rot)
               else
                  call rotate_p(blk, nb, nf(m), na, rot)
               end if
            else
               ! the first index that is not s, so nothing has moved yet
               call rotate_first(blk, work, nf(m), na, rot)
               in_work = .true.
            end if
         end if
         nb = nb*nf(m)
         if (m < 3) na = na/nf(m+1)
      end do

      nctr = [a%nctr, b%nctr, c%nctr, d%nctr]
      if (in_work) then
         call scatter(work, out, dims, perm, nf, nctr)
      else
         call scatter(blk, out, dims, perm, nf, nctr)
      end if
   end subroutine quartet

   pure integer function pair_cost(nb, nk) result(c)
      integer, intent(in) :: nb, nk
      c = ((nk + VL - 1)/VL)*(2*nb + 3)
   end function pair_cost

   ! Canonical position m holds original slot perm(m).  Walked component
   ! then contraction, with the strides carried down the nest.
   subroutine scatter(blk, out, dims, perm, nf, nctr)
      real(dp), intent(in)  :: blk(0:*)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in)  :: dims(0:3), perm(0:3), nf(0:3), nctr(0:3)
      integer :: ostr(0:3), sa, sb, sc, sd, oa, ob, oc, od, n
      integer :: ia, ib, ic, id, ca, cb, cc, cd

      ostr(0) = 1
      ostr(1) = dims(0)
      ostr(2) = dims(0)*dims(1)
      ostr(3) = dims(0)*dims(1)*dims(2)
      sa = ostr(perm(0)); sb = ostr(perm(1))
      sc = ostr(perm(2)); sd = ostr(perm(3))
      n = 0
      do cd = 0, nctr(3) - 1
         do cc = 0, nctr(2) - 1
            do cb = 0, nctr(1) - 1
               do ca = 0, nctr(0) - 1
                  do id = 0, nf(3) - 1
                     od = ca*nf(0)*sa + cb*nf(1)*sb + cc*nf(2)*sc + (id + nf(3)*cd)*sd
                     do ic = 0, nf(2) - 1
                        oc = od + ic*sc
                        do ib = 0, nf(1) - 1
                           ob = oc + ib*sb
                           select case (nf(0))
                           case (1)
                              out(ob) = blk(n)
                           case (3)
                              out(ob) = blk(n); out(ob + sa) = blk(n+1); out(ob + 2*sa) = blk(n+2)
                           case (4)
                              out(ob) = blk(n); out(ob + sa) = blk(n+1)
                              out(ob + 2*sa) = blk(n+2); out(ob + 3*sa) = blk(n+3)
                           case default
                              oa = ob
                              do ia = 0, nf(0) - 1
                                 out(oa) = blk(n + ia)
                                 oa = oa + sa
                              end do
                           end select
                           n = n + nf(0)
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine scatter

   ! The local frame: columns of `rot` are the local x, y, z axes in lab
   ! coordinates, so x_lab = rot * x_loc.  z is along A->B; x is the part
   ! of C->D perpendicular to z, so CD lies in the xz plane; y = z cross x.
   ! gc holds (Rs, Rc, cy); cl is C in local coordinates.
   pure subroutine local_frame(ra, rb, rc, rd, rot, rab2, rcd2, gc, cl)
      real(dp), intent(in)  :: ra(3), rb(3), rc(3), rd(3)
      real(dp), intent(out) :: rot(3, 3), rab2, rcd2, gc(3), cl(3)
      real(dp) :: zh(3), xh(3), yh(3), ab(3), cd(3), w(3), wn, dl(3)
      integer  :: kmin

      ab = rb - ra
      rab2 = sum(ab*ab)
      if (rab2 > 0.0_dp) then
         zh = ab*(1.0_dp/sqrt(rab2))
      else
         zh = [0.0_dp, 0.0_dp, 1.0_dp]
      end if
      cd = rd - rc
      rcd2 = sum(cd*cd)
      w = cd - sum(cd*zh)*zh
      wn = sum(w*w)
      if (wn > 1.0e-24_dp * max(rcd2, 1.0_dp)) then
         xh = w*(1.0_dp/sqrt(wn))
         ! Once more: with CD almost along AB, w is what cancellation left and
         ! is not perpendicular to z to rounding.
         xh = xh - sum(xh*zh)*zh
         xh = xh*(1.0_dp/sqrt(sum(xh*xh)))
      else
         ! CD parallel to AB (or a point): any x perpendicular to z will
         ! do.  Take the lab axis least aligned with z and project.
         kmin = minloc(abs(zh), 1)
         w = 0.0_dp; w(kmin) = 1.0_dp
         w = w - sum(w*zh)*zh
         xh = w / sqrt(sum(w*w))
      end if
      yh = [zh(2)*xh(3) - zh(3)*xh(2), zh(3)*xh(1) - zh(1)*xh(3), zh(1)*xh(2) - zh(2)*xh(1)]
      rot(:, 1) = xh; rot(:, 2) = yh; rot(:, 3) = zh

      cl = [sum(xh*(rc - ra)), sum(yh*(rc - ra)), sum(zh*(rc - ra))]
      dl = [sum(xh*(rd - ra)), sum(yh*(rd - ra)), sum(zh*(rd - ra))]
      gc(1) = dl(1) - cl(1)        ! Rs = R_CD sin(gamma)
      gc(2) = dl(3) - cl(3)        ! Rc = R_CD cos(gamma)
      gc(3) = cl(2)                ! cy
   end subroutine local_frame

   ! The bra pair table: p, 1/(2p), P-A and P-B along z, mu R^2, each a
   ! column over the pairs, and the weights.
   subroutine bra_pairs(sa, sb, env, rab2, cutoff, np, bp, kab, nbra)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)  :: rab2, cutoff
      integer,  intent(in)  :: np
      real(dp), intent(out) :: bp(*), kab(*)
      integer,  intent(out) :: nbra
      integer  :: i, n, ja(np+VL), jb(np+VL)
      real(dp) :: a(np+VL), b(np+VL), rp(np+VL), eab(np+VL), w(np+VL), rab

      call prim_pairs(sa, sb, env, rab2, cutoff, n, ja, jb, a, b, rp, eab, w)
      nbra = n
      if (n == 0) return
      rab = sqrt(rab2)
      !$omp simd
      do i = 1, n
         bp(i)       = a(i) + b(i)
         bp(i + n)   = 0.5_dp*rp(i)
         bp(i + 2*n) = b(i)*rab*rp(i)
         bp(i + 3*n) = -a(i)*rab*rp(i)
         bp(i + 4*n) = eab(i)
      end do
      call pair_weights(sa, sb, env, n, ja, jb, w, n, kab)
   end subroutine bra_pairs

   ! The ket pair table, in columns whose length m is a whole number of
   ! lane blocks: q, 1/(2q), c/q, d/q, and Q along x and z.  The lanes past
   ! nket repeat the last primitive with no weight.  emin is the smallest
   ! nu R^2 in a block, which is what a bra primitive is screened against.
   subroutine ket_pairs(sc, sd, env, rcd2, gc, cl, cutoff, np, kp, emin, kcd, nket)
      type(shell_t), intent(in) :: sc, sd
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)  :: rcd2, gc(3), cl(3), cutoff
      integer,  intent(in)  :: np
      real(dp), intent(out) :: kp(*), emin(*), kcd(*)
      integer,  intent(out) :: nket
      integer  :: i, n, m, jc(np + VL), jd(np + VL)
      real(dp) :: c(np + VL), d(np + VL), rq(np + VL), ecd(np + VL), w(np + VL), yd

      call prim_pairs(sc, sd, env, rcd2, cutoff, n, jc, jd, c, d, rq, ecd, w)
      nket = n
      if (n == 0) return
      m = VL*((n + VL - 1)/VL)
      do i = n + 1, m
         c(i) = c(n); d(i) = d(n); rq(i) = rq(n); ecd(i) = ecd(n)
         jc(i) = jc(n); jd(i) = jd(n); w(i) = 0.0_dp
      end do
      !$omp simd private(yd)
      do i = 1, m
         yd = d(i)*rq(i)
         kp(i)       = c(i) + d(i)
         kp(i + m)   = 0.5_dp*rq(i)
         kp(i + 2*m) = c(i)*rq(i)
         kp(i + 3*m) = yd
         kp(i + 4*m) = cl(1) + yd*gc(1)
         kp(i + 5*m) = cl(3) + yd*gc(2)
         w(i) = TWO_PI_52*w(i)
      end do
      do i = 1, m/VL
         emin(i) = minval(ecd(VL*(i-1)+1:VL*i))
      end do
      call pair_weights(sc, sd, env, m, jc, jd, w, m, kcd)
   end subroutine ket_pairs

   ! The matrix that takes the six local-frame d components to the lab ones
   ! -- or on to the five spherical ones -- as out(i) = sum_j t(i, j) loc(j).
   ! A lab x^i y^j z^k is the product of two rows of rot, expanded as a
   ! polynomial in the local components.
   subroutine d_matrix(rot, sph, t, nout)
      real(dp), intent(in)  :: rot(3, 3)
      logical,  intent(in)  :: sph
      real(dp), intent(out) :: t(6, 6)
      integer,  intent(out) :: nout
      ! xx, xy, xz, yy, yz, zz: libcint's order
      integer, parameter :: D1(6) = [1, 1, 1, 2, 2, 3], D2(6) = [1, 2, 3, 2, 3, 3]
      real(dp) :: c(6, 6)
      integer  :: i, j, m

      do j = 1, 6
         do i = 1, 6
            c(i, j) = rot(D1(i), D1(j))*rot(D2(i), D2(j))
            if (D1(j) /= D2(j)) c(i, j) = c(i, j) + rot(D1(i), D2(j))*rot(D2(i), D1(j))
         end do
      end do
      if (.not. sph) then
         nout = 6
         t = c
         return
      end if
      nout = 5
      t = 0.0_dp
      do j = 1, 6
         do i = 1, 6
            do m = 1, 5
               t(m, j) = t(m, j) + g_trans_cart2sph(C2S_D + 6*(m - 1) + i - 1)*c(i, j)
            end do
         end do
      end do
   end subroutine d_matrix

   ! a(nb, 6, na) to b(nb, nout, na) through t.
   subroutine transform_d(a, b, nb, nout, na, t)
      integer,  intent(in)  :: nb, nout, na
      real(dp), intent(in)  :: a(nb, 6, na), t(6, 6)
      real(dp), intent(out) :: b(nb, nout, na)
      integer :: i, j, k
      if (nb == 1) then
         do k = 1, na
            !$omp simd
            do j = 1, nout
               b(1, j, k) = t(j, 1)*a(1, 1, k) + t(j, 2)*a(1, 2, k) + t(j, 3)*a(1, 3, k) &
                          + t(j, 4)*a(1, 4, k) + t(j, 5)*a(1, 5, k) + t(j, 6)*a(1, 6, k)
            end do
         end do
      else
         do k = 1, na
            do j = 1, nout
               !$omp simd
               do i = 1, nb
                  b(i, j, k) = t(j, 1)*a(i, 1, k) + t(j, 2)*a(i, 2, k) + t(j, 3)*a(i, 3, k) &
                             + t(j, 4)*a(i, 4, k) + t(j, 5)*a(i, 5, k) + t(j, 6)*a(i, 6, k)
               end do
            end do
         end do
      end if
   end subroutine transform_d

   ! The p components of a(nb, nf, na), in place.  nf = 4 is an L shell,
   ! whose leading s component stays as it is.
   subroutine rotate_p(a, nb, nf, na, rot)
      integer,  intent(in)    :: nb, nf, na
      real(dp), intent(inout) :: a(nb, nf, na)
      real(dp), intent(in)    :: rot(3, 3)
      real(dp) :: x, y, z
      integer  :: i, k, o
      o = nf - 3
      select case (nb)
      case (3)
         do k = 1, na
            do i = 1, 3
               x = a(i, o+1, k); y = a(i, o+2, k); z = a(i, o+3, k)
               a(i, o+1, k) = rot(1, 1)*x + rot(1, 2)*y + rot(1, 3)*z
               a(i, o+2, k) = rot(2, 1)*x + rot(2, 2)*y + rot(2, 3)*z
               a(i, o+3, k) = rot(3, 1)*x + rot(3, 2)*y + rot(3, 3)*z
            end do
         end do
      case (4)
         do k = 1, na
            !$omp simd private(x, y, z)
            do i = 1, 4
               x = a(i, o+1, k); y = a(i, o+2, k); z = a(i, o+3, k)
               a(i, o+1, k) = rot(1, 1)*x + rot(1, 2)*y + rot(1, 3)*z
               a(i, o+2, k) = rot(2, 1)*x + rot(2, 2)*y + rot(2, 3)*z
               a(i, o+3, k) = rot(3, 1)*x + rot(3, 2)*y + rot(3, 3)*z
            end do
         end do
      case default
         do k = 1, na
            !$omp simd private(x, y, z)
            do i = 1, nb
               x = a(i, o+1, k); y = a(i, o+2, k); z = a(i, o+3, k)
               a(i, o+1, k) = rot(1, 1)*x + rot(1, 2)*y + rot(1, 3)*z
               a(i, o+2, k) = rot(2, 1)*x + rot(2, 2)*y + rot(2, 3)*z
               a(i, o+3, k) = rot(3, 1)*x + rot(3, 2)*y + rot(3, 3)*z
            end do
         end do
      end select
   end subroutine rotate_p

   ! The same for the fastest index, a(nf, na) to b(nf, na).  Four elements
   ! are stored whatever nf is, so that the store is one SIMD register; for
   ! a p the fourth is overwritten by the next column, and past the last it
   ! lands in the slack the caller leaves.
   subroutine rotate_first(a, b, nf, na, rot)
      integer,  intent(in)    :: nf, na
      real(dp), intent(in)    :: a(*), rot(3, 3)
      real(dp), intent(inout) :: b(*)
      real(dp) :: t(4, 3)
      integer  :: i, k, m
      t = 0.0_dp
      if (nf == 3) then
         t(1:3, :) = rot
         do k = 0, na - 1
            m = 3*k
            !$omp simd
            do i = 1, 4
               b(m + i) = t(i, 1)*a(m + 1) + t(i, 2)*a(m + 2) + t(i, 3)*a(m + 3)
            end do
         end do
      else
         t(2:4, :) = rot
         do k = 0, na - 1
            m = 4*k
            !$omp simd
            do i = 1, 4
               b(m + i) = t(i, 1)*a(m + 2) + t(i, 2)*a(m + 3) + t(i, 3)*a(m + 4)
            end do
            b(m + 1) = a(m + 1)
         end do
      end if
   end subroutine rotate_first

end module cint_rotaxis_2e
