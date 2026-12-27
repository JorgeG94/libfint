!
! Two-electron Coulomb integrals by Obara-Saika with Head-Gordon-Pople's
! contract-then-transfer split.
!
! A third route to the numbers int2e_cart/int2e_sph produce.  The vertical
! recurrence builds [e0|f0] -- every unit of angular momentum sitting on A
! and C -- inside the primitive loop; those are contracted; and only then
! do the horizontal recurrences move momentum onto B and D, which they can
! do once per contracted quartet because they depend on A-B and C-D and not
! on the exponents.  That is the whole idea, and it is worth most where the
! contraction is deep and the momentum high, which is where the rotated-axis
! kernels stop paying.
!
! The recurrences are generated, not written: scripts/hgp emits one module
! per class into src/hgp/, and scripts/hgp/check_numeric.py holds them to a
! McMurchie-Davidson reference in Python before any Fortran exists.  Nothing
! is expanded into a polynomial -- each intermediate is computed once from
! earlier ones -- which is the difference between this and the rotated-axis
! d classes that lost to Rys on table lookups.
!
! Ket primitives go through the vertical recurrence in lanes, blocks of VL
! side by side, and the transfers and the spherical transform run over
! whichever pair they do not touch, so all of it is SIMD.
!
! The attenuated operator erf(omega r)/r goes through the same kernels; the
! short-range one, omega < 0, is handed to Rys.
!
! Same shell-quartet interface as int2e_cart, L shells included.  It is a
! different algorithm from Rys and so cannot be bit-identical; hgp_check
! holds it to the Rys path at a documented tolerance.
!
module cint_hgp_2e
   use cint_const, only: dp
   use cint_bas, only: ANG_OF, BAS_SLOTS, cint_bas_is_sp
   use cint_envs, only: PTR_RANGE_OMEGA
   use cint_2e, only: int2e_cart, int2e_sph
   use cint_workspace, only: cint_ws
   use cint_rotaxis_lanes, only: VL
   use cint_pair_lanes, only: shell_t, load_shells, zero_block, prim_pairs, pair_weights, &
                              NF_KIND, KIND_D
   use cint_hgp_kernels, only: hgp_kernel, hgp_has_class, hgp_lanes, HGP_LMAX
   implicit none
   private

   public :: int2e_hgp_cart, int2e_hgp_sph, hgp_supported

   real(dp), parameter :: PI = 3.14159265358979323846_dp
   real(dp), parameter :: TWO_PI_52 = 2.0_dp * PI**2 * sqrt(PI)

contains

   ! Every shell of the quartet must be s, p, L or d.
   pure logical function hgp_supported(shls, bas) result(yes)
      integer, intent(in) :: shls(0:), bas(0:)
      integer :: x, l(0:3)
      do x = 0, 3
         l(x) = bas(BAS_SLOTS*shls(x) + ANG_OF)
         if (cint_bas_is_sp(shls(x), bas)) l(x) = 1
      end do
      yes = all(l <= HGP_LMAX)
   end function hgp_supported

   function int2e_hgp_cart(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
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
      has_value = hgp_drv(out, dims, shls, atm, bas, env, .false.)
   end function int2e_hgp_cart

   function int2e_hgp_sph(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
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
      has_value = hgp_drv(out, dims, shls, atm, bas, env, .true.)
   end function int2e_hgp_sph

   ! ---------------------------------------------------------------------
   !
   ! From here down the caller's arrays are assumed-size, so that no index is
   ! multiplied by a stride.  An actual argument that is contiguous, as every
   ! one is in practice, is passed on as it is.

   function hgp_drv(out, dims, shls, atm, bas, env, sph) result(has_value)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in)    :: dims(0:3), shls(0:3)
      integer,  intent(in)    :: atm(0:*), bas(0:*)
      real(dp), intent(in)    :: env(0:*)
      logical,  intent(in)    :: sph
      logical :: has_value

      type(shell_t) :: sh(0:3)
      real(dp) :: cutoff, ow
      integer  :: a, b, c, d, t, npb, npk

      call load_shells(shls, atm, bas, env, HGP_LMAX, sh, cutoff)
      ! 1/omega**2 for erf(omega r)/r, which is all the kernels need to know:
      ! 1/(p+q) becomes 1/(p + q + pq/omega**2) wherever it stands
      ow = 0.0_dp
      if (env(PTR_RANGE_OMEGA) > 0.0_dp) ow = 1.0_dp/env(PTR_RANGE_OMEGA)**2

      ! Canonical order: the higher kind first in each pair, which is the
      ! direction the transfers run, and the higher pair first.
      a = 0; b = 1; c = 2; d = 3
      if (sh(a)%rank < sh(b)%rank) then
         a = 1; b = 0
      end if
      if (sh(c)%rank < sh(d)%rank) then
         c = 3; d = 2
      end if
      npb = sh(a)%nprim*sh(b)%nprim
      npk = sh(c)%nprim*sh(d)%nprim
      t = (4*sh(a)%rank + sh(b)%rank) - (4*sh(c)%rank + sh(d)%rank)
      ! two equal pairs may go either way round: the fewer blocks the better
      if (t == 0) t = ((npb + VL - 1)/VL)*npk - ((npk + VL - 1)/VL)*npb
      if (t < 0) then
         t = a; a = c; c = t
         t = b; b = d; d = t
         t = npb; npb = npk; npk = t
      end if
      call quartet(out, dims, [a, b, c, d], sh(a), sh(b), sh(c), sh(d), env, cutoff, ow, sph, &
                   sh(a)%ntype*sh(b)%ntype, sh(a)%nctr*sh(b)%nctr, npb, &
                   sh(c)%ntype*sh(d)%ntype, sh(c)%nctr*sh(d)%nctr, npk, has_value)
      if (.not. has_value) call zero_block(out, dims, sh, sph)
   end function hgp_drv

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

      real(dp) :: bp(6*npb), kab(npb*ntb*ncb)
      real(dp) :: kp(8*(npk + VL - 1)), emin(npk), kcd((npk + VL - 1)*ntk*nck)
      ! the kernel leaves the ket components in columns of whole lanes
      real(dp) :: blk((NF_KIND(c%rank)*NF_KIND(d%rank) + VL - 1)*NF_KIND(a%rank)*NF_KIND(b%rank)*ncb*nck)
      integer  :: rk(0:3), nf(0:3), nbra, nket, nl, code, ld, lb

      has_value = .false.
      rk = [a%rank, b%rank, c%rank, d%rank]
      code = 1000*rk(0) + 100*rk(1) + 10*rk(2) + rk(3)
      if (.not. hgp_has_class(code)) then
         error stop "cint_hgp_2e: quartet beyond the generated classes"
      end if

      call bra_pairs(a, b, env, cutoff, npb, bp, kab, nbra)
      if (nbra == 0) return
      nl = hgp_lanes(code)
      call ket_pairs(c, d, a%r, env, cutoff, npk, nl, kp, emin, kcd, nket)
      if (nket == 0) return

      call hgp_kernel(code, nbra, ncb, bp, kab, (nket + nl - 1)/nl, nck, kp, emin, kcd, &
                      a%r - b%r, c%r - d%r, cutoff, ow, sph, blk, has_value)
      if (.not. has_value) return

      nf = NF_KIND(rk)
      lb = VL*((nf(2)*nf(3) + VL - 1)/VL)*nf(0)*nf(1)
      if (sph) where (rk == KIND_D) nf = 5
      ld = VL*((nf(2)*nf(3) + VL - 1)/VL)
      call scatter(blk, ld, lb, out, dims, perm, nf, [a%nctr, b%nctr, c%nctr, d%nctr])
   end subroutine quartet

   ! blk(ld, a + nf_a*b) per contraction, lb apart, the ket components c
   ! fastest, to the caller's layout.  Canonical position m holds original
   ! slot perm(m).
   subroutine scatter(blk, ld, lb, out, dims, perm, nf, nctr)
      real(dp), intent(in)  :: blk(0:*)
      real(dp), intent(inout) :: out(0:*)
      integer,  intent(in)  :: ld, lb, dims(0:3), perm(0:3), nf(0:3), nctr(0:3)
      integer :: ostr(0:3), sa, sb, sc, sd, oa, ob, oc, od, n, m
      integer :: ia, ib, ic, id, ca, cb, cc, cd

      ostr(0) = 1
      ostr(1) = dims(0)
      ostr(2) = dims(0)*dims(1)
      ostr(3) = dims(0)*dims(1)*dims(2)
      sa = ostr(perm(0)); sb = ostr(perm(1))
      sc = ostr(perm(2)); sd = ostr(perm(3))
      m = 0
      do cd = 0, nctr(3) - 1
         do cc = 0, nctr(2) - 1
            do cb = 0, nctr(1) - 1
               do ca = 0, nctr(0) - 1
                  n = m
                  do ib = 0, nf(1) - 1
                     ob = cc*nf(2)*sc + cd*nf(3)*sd + (ib + nf(1)*cb)*sb
                     do ia = 0, nf(0) - 1
                        oa = ob + (ia + nf(0)*ca)*sa
                        do id = 0, nf(3) - 1
                           od = oa + id*sd
                           select case (nf(2))
                           case (5)
                              out(od) = blk(n); out(od + sc) = blk(n+1); out(od + 2*sc) = blk(n+2)
                              out(od + 3*sc) = blk(n+3); out(od + 4*sc) = blk(n+4)
                           case (4)
                              out(od) = blk(n); out(od + sc) = blk(n+1)
                              out(od + 2*sc) = blk(n+2); out(od + 3*sc) = blk(n+3)
                           case default
                              oc = od
                              do ic = 0, nf(2) - 1
                                 out(oc) = blk(n + ic)
                                 oc = oc + sc
                              end do
                           end select
                           n = n + nf(2)
                        end do
                        n = n + ld - nf(2)*nf(3)
                     end do
                  end do
                  m = m + lb
               end do
            end do
         end do
      end do
   end subroutine scatter

   ! The bra pair table, a column each over the pairs: p, 1/(2p), P - A and
   ! mu R^2; and the weights.
   subroutine bra_pairs(sa, sb, env, cutoff, np, bp, kab, nbra)
      type(shell_t), intent(in) :: sa, sb
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)  :: cutoff
      integer,  intent(in)  :: np
      real(dp), intent(out) :: bp(*), kab(*)
      integer,  intent(out) :: nbra
      integer  :: i, n, ja(np+VL), jb(np+VL)
      real(dp) :: a(np+VL), b(np+VL), rp(np+VL), eab(np+VL), w(np+VL), ba(3)

      ba = sb%r - sa%r
      call prim_pairs(sa, sb, env, sum(ba*ba), cutoff, n, ja, jb, a, b, rp, eab, w)
      nbra = n
      if (n == 0) return
      !$omp simd
      do i = 1, n
         bp(i)       = a(i) + b(i)
         bp(i + n)   = 0.5_dp*rp(i)
         bp(i + 2*n) = b(i)*rp(i)*ba(1)
         bp(i + 3*n) = b(i)*rp(i)*ba(2)
         bp(i + 4*n) = b(i)*rp(i)*ba(3)
         bp(i + 5*n) = eab(i)
      end do
      call pair_weights(sa, sb, env, n, ja, jb, w, n, kab)
   end subroutine bra_pairs

   ! The ket pair table, in columns whose length m is a whole number of
   ! blocks of nl lanes: q, 1/(2q), Q - C and Q - A.  The lanes past nket
   ! repeat the last primitive with no weight.  emin is the smallest nu R^2
   ! in a block, which is what a bra primitive is screened against.
   subroutine ket_pairs(sc, sd, ra, env, cutoff, np, nl, kp, emin, kcd, nket)
      type(shell_t), intent(in) :: sc, sd
      real(dp), intent(in)    :: env(0:*)
      real(dp), intent(in)  :: ra(3), cutoff
      integer,  intent(in)  :: np, nl
      real(dp), intent(out) :: kp(*), emin(*), kcd(*)
      integer,  intent(out) :: nket
      integer  :: i, n, m, jc(np + VL), jd(np + VL)
      real(dp) :: c(np + VL), d(np + VL), rq(np + VL), ecd(np + VL), w(np + VL), dc(3), ca(3), y

      dc = sd%r - sc%r
      ca = sc%r - ra
      call prim_pairs(sc, sd, env, sum(dc*dc), cutoff, n, jc, jd, c, d, rq, ecd, w)
      nket = n
      if (n == 0) return
      m = nl*((n + nl - 1)/nl)
      do i = n + 1, m
         c(i) = c(n); d(i) = d(n); rq(i) = rq(n); ecd(i) = ecd(n)
         jc(i) = jc(n); jd(i) = jd(n); w(i) = 0.0_dp
      end do
      !$omp simd private(y)
      do i = 1, m
         y = d(i)*rq(i)
         kp(i)       = c(i) + d(i)
         kp(i + m)   = 0.5_dp*rq(i)
         kp(i + 2*m) = y*dc(1)
         kp(i + 3*m) = y*dc(2)
         kp(i + 4*m) = y*dc(3)
         kp(i + 5*m) = ca(1) + y*dc(1)
         kp(i + 6*m) = ca(2) + y*dc(2)
         kp(i + 7*m) = ca(3) + y*dc(3)
         w(i) = TWO_PI_52*w(i)
      end do
      do i = 1, m/nl
         emin(i) = minval(ecd(nl*(i-1)+1:nl*i))
      end do
      call pair_weights(sc, sd, env, m, jc, jd, w, m, kcd)
   end subroutine ket_pairs

end module cint_hgp_2e
