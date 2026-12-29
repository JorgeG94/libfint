!
! The Rys quadrature over VL primitive quartets at a time.
!
! What cint_g0_2e and cint_gout2e do for one primitive quartet, with the same
! operations in the same order, so that every lane has the same bits.  The g
! array is theirs with the lanes in front: g(v,k) is their g(k).
!
module cint_rys_lanes
   use cint_const, only: dp
   use cint_envs, only: cint_env_vars, G2D4D_UNROLLED, G2D4D_LJ, G2D4D_KJ, G2D4D_IL
   use cint_rotaxis_lanes, only: VL
   use cint_rys_roots, only: cint_rys_roots_lr
   use cint_g2e_unrolled_lanes
   implicit none
   private
   public :: rys_lanes, rys_lanes_g, add_lanes, add_weighted, sum_lanes
   public :: Q_AIJ, Q_AKL, Q_FAC, Q_RIJ, Q_RKL, NQ

   ! A primitive quartet, q(v,:): p, q, the prefactor, P and Q.
   integer, parameter :: Q_AIJ = 1, Q_AKL = 2, Q_FAC = 3, Q_RIJ = 4, Q_RKL = 7, NQ = 9

contains

   ! The Cartesian integrals t(v,n) of nl primitive quartets.  Lanes past nl
   ! hold zeros.  False if a root search failed.
   function rys_lanes(nl, q, envs, idx, nf, g, t) result(ok)
      integer,  intent(in)    :: nl, nf
      real(dp), intent(inout) :: q(VL, NQ)
      type(cint_env_vars), intent(in) :: envs
      integer,  intent(in)    :: idx(*)
      real(dp), intent(inout) :: g(VL, 0:*)
      real(dp), intent(out)   :: t(VL, nf)
      logical :: ok
      integer :: v
      ok = rys_lanes_g(nl, q, envs, g)
      if (.not. ok) return
      if (envs%g_size == 1) then
         do v = 1, VL
            t(v, 1) = g(v, 2)
         end do
      else
         call gout(nf, envs%nrys_roots, idx, g, t)
      end if
   end function rys_lanes

   ! Only the g array of the nl primitive quartets.
   function rys_lanes_g(nl, q, envs, g) result(ok)
      integer,  intent(in)    :: nl
      real(dp), intent(inout) :: q(VL, NQ)
      type(cint_env_vars), intent(in) :: envs
      real(dp), intent(inout) :: g(VL, 0:*)
      logical :: ok

      integer  :: nr, ow, v, i, k
      real(dp), dimension(VL) :: a0, a1, fac1, x, theta, dx, dy, dz
      real(dp) :: u(VL, 0:envs%nrys_roots-1), w(VL, 0:envs%nrys_roots-1)
      real(dp) :: b(VL, 0:envs%nrys_roots-1, 9)
      real(dp) :: u1(0:envs%nrys_roots-1), w1(0:envs%nrys_roots-1)
      real(dp) :: omega, ut, u2, tmp1, tmp2, tmp3, tmp4, tmp5, ro(3), so(3)

      nr = envs%nrys_roots
      ok = .false.
      do k = 1, NQ
         do v = nl + 1, VL
            q(v, k) = q(1, k)
         end do
      end do
      q(nl + 1:, Q_FAC) = 0.0_dp

      !$omp simd
      do v = 1, VL
         dx(v) = q(v, Q_RIJ)     - q(v, Q_RKL)
         dy(v) = q(v, Q_RIJ + 1) - q(v, Q_RKL + 1)
         dz(v) = q(v, Q_RIJ + 2) - q(v, Q_RKL + 2)
         a1(v) = q(v, Q_AIJ)*q(v, Q_AKL)
         a0(v) = a1(v)/(q(v, Q_AIJ) + q(v, Q_AKL))
         fac1(v) = sqrt(a0(v)/(a1(v)*a1(v)*a1(v)))*q(v, Q_FAC)
         x(v) = a0(v)*(dx(v)*dx(v) + dy(v)*dy(v) + dz(v)*dz(v))
      end do
      omega = envs%omega
      if (omega > 0.0_dp) then
         !$omp simd
         do v = 1, VL
            theta(v) = omega*omega/(omega*omega + a0(v))
            x(v) = x(v)*theta(v)
            fac1(v) = fac1(v)*sqrt(theta(v))
         end do
      end if
      do v = 1, nl
         if (cint_rys_roots_lr(nr, x(v), u1, w1) /= 0) return
         do i = 0, nr - 1
            u(v, i) = u1(i)
            w(v, i) = w1(i)
         end do
      end do
      do i = 0, nr - 1
         do v = nl + 1, VL
            u(v, i) = u(1, i)
            w(v, i) = w(1, i)
         end do
      end do
      ok = .true.

      if (envs%g_size == 1) then
         do v = 1, VL
            g(v, 0:1) = 1.0_dp
            g(v, 2) = w(v, 0)*fac1(v)
         end do
         return
      end if
      if (omega > 0.0_dp) then
         do i = 0, nr - 1
            !$omp simd private(ut)
            do v = 1, VL
               ut = u(v, i)*theta(v)
               u(v, i) = ut/(u(v, i) + 1.0_dp - ut)
            end do
         end do
      end if

      ro = envs%rx_in_rijrx
      so = envs%rx_in_rklrx
      ow = 2*envs%g_size
      do i = 0, nr - 1
         !$omp simd private(u2, tmp1, tmp2, tmp3, tmp4, tmp5)
         do v = 1, VL
            u2 = a0(v)*u(v, i)
            tmp4 = 0.5_dp/(u2*(q(v, Q_AIJ) + q(v, Q_AKL)) + a1(v))
            tmp5 = u2*tmp4
            tmp1 = 2.0_dp*tmp5
            tmp2 = tmp1*q(v, Q_AKL)
            tmp3 = tmp1*q(v, Q_AIJ)
            b(v, i, B00) = tmp5
            b(v, i, B10) = tmp5 + tmp4*q(v, Q_AKL)
            b(v, i, B01) = tmp5 + tmp4*q(v, Q_AIJ)
            b(v, i, C00X) = q(v, Q_RIJ)     - ro(1) - tmp2*dx(v)
            b(v, i, C00Y) = q(v, Q_RIJ + 1) - ro(2) - tmp2*dy(v)
            b(v, i, C00Z) = q(v, Q_RIJ + 2) - ro(3) - tmp2*dz(v)
            b(v, i, C0PX) = q(v, Q_RKL)     - so(1) + tmp3*dx(v)
            b(v, i, C0PY) = q(v, Q_RKL + 1) - so(2) + tmp3*dy(v)
            b(v, i, C0PZ) = q(v, Q_RKL + 2) - so(3) + tmp3*dz(v)
            g(v, ow + i) = w(v, i)*fac1(v)
         end do
      end do

      if (envs%f_g0_2d4d == G2D4D_UNROLLED) then
         call g0_2e_2d4d_unrolled_lanes(64*envs%li_ceil + 16*envs%lj_ceil + 4*envs%lk_ceil + envs%ll_ceil, &
                                        g, b, envs%rirj, envs%rkrl)
      else
         do i = 0, 2
            call recur(VL*nr, envs%li_ceil + envs%lj_ceil, envs%lk_ceil + envs%ll_ceil, &
                       VL*envs%g2d_ijmax, VL*envs%g2d_klmax, C00X + i, C0PX + i, b, &
                       i == 2, VL*i*envs%g_size, g)
            call transfer_4d(envs, envs%rirj(i), envs%rkrl(i), VL*i*envs%g_size, g)
         end do
      end if
   end function rys_lanes_g

   ! cint_g0_2e_2d for one direction, over n = lanes times roots; g starts
   ! after og, and ic and ip say which columns of b are C00 and C0P.
   subroutine recur(n, nmax, mmax, dn, dm, ic, ip, b, weighted, og, g)
      integer,  intent(in) :: n, nmax, mmax, dn, dm, ic, ip, og
      real(dp), intent(in) :: b(n, *)
      logical,  intent(in) :: weighted   ! the weights are in g already
      real(dp), intent(inout) :: g(*)
      integer :: i, j, m, o
      if (.not. weighted) then
         do i = 1, n
            g(og + i) = 1.0_dp
         end do
      end if
      if (nmax > 0) then
         !$omp simd
         do i = 1, n
            g(og + i + dn) = b(i, ic)*g(og + i)
         end do
         do j = 1, nmax - 1
            o = og + j*dn
            !$omp simd
            do i = 1, n
               g(i + o + dn) = b(i, ic)*g(i + o) + j*b(i, B10)*g(i + o - dn)
            end do
         end do
      end if
      if (mmax == 0) return
      !$omp simd
      do i = 1, n
         g(og + i + dm) = b(i, ip)*g(og + i)
      end do
      do m = 1, mmax - 1
         o = og + m*dm
         !$omp simd
         do i = 1, n
            g(i + o + dm) = b(i, ip)*g(i + o) + m*b(i, B01)*g(i + o - dm)
         end do
      end do
      if (nmax == 0) return
      !$omp simd
      do i = 1, n
         g(og + i + dn + dm) = b(i, ip)*g(og + i + dn) + b(i, B00)*g(og + i)
      end do
      do m = 1, mmax - 1
         o = og + m*dm + dn
         !$omp simd
         do i = 1, n
            g(i + o + dm) = b(i, ip)*g(i + o) + m*b(i, B01)*g(i + o - dm) + b(i, B00)*g(i + o - dn)
         end do
      end do
      do m = 1, mmax
         do j = 1, nmax - 1
            o = og + m*dm + j*dn
            !$omp simd
            do i = 1, n
               g(i + o + dn) = b(i, ic)*g(i + o) + j*b(i, B10)*g(i + o - dn) + m*b(i, B00)*g(i + o - dm)
            end do
         end do
      end do
   end subroutine recur

   ! cint_g0_{lj,kj,il,ik}2d_4d for one direction, whose g starts after og.
   subroutine transfer_4d(envs, rij, rkl, og, g)
      type(cint_env_vars), intent(in) :: envs
      real(dp), intent(in)    :: rij, rkl
      integer,  intent(in)    :: og
      real(dp), intent(inout) :: g(*)
      integer :: li, lj, lk, ll, nmax, mmax, n, di, dj, dk, dl, i, j, k, l, dc, dd, lc, ld, db

      li = envs%li_ceil; lj = envs%lj_ceil; lk = envs%lk_ceil; ll = envs%ll_ceil
      nmax = li + lj; mmax = lk + ll
      n = VL*envs%nrys_roots
      di = VL*envs%g_stride_i; dk = VL*envs%g_stride_k
      dl = VL*envs%g_stride_l; dj = VL*envs%g_stride_j

      ! The ket is built up on d and shifted to c, whichever of k and l they are.
      if (envs%f_g0_2d4d == G2D4D_LJ .or. envs%f_g0_2d4d == G2D4D_IL) then
         dc = dk; dd = dl; lc = lk; ld = ll
      else
         dc = dl; dd = dk; lc = ll; ld = lk
      end if
      if (envs%f_g0_2d4d == G2D4D_LJ .or. envs%f_g0_2d4d == G2D4D_KJ) then
         do i = 1, li
            do j = 0, nmax - i
               do l = 0, mmax
                  call shift(n, rij, dj, og + 1 + j*dj + l*dd + i*di, og + 1 + j*dj + l*dd + (i-1)*di, g)
               end do
            end do
         end do
         do j = 0, lj
            do k = 1, lc
               do l = 0, mmax - k
                  call shift(n*(li+1), rkl, dd, og + 1 + j*dj + l*dd + k*dc, og + 1 + j*dj + l*dd + (k-1)*dc, g)
               end do
            end do
         end do
      else
         do k = 1, lc
            do l = 0, mmax - k
               call shift(n*(nmax+1), rkl, dd, og + 1 + l*dd + k*dc, og + 1 + l*dd + (k-1)*dc, g)
            end do
         end do
         db = n*(nmax + 1)
         do j = 1, lj
            do l = 0, ld
               do k = 0, lc
                  call shift(db - di*j, rij, di, og + 1 + j*dj + l*dd + k*dc, og + 1 + (j-1)*dj + l*dd + k*dc, g)
               end do
            end do
         end do
      end if
   end subroutine transfer_4d

   ! g(a:) = r g(b:) + g(b+up:), n of each.
   subroutine shift(n, r, up, a, b, g)
      integer,  intent(in)    :: n, up, a, b
      real(dp), intent(in)    :: r
      real(dp), intent(inout) :: g(*)
      integer :: i
      !$omp simd
      do i = 0, n - 1
         g(a + i) = r*g(b + i) + g(b + up + i)
      end do
   end subroutine shift

   ! t(v,n) = sum over the roots of gx gy gz, left to right.
   subroutine gout(nf, nr, idx, g, t)
      integer,  intent(in)  :: nf, nr, idx(3, nf)
      real(dp), intent(in)  :: g(VL, 0:*)
      real(dp), intent(out) :: t(VL, nf)
      integer  :: n, i, v, x, y, z
      real(dp) :: s(VL)
      select case (nr)
      case (1)
         do n = 1, nf
            x = idx(1, n); y = idx(2, n); z = idx(3, n)
            !$omp simd
            do v = 1, VL
               t(v, n) = g(v, x)*g(v, y)*g(v, z)
            end do
         end do
      case (2)
         do n = 1, nf
            x = idx(1, n); y = idx(2, n); z = idx(3, n)
            !$omp simd
            do v = 1, VL
               t(v, n) = g(v, x)*g(v, y)*g(v, z) + g(v, x+1)*g(v, y+1)*g(v, z+1)
            end do
         end do
      case (3)
         do n = 1, nf
            x = idx(1, n); y = idx(2, n); z = idx(3, n)
            !$omp simd
            do v = 1, VL
               t(v, n) = g(v, x)*g(v, y)*g(v, z) + g(v, x+1)*g(v, y+1)*g(v, z+1) &
                       + g(v, x+2)*g(v, y+2)*g(v, z+2)
            end do
         end do
      case (4)
         do n = 1, nf
            x = idx(1, n); y = idx(2, n); z = idx(3, n)
            !$omp simd
            do v = 1, VL
               t(v, n) = g(v, x)*g(v, y)*g(v, z) + g(v, x+1)*g(v, y+1)*g(v, z+1) &
                       + g(v, x+2)*g(v, y+2)*g(v, z+2) + g(v, x+3)*g(v, y+3)*g(v, z+3)
            end do
         end do
      case (5)
         do n = 1, nf
            x = idx(1, n); y = idx(2, n); z = idx(3, n)
            !$omp simd
            do v = 1, VL
               t(v, n) = g(v, x)*g(v, y)*g(v, z) + g(v, x+1)*g(v, y+1)*g(v, z+1) &
                       + g(v, x+2)*g(v, y+2)*g(v, z+2) + g(v, x+3)*g(v, y+3)*g(v, z+3) &
                       + g(v, x+4)*g(v, y+4)*g(v, z+4)
            end do
         end do
      case default
         do n = 1, nf
            x = idx(1, n); y = idx(2, n); z = idx(3, n)
            !$omp simd
            do v = 1, VL
               s(v) = g(v, x)*g(v, y)*g(v, z)
            end do
            do i = 1, nr - 1
               !$omp simd
               do v = 1, VL
                  s(v) = s(v) + g(v, x+i)*g(v, y+i)*g(v, z+i)
               end do
            end do
            !$omp simd
            do v = 1, VL
               t(v, n) = s(v)
            end do
         end do
      end select
   end subroutine gout

   ! gc = gc + t(1,:) + t(2,:) + ..., one lane after the other; assigns if first.
   subroutine add_lanes(nl, nf, t, first, gc)
      integer,  intent(in)    :: nl, nf
      real(dp), intent(in)    :: t(VL, nf)
      logical,  intent(in)    :: first
      real(dp), intent(inout) :: gc(nf)
      integer  :: n, v, v0
      real(dp) :: s
      v0 = 1
      if (first) then
         v0 = 2
         do n = 1, nf
            gc(n) = t(1, n)
         end do
      end if
      if (v0 == 1 .and. nl == 4) then
         do n = 1, nf
            gc(n) = gc(n) + t(1, n) + t(2, n) + t(3, n) + t(4, n)
         end do
         return
      end if
      do n = 1, nf
         s = gc(n)
         do v = v0, nl
            s = s + t(v, n)
         end do
         gc(n) = s
      end do
   end subroutine add_lanes

   ! gc(v,n) = gc(v,n) + w(v,iw(n)) t(v,n); assigns if first.
   subroutine add_weighted(nl, nf, iw, w, t, first, gc)
      integer,  intent(in)    :: nl, nf, iw(nf)
      real(dp), intent(inout) :: w(VL, 0:15)
      real(dp), intent(in)    :: t(VL, nf)
      logical,  intent(in)    :: first
      real(dp), intent(inout) :: gc(VL, nf)
      integer :: n, v, k
      do k = 0, 15
         do v = nl + 1, VL
            w(v, k) = 0.0_dp
         end do
      end do
      if (first) then
         do n = 1, nf
            k = iw(n)
            !$omp simd
            do v = 1, VL
               gc(v, n) = w(v, k)*t(v, n)
            end do
         end do
      else
         do n = 1, nf
            k = iw(n)
            !$omp simd
            do v = 1, VL
               gc(v, n) = gc(v, n) + w(v, k)*t(v, n)
            end do
         end do
      end if
   end subroutine add_weighted

   ! s(n) = sum over the lanes
   subroutine sum_lanes(nf, gc, s)
      integer,  intent(in)  :: nf
      real(dp), intent(in)  :: gc(VL, nf)
      real(dp), intent(out) :: s(nf)
      integer  :: n, v
      real(dp) :: x
      do n = 1, nf
         x = gc(1, n)
         do v = 2, VL
            x = x + gc(v, n)
         end do
         s(n) = x
      end do
   end subroutine sum_lanes

end module cint_rys_lanes
