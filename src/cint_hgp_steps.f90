!
! The once-per-quartet steps the generated HGP kernels share.
!
module cint_hgp_steps
   use cint_const, only: dp
   use cint_tab_cart2sph, only: g_trans_cart2sph
   implicit none
   private
   public :: d_to_sph, flip

   ! Where the d block starts in g_trans_cart2sph, (m, f) at offset + 6 m + f.
   integer, parameter :: C2S_D = 10

contains

   ! The six Cartesian d components (xx, xy, xz, yy, yz, zz) of a(nb, 6, na)
   ! to the five spherical ones (xy, yz, z2, xz, x2-y2), closing up in place
   ! to a(nb, 5, na).  Safe in place: a column is only ever written after
   ! everything in it has been read, row by row.
   subroutine d_to_sph(a, nb, na)
      integer,  intent(in)    :: nb, na
      real(dp), intent(inout) :: a(nb, *)
      real(dp) :: c1, c2, c3, c4, xx, xy, xz, yy, yz, zz
      integer  :: i, j, k, m, n
      c1 = g_trans_cart2sph(C2S_D + 1)
      c2 = g_trans_cart2sph(C2S_D + 6*2 + 0)
      c3 = g_trans_cart2sph(C2S_D + 6*2 + 5)
      c4 = g_trans_cart2sph(C2S_D + 6*4 + 0)
      do k = 0, na - 1
         m = 6*k; n = 5*k
         do j = 0, nb - 1, 4
            !$omp simd private(xx, xy, xz, yy, yz, zz)
            do i = j + 1, j + 4
               xx = a(i, m+1); xy = a(i, m+2); xz = a(i, m+3)
               yy = a(i, m+4); yz = a(i, m+5); zz = a(i, m+6)
               a(i, n+1) = c1*xy
               a(i, n+2) = c1*yz
               a(i, n+3) = c2*(xx + yy) + c3*zz
               a(i, n+4) = c1*xz
               a(i, n+5) = c4*(xx - yy)
            end do
         end do
      end do
   end subroutine d_to_sph

   ! The transpose: the leading nr rows and n columns of a(lda, n) to
   ! b(ldb, nr), whose rows past n are zeroed.
   subroutine flip(a, lda, nr, n, ldb, b)
      integer,  intent(in)  :: lda, nr, n, ldb
      real(dp), intent(in)  :: a(lda, n)
      real(dp), intent(out) :: b(ldb, nr)
      integer :: i, j
      do j = 1, nr
         do i = 1, n
            b(i, j) = a(j, i)
         end do
         do i = n + 1, ldb
            b(i, j) = 0.0_dp
         end do
      end do
   end subroutine flip

end module cint_hgp_steps
