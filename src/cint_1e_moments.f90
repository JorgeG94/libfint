!
! Multipole moments of shell pairs, <i| U_lm(r - C) |j>, for every order
! l = 0..lmax at once.
!
! U_lm are the scaled regular solid harmonics of White and Head-Gordon,
! J. Chem. Phys. 101, 6593 (1994), in real form and without the
! Condon-Shortley phase:
!
!    U_lm = r^l P_l^|m|(cos theta) / (l+|m|)! * cos(|m| phi)   m >= 0
!                                             * sin(|m| phi)   m <  0
!
! so U_00 = 1, U_1 = (y/2, z, x/2) for m = -1, 0, 1.  Component l*l + l + m,
! counted from zero.
!
! U_lm solves Laplace's equation, so its mean over a Gaussian about P is its
! value at P, and over a Hermite Gaussian it is a derivative there:
!
!    int U_lm(r-C) d^t/dPx d^u/dPy d^v/dPz exp(-p (r-P)^2)
!       = (pi/p)^(3/2) d^t/dx d^u/dy d^v/dz U_lm(P-C)
!
! and a derivative of U_l is a combination of two U_(l-1).  With m >= 0, C the
! cosine and S the sine functions,
!
!    d/dz U_l,m = U_l-1,m
!    d/dx C_l,m = (C_l-1,m-1 - C_l-1,m+1)/2      d/dx C_l,0 = -C_l-1,1
!    d/dx S_l,m = (S_l-1,m-1 - S_l-1,m+1)/2
!    d/dy C_l,m = -(S_l-1,m-1 + S_l-1,m+1)/2     d/dy C_l,0 = -S_l-1,1
!    d/dy S_l,m = (C_l-1,m-1 + C_l-1,m+1)/2
!
! They are turned into moments of (r-A)^k, A the centre of the shell of higher
! angular momentum, and contracted; the other shell is then expanded about A
! once per contracted pair.
!
module cint_1e_moments
   use cint_const,     only: dp
   use cint_envs
   use cint_workspace, only: cint_ws, ws_ensure, ws_alloc_d, ws_alloc_i, ws_mark, ws_rewind
   use cint_bas,       only: NPRIM_OF, PTR_EXP, PTR_COEFF, cint_cart_comp
   use cint_g1e,       only: cint_init_int1e_envvars, cint_common_fac_sp
   use cint_1e,        only: apply_c2s_cart_1e, apply_c2s_sph_1e
   use cint_1e_points, only: ntri, make_tables, to_moments, shift_polynomials
   implicit none
   private

   public :: int1e_moments_cart, int1e_moments_sph, solid_harmonics

   real(dp), parameter :: PI = 3.1415926535897932384626433832795029_dp
   integer,  parameter :: NBLK = 32
   integer,  parameter :: NG1E(0:7) = [0, 0, 0, 0, 0, 1, 0, 1]

contains

   function int1e_moments_cart(out, dims, shls, atm, natm, bas, nbas, env, ws, c, lmax) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas, lmax
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: c(3)
      logical :: has_value
      has_value = moments_drv(.true., out, dims, shls, atm, natm, bas, nbas, env, ws, c, lmax)
   end function int1e_moments_cart

   function int1e_moments_sph(out, dims, shls, atm, natm, bas, nbas, env, ws, c, lmax) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas, lmax
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: c(3)
      logical :: has_value
      has_value = moments_drv(.false., out, dims, shls, atm, natm, bas, nbas, env, ws, c, lmax)
   end function int1e_moments_sph

   function moments_drv(cart, out, dims, shls, atm, natm, bas, nbas, env, ws, c, lmax) result(has_value)
      logical,  intent(in)    :: cart
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas, lmax
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      real(dp), intent(in)    :: c(3)
      logical  :: has_value
      type(cint_env_vars) :: envs
      integer  :: li, lj, lo, nc, nf, nctr, nt, nout, n, n1, n2, m, dmark, imark
      integer  :: oidx, opow, orec, osrc, obp, oacc, oblk, oh, ohalf, od, owt, ogctr
      integer  :: i_prim, j_prim, i_ctr, j_ctr, ip, jp, ic, jc, ai_o, aj_o, ci_o, cj_o
      real(dp) :: ai, aj, p, eij, fac, rp(3), ro(3)

      call cint_init_int1e_envvars(envs, NG1E, shls, atm, natm, bas, nbas, env)
      li = envs%i_l; lj = envs%j_l; nf = envs%nf
      lo = li + lj
      nt = ntri(lo)
      nc = (lmax+1)**2
      i_ctr = envs%x_ctr(0); j_ctr = envs%x_ctr(1)
      nctr = i_ctr*j_ctr
      i_prim = bas_of(envs, NPRIM_OF, envs%shls(0)); j_prim = bas_of(envs, NPRIM_OF, envs%shls(1))
      ai_o = bas_of(envs, PTR_EXP, envs%shls(0));   aj_o = bas_of(envs, PTR_EXP, envs%shls(1))
      ci_o = bas_of(envs, PTR_COEFF, envs%shls(0)); cj_o = bas_of(envs, PTR_COEFF, envs%shls(1))

      call ws_ensure(ws, nc*(nt*nctr + nt + 8) + (NBLK+1)*nf*nctr + 3*(li+2)*(lj+2)*(lo+1) + 2*nf + 64, &
                     (lo+1)**3 + 7*nt + 4*nc + 64)
      call ws_alloc_i(ws, (lo+1)**3, oidx)
      call ws_alloc_i(ws, 3*nt, opow)
      call ws_alloc_i(ws, 4*nt, orec)
      call ws_alloc_i(ws, 4*nc, osrc)
      call ws_alloc_d(ws, 3*(li+2)*(lj+2)*(lo+1), obp)
      call ws_alloc_d(ws, nc*nt*nctr, oacc)
      call ws_alloc_d(ws, NBLK*nf*nctr, oblk)
      call ws_alloc_d(ws, nc*nt, oh)
      call ws_alloc_d(ws, nc, ohalf)
      call ws_alloc_d(ws, 3*nc, od)
      call ws_alloc_d(ws, 4*nc, owt)
      call ws_alloc_d(ws, nf*nctr, ogctr)
      call make_tables(lo, nt, ws%i(oidx:), ws%i(opow:), ws%i(orec:))
      call derivative_table(lmax, nc, ws%i(osrc:), ws%d(owt:))
      ws%d(oacc:oacc+nc*nt*nctr-1) = 0.0_dp
      ro = merge(envs%ri, envs%rj, li >= lj)
      call shift_polynomials(li, lj, lo, ro - envs%ri, ro - envs%rj, ws%d(obp:))

      has_value = .false.
      do jp = 0, j_prim - 1
      do ip = 0, i_prim - 1
         ai = envs%env(ai_o + ip); aj = envs%env(aj_o + jp)
         p = ai + aj
         eij = ai*aj/p * sum((envs%ri - envs%rj)**2)
         if (eij > envs%expcutoff) cycle
         has_value = .true.
         rp = (ai*envs%ri + aj*envs%rj) / p
         fac = exp(-eij) * cint_common_fac_sp(li) * cint_common_fac_sp(lj) * sqrt(PI/p)**3
         call solid_harmonics(rp - c, lmax, ws%d(oh:))
         call differentiate(lmax, nc, nt, ws%i(orec:), ws%i(osrc:), ws%d(owt:), ws%d(oh:))
         ws%d(ohalf:ohalf+nc-1) = 0.5_dp/p
         do m = 0, 2
            ws%d(od+m*nc:od+(m+1)*nc-1) = rp(m+1) - ro(m+1)
         end do
         ! in blocks of components that stay in the first cache
         do n = 0, nc - 1, NBLK
            call to_moments(nc, min(NBLK, nc-n), lo, lo, nt, ws%i(oidx:), ws%d(ohalf:), ws%d(od:), ws%d(oh+n:))
         end do
         do jc = 0, j_ctr - 1
            do ic = 0, i_ctr - 1
               call accumulate(nc*nt, fac * envs%env(ci_o + ic*i_prim + ip) * envs%env(cj_o + jc*j_prim + jp), &
                               ws%d(oh:), ws%d(oacc + nc*nt*(jc*i_ctr + ic):))
            end do
         end do
      end do
      end do

      nout = dims(0)*dims(1)
      call ws_mark(ws, dmark, imark)
      do n1 = 0, nc - 1, NBLK
         n2 = min(NBLK, nc - n1)
         do m = 0, nctr - 1
            call shell_blocks(nc, n2, li, lj, lo, nt, ws%i(oidx:), ws%d(oacc + nc*nt*m + n1:), ws%d(obp:), &
                              NBLK, ws%d(oblk + NBLK*nf*m:))
         end do
         do n = 0, n2 - 1
            call ws_rewind(ws, dmark, imark)
            do m = 0, nf*nctr - 1
               ws%d(ogctr + m) = ws%d(oblk + m*NBLK + n)
            end do
            if (cart) then
               call apply_c2s_cart_1e(out(nout*(n1+n):), ws%d(ogctr:), dims, envs)
            else
               call apply_c2s_sph_1e(out(nout*(n1+n):), ws%d(ogctr:), dims, envs, ws)
            end if
         end do
      end do
   end function moments_drv

   pure subroutine accumulate(n, c, x, y)
      integer,  intent(in)    :: n
      real(dp), intent(in)    :: c, x(n)
      real(dp), intent(inout) :: y(n)
      y = y + c*x
   end subroutine accumulate

   ! U_lm(r) for l = 0..lmax.
   pure subroutine solid_harmonics(r, lmax, u)
      real(dp), intent(in)  :: r(3)
      integer,  intent(in)  :: lmax
      real(dp), intent(out) :: u(0:(lmax+1)**2-1)
      integer  :: l, m, s, k
      real(dp) :: r2
      u(0) = 1.0_dp
      r2 = sum(r**2)
      do l = 1, lmax
         k = l*l + l
         s = k - 2*l                   ! the centre of the shell below
         u(k+l) = (r(1)*u(s+l-1) - merge(0.0_dp, r(2)*u(s-l+1), l == 1)) / (2*l)
         u(k-l) = (r(2)*u(s+l-1) + merge(0.0_dp, r(1)*u(s-l+1), l == 1)) / (2*l)
         do m = -(l-1), l-1
            u(k+m) = (2*l-1)*r(3)*u(s+m)
            if (abs(m) < l-1) u(k+m) = u(k+m) - r2*u(s-2*l+2+m)
            u(k+m) = u(k+m) / ((l-m)*(l+m))
         end do
      end do
   end subroutine solid_harmonics

   ! Where the x and y derivatives of a component come from, and with what
   ! factors: entries 1 and 2 for x, 3 and 4 for y.
   pure subroutine derivative_table(lmax, nc, src, wt)
      integer,  intent(in)  :: lmax, nc
      integer,  intent(out) :: src(4, 0:nc-1)
      real(dp), intent(out) :: wt(4, 0:nc-1)
      integer :: l, m, k, s, a
      src = 0
      wt = 0.0_dp
      do l = 1, lmax
         do m = -l, l
            k = l*l + l + m
            s = l*l - l
            a = abs(m)
            if (m == 0) then
               if (l < 2) cycle
               src(1, k) = s + 1; wt(1, k) = -1.0_dp
               src(3, k) = s - 1; wt(3, k) = -1.0_dp
               cycle
            end if
            ! the same kind one lower and one higher, then the other kind;
            ! there is no sine function of m = 0
            if (m > 0 .or. a > 1) then
               src(1, k) = s + sign(a-1, m); wt(1, k) = 0.5_dp
            end if
            if (m < 0 .or. a > 1) then
               src(3, k) = s - sign(a-1, m); wt(3, k) = sign(0.5_dp, real(-m, dp))
            end if
            if (a + 1 <= l - 1) then
               src(2, k) = s + sign(a+1, m); wt(2, k) = -0.5_dp
               src(4, k) = s - sign(a+1, m); wt(4, k) = sign(0.5_dp, real(-m, dp))
            end if
         end do
      end do
   end subroutine derivative_table

   ! h(:,0) holds U at a point; fills in its derivatives.
   pure subroutine differentiate(lmax, nc, nt, rec, src, wt, h)
      integer,  intent(in)    :: lmax, nc, nt, rec(4, 0:nt-1), src(4, 0:nc-1)
      real(dp), intent(in)    :: wt(4, 0:nc-1)
      real(dp), intent(inout) :: h(0:nc-1, 0:nt-1)
      integer :: e, b, k, l, m, x
      do e = 1, nt - 1
         b = rec(2, e)
         if (rec(1, e) == 3) then
            h(0, e) = 0.0_dp
            do l = 1, lmax
               k = l*l + l
               h(k-l, e) = 0.0_dp
               h(k+l, e) = 0.0_dp
               do m = 1-l, l-1
                  h(k+m, e) = h(k-2*l+m, b)
               end do
            end do
         else
            x = 2*rec(1, e) - 1
            do k = 0, nc - 1
               h(k, e) = wt(x, k)*h(src(x, k), b) + wt(x+1, k)*h(src(x+1, k), b)
            end do
         end if
      end do
   end subroutine differentiate

   ! The shell block of n1 components from their moments.
   pure subroutine shell_blocks(ld, n1, li, lj, lo, nt, idx, vm, b, ldo, out)
      integer,  intent(in)  :: ld, n1, li, lj, lo, nt, ldo, idx(0:lo, 0:lo, 0:lo)
      real(dp), intent(in)  :: vm(ld, 0:nt-1), b(0:lo, 0:li+1, 0:lj+1, 3)
      real(dp), intent(inout) :: out(ldo, 0:*)
      integer  :: nx(0:CART_MAX-1, 2), ny(0:CART_MAX-1, 2), nz(0:CART_MAX-1, 2)
      integer  :: i, j, n, k, m, kx, ky, kz, ix, iy, iz, jx, jy, jz, term(nt+3)
      real(dp) :: g, f(nt+3), y(NBLK)
      call cint_cart_comp(nx(:,1), ny(:,1), nz(:,1), li)
      call cint_cart_comp(nx(:,2), ny(:,2), nz(:,2), lj)
      n = 0
      do j = 0, (lj+1)*(lj+2)/2 - 1
         jx = nx(j,2); jy = ny(j,2); jz = nz(j,2)
         do i = 0, (li+1)*(li+2)/2 - 1
            ix = nx(i,1); iy = ny(i,1); iz = nz(i,1)
            m = 0
            do kz = 0, iz + jz
               do ky = 0, iy + jy
                  do kx = 0, ix + jx
                     g = b(kx, ix, jx, 1) * b(ky, iy, jy, 2) * b(kz, iz, jz, 3)
                     if (g == 0.0_dp) cycle
                     m = m + 1
                     term(m) = idx(kx, ky, kz)
                     f(m) = g
                  end do
               end do
            end do
            ! four at a time: the sum is what limits this, not the products
            term(m+1:m+3) = 0
            f(m+1:m+3) = 0.0_dp
            y(1:n1) = 0.0_dp
            do k = 1, m, 4
               y(1:n1) = y(1:n1) + f(k)*vm(1:n1, term(k)) + f(k+1)*vm(1:n1, term(k+1)) &
                                 + f(k+2)*vm(1:n1, term(k+2)) + f(k+3)*vm(1:n1, term(k+3))
            end do
            out(1:n1, n) = y(1:n1)
            n = n + 1
         end do
      end do
   end subroutine shell_blocks

end module cint_1e_moments
