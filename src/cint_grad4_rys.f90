!
! The gradient of a shell quartet contracted with its density, by Rys
! quadrature: any angular momentum, for the quartets the kernels of
! cint_grad4_2e do not reach.  See doc/GRAD4.md, section 5.
!
module cint_grad4_rys
   use cint_const, only: dp
   use cint_bas, only: NPRIM_OF, PTR_EXP, PTR_COEFF, NF_SP, cint_cart_comp, cint_cart_comp_sp
   use cint_cart2sph, only: cint_s2c_ket_sph
   use cint_envs, only: cint_env_vars, pair_data, bas_of, CART_MAX
   use cint_g1e, only: cint_common_fac_sp
   use cint_g2e, only: cint_init_int2e_envvars, cint_g0_2e
   use cint_rotaxis_lanes, only: VL
   use cint_rys_lanes, only: rys_lanes_g, Q_AIJ, Q_AKL, Q_FAC, Q_RIJ, Q_RKL, NQ
   use cint_screen, only: cint_log_max_pgto_coeff, cint_set_pairdata
   implicit none
   private

   public :: grad4_rys

   ! One shell of the quartet
   type :: shell_t
      integer  :: l, nf, nctr, nprim, ex, co
      logical  :: sp
      real(dp) :: r(0:2)
      integer  :: p(3, CART_MAX) ! powers of x, y and z of each function
   end type shell_t

contains

   ! grad and gam as in int2e_grad4_cart/sph.  Not for omega < 0.
   subroutine grad4_rys(grad, gam, shls, atm, natm, bas, nbas, env, sph, cutoff, has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(0:*)
      integer,  intent(in)  :: shls(0:3), natm, nbas
      integer,  intent(in), target :: atm(0:), bas(0:)
      real(dp), intent(in), target :: env(0:)
      logical,  intent(in)  :: sph
      real(dp), intent(in)  :: cutoff
      logical,  intent(out) :: has_value

      ! One order more on the first centre of each pair.  The second follows
      ! from it: x - B = (x - A) + (A - B).
      integer, parameter :: ng(0:7) = [1, 0, 1, 0, 2, 1, 1, 3]
      type(cint_env_vars) :: envs
      type(shell_t) :: s(0:3)
      real(dp), allocatable :: cart(:)
      integer :: x, nroots

      call cint_init_int2e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)
      ! ... but only one of them at a time, so fewer roots do than envs has
      nroots = (envs%i_l + envs%j_l + envs%k_l + envs%l_l + 1)/2 + 1
      envs%g_stride_i = envs%g_stride_i/envs%nrys_roots*nroots
      envs%g_stride_j = envs%g_stride_j/envs%nrys_roots*nroots
      envs%g_stride_k = envs%g_stride_k/envs%nrys_roots*nroots
      envs%g_stride_l = envs%g_stride_l/envs%nrys_roots*nroots
      envs%g_size = envs%g_size/envs%nrys_roots*nroots
      envs%g2d_ijmax = envs%g2d_ijmax/envs%nrys_roots*nroots
      envs%g2d_klmax = envs%g2d_klmax/envs%nrys_roots*nroots
      envs%nrys_roots = nroots
      envs%rys_order = nroots

      s%l = [envs%i_l, envs%j_l, envs%k_l, envs%l_l]
      s%nf = [envs%nfi, envs%nfj, envs%nfk, envs%nfl]
      do x = 0, 3
         associate (a => s(x))
            a%nctr = envs%x_ctr(x)
            a%nprim = bas_of(envs, NPRIM_OF, shls(x))
            a%ex = bas_of(envs, PTR_EXP, shls(x))
            a%co = bas_of(envs, PTR_COEFF, shls(x))
            a%sp = btest(envs%sp_mask, x)
            if (a%sp) then
               call cint_cart_comp_sp(a%p(1, :NF_SP), a%p(2, :NF_SP), a%p(3, :NF_SP))
            else
               call cint_cart_comp(a%p(1, :a%nf), a%p(2, :a%nf), a%p(3, :a%nf), a%l)
            end if
         end associate
      end do
      s(0)%r = envs%ri; s(1)%r = envs%rj; s(2)%r = envs%rk; s(3)%r = envs%rl

      if (sph .and. any(s%l > 1)) then
         call to_cartesian(gam, s, cart)
         call primitives(grad, cart, s, envs, env, cutoff, has_value)
      else
         call primitives(grad, gam, s, envs, env, cutoff, has_value)
      end if
   end subroutine grad4_rys

   ! The density over spherical functions, turned over to Cartesian ones.
   subroutine to_cartesian(gam, s, cart)
      real(dp), intent(in) :: gam(0:*)
      type(shell_t), intent(in) :: s(0:3)
      real(dp), allocatable, intent(out) :: cart(:)
      real(dp), allocatable :: next(:)
      integer :: x, d(0:3), n

      d = s%nctr*merge(s%nf, 2*s%l + 1, s%sp)
      cart = gam(0:product(d) - 1)
      do x = 0, 3
         if (s(x)%l < 2) cycle
         n = product(d(x + 1:))*s(x)%nctr
         allocate (next(product(d(:x - 1))*s(x)%nf*n))
         call cint_s2c_ket_sph(cart, product(d(:x - 1)), n, next, s(x)%l)
         call move_alloc(next, cart)
         d(x) = s(x)%nctr*s(x)%nf
      end do
   end subroutine to_cartesian

   ! Primitive quartets go VL at a time.  One that is left alone has its roots
   ! in the lanes instead, filled up with zeros.
   subroutine primitives(grad, gam, s, envs, env, cutoff, has_value)
      real(dp), intent(out) :: grad(3, 0:3)
      real(dp), intent(in)  :: gam(*)
      type(shell_t), intent(in) :: s(0:3)
      type(cint_env_vars), intent(inout) :: envs
      real(dp), intent(in)  :: env(0:)
      real(dp), intent(in)  :: cutoff
      logical,  intent(out) :: has_value

      type(pair_data) :: bra(0:s(0)%nprim*s(1)%nprim - 1), ket(0:s(2)%nprim*s(3)%nprim - 1)
      ! On the heap: with i shells these are megabytes
      real(dp), allocatable :: g(:, :), f(:, :, :), one(:), gkl(:), gij(:)
      real(dp) :: q(VL, NQ), two_a(VL, 0:2), part(3, 0:2), ckl
      real(dp) :: wi(VL, s(0)%nf), wj(VL, s(1)%nf), wk(VL, s(2)%nf), wl(VL, s(3)%nf)
      integer  :: i, j, k, l, ij, kl, nij, nkl, nl
      logical  :: plain, general

      has_value = .false.
      grad = 0.0_dp
      if (no_pairs(s(0), s(1), bra) .or. no_pairs(s(2), s(3), ket)) return

      nij = s(0)%nf*s(0)%nctr*s(1)%nf*s(1)%nctr
      nkl = s(2)%nf*s(3)%nf
      plain = .not. any(s%sp)
      general = any(s%nctr > 1)
      allocate (g(VL, 0:3*envs%g_size - 1), f(VL, envs%nrys_roots*product(s%l + 1), 3), one(0:3*envs%g_size - 1))
      if (general) allocate (gkl(nij*nkl), gij(s(0)%nf*s(1)%nf*nkl))
      part = 0.0_dp
      ! A lane never used must hold numbers: its weight of zero multiplies them
      wj = 0.0_dp
      wk = 0.0_dp
      wl = 0.0_dp
      nl = 0

      do l = 0, s(3)%nprim - 1
         do k = 0, s(2)%nprim - 1
            kl = l*s(2)%nprim + k
            if (ket(kl)%cceij + minval(bra%cceij) > cutoff) cycle
            if (general) call fold(gam, nij, 1, s(2), s(3), weights(s(2), k), weights(s(3), l), gkl)
            ckl = ket(kl)%eij*envs%common_factor
            do j = 0, s(1)%nprim - 1
               do i = 0, s(0)%nprim - 1
                  ij = j*s(0)%nprim + i
                  if (bra(ij)%cceij + ket(kl)%cceij > cutoff) cycle
                  nl = nl + 1
                  two_a(nl, :) = 2.0_dp*[env(s(0)%ex + i), env(s(1)%ex + j), env(s(2)%ex + k)]
                  q(nl, Q_AIJ) = env(s(0)%ex + i) + env(s(1)%ex + j)
                  q(nl, Q_AKL) = env(s(2)%ex + k) + env(s(3)%ex + l)
                  q(nl, Q_RIJ:Q_RIJ + 2) = bra(ij)%rij
                  q(nl, Q_RKL:Q_RKL + 2) = ket(kl)%rij
                  q(nl, Q_FAC) = ckl*bra(ij)%eij
                  if (general) then
                     ! Each primitive quartet has a density of its own
                     call fold(gkl, 1, nkl, s(0), s(1), weights(s(0), i), weights(s(1), j), gij)
                     call flush(gij)
                  else
                     if (plain) then
                        q(nl, Q_FAC) = q(nl, Q_FAC)*env(s(0)%co + i)*env(s(1)%co + j)*env(s(2)%co + k)*env(s(3)%co + l)
                     else
                        wi(nl:nl, :) = transpose(weights(s(0), i))
                        wj(nl:nl, :) = transpose(weights(s(1), j))
                        wk(nl:nl, :) = transpose(weights(s(2), k))
                        wl(nl:nl, :) = transpose(weights(s(3), l))
                     end if
                     if (nl == VL) call flush(gam)
                  end if
               end do
            end do
         end do
      end do
      call flush(gam)
      grad(:, 0:2) = part
      grad(:, 3) = -sum(part, 2)

   contains

      ! The gradient of the nl primitive quartets in q
      subroutine flush(density)
         real(dp), intent(in) :: density(*)
         integer :: nr, x
         if (nl == 0) return
         nr = envs%nrys_roots
         if (nl == 1) then
            nr = (nr + VL - 1)/VL
            if (.not. alone(g, 3*envs%g_size/envs%nrys_roots, nr)) error stop "libfint: no Rys roots"
            do x = 0, 2
               two_a(:, x) = two_a(1, x)
            end do
            if (.not. (plain .or. general)) then
               wi = spread(wi(1, :), 1, VL)
               wj = spread(wj(1, :), 1, VL)
               wk = spread(wk(1, :), 1, VL)
               wl = spread(wl(1, :), 1, VL)
            end if
         else
            if (.not. rys_lanes_g(nl, q, envs, g)) error stop "libfint: no Rys roots"
            two_a(nl + 1:, :) = 0.0_dp
            if (.not. plain) wi(nl + 1:, :) = 0.0_dp
         end if
         has_value = .true.
         if (plain .or. general) then
            call without_one_axis(density, s, nr, strides(nr), g, f)
         else
            call without_one_axis(density, s, nr, strides(nr), g, f, wi, wj, wk, wl)
         end if
         call differentiate(g, s, nr, strides(nr), two_a, f, part)
         nl = 0
      end subroutine flush

      ! Steps in g between powers of i, j, k and l and between axes
      pure function strides(nr) result(d)
         integer, intent(in) :: nr
         integer :: d(0:4)
         d = [envs%g_stride_i, envs%g_stride_j, envs%g_stride_k, envs%g_stride_l, envs%g_size]/envs%nrys_roots*nr
      end function strides

      ! The first quartet of q, with its roots in the lanes
      logical function alone(g, n, nr) result(ok)
         integer,  intent(in)  :: n, nr
         real(dp), intent(out) :: g(VL*nr, 0:n - 1)
         integer :: i, m
         envs%ai = q(1, Q_AIJ); envs%aj = 0.0_dp
         envs%ak = q(1, Q_AKL); envs%al = 0.0_dp
         envs%fac = q(1, Q_FAC)
         ok = cint_g0_2e(one, q(1, Q_RIJ:Q_RIJ + 2), q(1, Q_RKL:Q_RKL + 2), 0.0_dp, envs) /= 0
         m = envs%nrys_roots
         do i = 0, n - 1
            g(:m, i) = one(i*m:(i + 1)*m - 1)
            g(m + 1:, i) = 0.0_dp
         end do
      end function alone

      ! The products of two shells; true if none matters.
      logical function no_pairs(a, b, pairs)
         type(shell_t), intent(in) :: a, b
         type(pair_data), intent(inout) :: pairs(0:)
         real(dp) :: loga(0:a%nprim - 1), logb(0:b%nprim - 1)
         call cint_log_max_pgto_coeff(loga, env, a%co, a%nprim, a%nctr*merge(2, 1, a%sp))
         call cint_log_max_pgto_coeff(logb, env, b%co, b%nprim, b%nctr*merge(2, 1, b%sp))
         no_pairs = cint_set_pairdata(pairs, env, a%ex, env, b%ex, a%r, b%r, loga, logb, a%l + 1, b%l + 1, &
                                      a%nprim, b%nprim, sum((a%r - b%r)**2), cutoff, 0.0_dp)
      end function no_pairs

      ! The coefficients of primitive ip in every function of a shell
      pure function weights(a, ip) result(w)
         type(shell_t), intent(in) :: a
         integer, intent(in) :: ip
         real(dp) :: w(a%nf, a%nctr)
         integer :: m
         do m = 1, a%nctr
            w(:, m) = env(a%co + (m - 1)*a%nprim + ip)
            if (.not. a%sp) cycle
            w(1, m) = cint_common_fac_sp(0)*w(1, m)
            w(2:, m) = cint_common_fac_sp(1)*env(a%co + (a%nctr + m - 1)*a%nprim + ip)
         end do
      end function weights

   end subroutine primitives

   ! The density of primitives of shells a and b, from that of their contractions.
   pure subroutine fold(gam, nl, nt, a, b, wa, wb, out)
      integer,  intent(in)  :: nl, nt
      type(shell_t), intent(in) :: a, b
      real(dp), intent(in)  :: gam(nl, a%nf, a%nctr, b%nf, b%nctr, nt)
      real(dp), intent(in)  :: wa(a%nf, a%nctr), wb(b%nf, b%nctr)
      real(dp), intent(out) :: out(nl, a%nf, b%nf, nt)
      integer :: t, ma, mb, ia, ib
      out = 0.0_dp
      do t = 1, nt
         do mb = 1, b%nctr
            do ib = 1, b%nf
               do ma = 1, a%nctr
                  do ia = 1, a%nf
                     out(:, ia, ib, t) = out(:, ia, ib, t) + wa(ia, ma)*wb(ib, mb)*gam(:, ia, ma, ib, mb, t)
                  end do
               end do
            end do
         end do
      end do
   end subroutine fold

   ! f(:,:,p,x) = the sum of the density times the other two factors over the
   ! functions with the factor p of axis x: what a derivative along x still
   ! has to be multiplied with.  With the weights of the functions in each
   ! lane, or none.
   pure subroutine without_one_axis(gam, s, nr, d, g, f, wi, wj, wk, wl)
      type(shell_t), intent(in) :: s(0:3)
      integer,  intent(in)  :: nr, d(0:4)
      real(dp), intent(in)  :: gam(s(0)%nf, s(1)%nf, s(2)%nf, s(3)%nf)
      real(dp), intent(in)  :: g(VL, 0:*)
      real(dp), intent(out) :: f(VL, 0:nr*product(s%l + 1) - 1, 3)
      real(dp), intent(in), dimension(VL, *), optional :: wi, wj, wk, wl
      real(dp) :: w(VL, s(0)%nf)
      integer  :: i, j, k, l, m(3), n(3), c(3)
      c(1) = nr*(s(0)%l + 1)
      c(2) = c(1)*(s(1)%l + 1)
      c(3) = c(2)*(s(2)%l + 1)
      f = 0.0_dp
      do l = 1, s(3)%nf
         do k = 1, s(2)%nf
            do j = 1, s(1)%nf
               m = c(1)*s(1)%p(:, j) + c(2)*s(2)%p(:, k) + c(3)*s(3)%p(:, l)
               n = d(1)*s(1)%p(:, j) + d(2)*s(2)%p(:, k) + d(3)*s(3)%p(:, l) + d(4)*[0, 1, 2]
               if (present(wi)) then
                  do i = 1, s(0)%nf
                     w(:, i) = gam(i, j, k, l)*wi(:, i)*wj(:, j)*wk(:, k)*wl(:, l)
                  end do
                  call weighted_row(nr, s(0)%nf, s(0)%p, s(0)%l, w, &
                                    g(:, n(1):n(1) + c(1) - 1), g(:, n(2):n(2) + c(1) - 1), g(:, n(3):n(3) + c(1) - 1), &
                                    f(:, m(1):m(1) + c(1) - 1, 1), f(:, m(2):m(2) + c(1) - 1, 2), &
                                    f(:, m(3):m(3) + c(1) - 1, 3))
               else
                  call row(nr, s(0)%nf, s(0)%p, s(0)%l, gam(:, j, k, l), &
                           g(:, n(1):n(1) + c(1) - 1), g(:, n(2):n(2) + c(1) - 1), g(:, n(3):n(3) + c(1) - 1), &
                           f(:, m(1):m(1) + c(1) - 1, 1), f(:, m(2):m(2) + c(1) - 1, 2), f(:, m(3):m(3) + c(1) - 1, 3))
               end if
            end do
         end do
      end do
   end subroutine without_one_axis

   ! The functions of the first shell, for one function of each other shell.
   pure subroutine row(nr, nf, p, lmax, gam, vx, vy, vz, fx, fy, fz)
      integer,  intent(in) :: nr, nf, lmax, p(3, nf)
      real(dp), intent(in) :: gam(nf)
      real(dp), intent(in), dimension(VL, nr, 0:lmax) :: vx, vy, vz
      real(dp), intent(inout), dimension(VL, nr, 0:lmax) :: fx, fy, fz
      real(dp) :: a, b
      integer  :: i, r, v, x, y, z
      do i = 1, nf
         x = p(1, i); y = p(2, i); z = p(3, i)
         do r = 1, nr
            !$omp simd private(a, b)
            do v = 1, VL
               a = gam(i)*vx(v, r, x)
               b = vy(v, r, y)*vz(v, r, z)
               fx(v, r, x) = fx(v, r, x) + gam(i)*b
               fy(v, r, y) = fy(v, r, y) + a*vz(v, r, z)
               fz(v, r, z) = fz(v, r, z) + a*vy(v, r, y)
            end do
         end do
      end do
   end subroutine row

   ! The same with a density for each lane
   pure subroutine weighted_row(nr, nf, p, lmax, gam, vx, vy, vz, fx, fy, fz)
      integer,  intent(in) :: nr, nf, lmax, p(3, nf)
      real(dp), intent(in) :: gam(VL, nf)
      real(dp), intent(in), dimension(VL, nr, 0:lmax) :: vx, vy, vz
      real(dp), intent(inout), dimension(VL, nr, 0:lmax) :: fx, fy, fz
      real(dp) :: a, b
      integer  :: i, r, v, x, y, z
      do i = 1, nf
         x = p(1, i); y = p(2, i); z = p(3, i)
         do r = 1, nr
            !$omp simd private(a, b)
            do v = 1, VL
               a = gam(v, i)*vx(v, r, x)
               b = vy(v, r, y)*vz(v, r, z)
               fx(v, r, x) = fx(v, r, x) + gam(v, i)*b
               fy(v, r, y) = fy(v, r, y) + a*vz(v, r, z)
               fz(v, r, z) = fz(v, r, z) + a*vy(v, r, y)
            end do
         end do
      end do
   end subroutine weighted_row

   ! Adds f times the derivatives of its axis' factor with respect to the
   ! places of the first three shells: d/dR of (x - R)^n exp(-a (x - R)^2).
   ! The fourth is minus their sum.
   pure subroutine differentiate(g, s, nr, d, two_a, f, grad)
      real(dp), intent(in) :: g(VL, 0:*)
      type(shell_t), intent(in) :: s(0:3)
      integer,  intent(in) :: nr, d(0:4)
      real(dp), intent(in) :: two_a(VL, 0:2)
      real(dp), intent(in) :: f(VL, 0:nr - 1, 0:s(0)%l, 0:s(1)%l, 0:s(2)%l, 0:s(3)%l, 3)
      real(dp), intent(inout) :: grad(3, 0:2)
      real(dp) :: same(VL), up(VL, 0:1), down(VL, 0:2), ab(3)
      integer  :: i, j, k, l, x, r, v, at
      ab = s(0)%r - s(1)%r
      do x = 1, 3
         same = 0.0_dp
         up = 0.0_dp
         down = 0.0_dp
         do l = 0, s(3)%l
            do k = 0, s(2)%l
               do j = 0, s(1)%l
                  do i = 0, s(0)%l
                     do r = 0, nr - 1
                        at = (x - 1)*d(4) + i*d(0) + j*d(1) + k*d(2) + l*d(3) + r
                        !$omp simd
                        do v = 1, VL
                           same(v) = same(v) + f(v, r, i, j, k, l, x)*g(v, at)
                           up(v, 0) = up(v, 0) + f(v, r, i, j, k, l, x)*g(v, at + d(0))
                           up(v, 1) = up(v, 1) + f(v, r, i, j, k, l, x)*g(v, at + d(2))
                        end do
                        if (i > 0) down(:, 0) = down(:, 0) + i*f(:, r, i, j, k, l, x)*g(:, at - d(0))
                        if (j > 0) down(:, 1) = down(:, 1) + j*f(:, r, i, j, k, l, x)*g(:, at - d(1))
                        if (k > 0) down(:, 2) = down(:, 2) + k*f(:, r, i, j, k, l, x)*g(:, at - d(2))
                     end do
                  end do
               end do
            end do
         end do
         grad(x, 0) = grad(x, 0) + sum(two_a(:, 0)*up(:, 0) - down(:, 0))
         grad(x, 1) = grad(x, 1) + sum(two_a(:, 1)*(up(:, 0) + ab(x)*same) - down(:, 1))
         grad(x, 2) = grad(x, 2) + sum(two_a(:, 2)*up(:, 1) - down(:, 2))
      end do
   end subroutine differentiate

end module cint_grad4_rys
