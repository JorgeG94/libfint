!
! The core potentials of a whole molecule (cint_ecp_mol) against the shell
! pairs one by one (cint_ecp, cint_ecp_deriv).
!
! The two share no code: the local term is analytic in one and a radial
! quadrature in the other, and the projected term has another angular method
! and another grid.
!
! The molecule has two nuclei with potentials, on which every power of r from
! r^-2 to r^2 occurs, projectors up to l = 4, shells s to g on and off them,
! general contractions, and shells that share their exponents.  A second one has
! s and p primitives with exponents up to 9000.  For the first the second
! derivatives are compared with differences of the gradient, because the shell
! pairs would take minutes.
!
program ecp_mol_check
   use cint_const, only: dp
   use cint_bas, only: ATOM_OF, ANG_OF, NPRIM_OF, NCTR_OF, KAPPA_OF, PTR_EXP, PTR_COEFF, PTR_COORD, &
                       ATM_SLOTS, BAS_SLOTS, KAPPA_SP_SHELL, cint_shells_cart_offset, cint_shells_spheric_offset
   use cint_envs, only: PTR_ENV_START
   use cint_ecp_num, only: RADI_POWER, AS_ECPBAS_OFFSET, AS_NECPBAS, AS_RINV_ORIG_ATOM
   use cint_ecp_drv, only: ecp_scalar_cart, ecp_scalar_sph
   use cint_ecp_deriv, only: ecp_deriv1, ecp_deriv2
   use libcint_fortran, only: libcint_ecp_mol_t, libcint_ecp_mol_init, libcint_ecp_mol_parts, &
                              libcint_ecp_mol_matrix, libcint_ecp_mol_gradient, libcint_ecp_mol_hessian, &
                              libcint_ecp_mol_deriv_matrices, libcint_ecp_mol_atom_parts, &
                              libcint_ecp_mol_row_derivatives
   implicit none

   integer, parameter :: NATM = 4, MAXROW = 60, MAXENV = 400
   ! Relative to the largest number of each kind
   real(dp), parameter :: TOL = 1.0e-11_dp
   integer :: atm(0:NATM*ATM_SLOTS - 1), bas(0:MAXROW*BAS_SLOTS - 1), nrow, nbas, nenv, bad
   real(dp) :: env(0:MAXENV - 1)

   bad = 0
   call molecule(.false.)
   call compare('cartesian', .false., .false.)
   call compare('spherical', .true., .false.)
   call steep_molecule()
   call compare('steep', .false., .true.)
   call l_shells()
   call no_potential()
   call too_high_power()
   if (bad > 0) then
      print '(i0,a)', bad, ' checks failed'
      error stop 1
   end if
   print '(a)', 'ecp_mol_check: all pass'

contains

   subroutine report(what, diff, scale)
      character(*), intent(in) :: what
      real(dp), intent(in) :: diff, scale
      print '(a,t36,2es11.2)', what, diff, scale
      ! Not `>`, so that a NaN fails
      if (.not. (diff <= TOL*max(1.0_dp, scale) .and. scale > 0.0_dp)) then
         bad = bad + 1
         print '(a)', '   FAILED'
      end if
   end subroutine report

   integer function put(x)
      real(dp), intent(in) :: x(:)
      put = nenv
      env(nenv:nenv + size(x) - 1) = x
      nenv = nenv + size(x)
   end function put

   subroutine row(atom, l, slot3, ex, co)
      integer, intent(in) :: atom, l, slot3
      real(dp), intent(in) :: ex(:), co(:)
      integer :: o
      o = nrow*BAS_SLOTS
      bas(o:o + BAS_SLOTS - 1) = 0
      bas(o + ATOM_OF) = atom
      bas(o + ANG_OF) = l
      bas(o + NPRIM_OF) = size(ex)
      bas(o + NCTR_OF) = slot3
      bas(o + PTR_EXP) = put(ex)
      bas(o + PTR_COEFF) = put(co)
      nrow = nrow + 1
   end subroutine row

   ! With `sp`, two of the s and p shells are one L shell
   subroutine molecule(sp)
      logical, intent(in) :: sp
      real(dp), parameter :: R(3, 0:NATM - 1) = reshape([0.1_dp, -0.2_dp, 0.3_dp, 0.0_dp, 0.0_dp, 2.9_dp, &
                                                         2.1_dp, 0.7_dp, -1.0_dp, -5.5_dp, 4.0_dp, 0.4_dp], [3, NATM])
      real(dp), parameter :: LEX(3) = [6.1_dp, 1.3_dp, 0.31_dp]
      integer :: i

      atm = 0
      env = 0.0_dp
      nrow = 0
      nenv = PTR_ENV_START
      do i = 0, NATM - 1
         atm(i*ATM_SLOTS + PTR_COORD) = put(R(:, i))
      end do
      if (sp) then
         call row(0, 1, 1, LEX, [0.4_dp, 0.8_dp, 0.3_dp, -0.2_dp, 0.5_dp, 0.7_dp])
         bas((nrow - 1)*BAS_SLOTS + KAPPA_OF) = KAPPA_SP_SHELL
         call row(2, 1, 2, LEX(2:3), [0.4_dp, 0.8_dp, 0.3_dp, -0.2_dp, 0.5_dp, 0.7_dp, 0.1_dp, 0.9_dp])
         bas((nrow - 1)*BAS_SLOTS + KAPPA_OF) = KAPPA_SP_SHELL
      else
         call row(0, 0, 1, LEX, [0.4_dp, 0.8_dp, 0.3_dp])
         call row(0, 1, 1, LEX, [-0.2_dp, 0.5_dp, 0.7_dp])
         call row(2, 0, 2, LEX(2:3), [0.4_dp, 0.8_dp, 0.3_dp, -0.2_dp])
         call row(2, 1, 2, LEX(2:3), [0.5_dp, 0.7_dp, 0.1_dp, 0.9_dp])
      end if
      call row(0, 2, 1, [1.9_dp, 0.4_dp], [0.6_dp, 0.5_dp])
      call row(0, 4, 1, [1.1_dp], [0.8_dp])
      call row(1, 0, 1, [4.5_dp, 0.5_dp], [1.1_dp, 0.4_dp])
      call row(1, 2, 2, [2.2_dp, 0.35_dp], [0.5_dp, 0.4_dp, -0.7_dp, 1.0_dp])
      call row(2, 3, 1, [0.9_dp], [1.0_dp])
      call row(3, 0, 1, [0.16_dp], [0.8_dp])
      nbas = nrow
      ! ECP rows: slot 3 is the power of r plus 2
      call row(0, -1, 0, [1.7_dp], [-1.2_dp])
      call row(0, -1, 1, [3.1_dp, 0.9_dp], [-4.0_dp, 1.4_dp])
      call row(0, -1, 2, [12.0_dp], [-20.0_dp])
      call row(0, 0, 0, [2.5_dp], [3.0_dp])
      call row(0, 0, 2, [1.6_dp, 5.0_dp], [15.0_dp, -7.0_dp])
      call row(0, 1, 1, [1.4_dp], [5.0_dp])
      call row(0, 3, 2, [2.0_dp], [2.5_dp])
      call row(0, 4, 2, [1.2_dp], [-1.5_dp])
      call row(1, -1, 3, [1.5_dp], [2.2_dp])
      call row(1, -1, 4, [2.1_dp], [-1.7_dp])
      call row(1, -1, 1, [40.0_dp], [-9.0_dp])
      call row(1, 0, 3, [1.8_dp], [1.3_dp])
      call row(1, 2, 4, [0.9_dp], [0.8_dp])
      env(AS_ECPBAS_OFFSET) = real(nbas, dp)
      env(AS_NECPBAS) = real(nrow - nbas, dp)
   end subroutine molecule

   subroutine steep_molecule()
      integer :: i
      atm = 0
      env = 0.0_dp
      nrow = 0
      nenv = PTR_ENV_START
      do i = 0, NATM - 1
         atm(i*ATM_SLOTS + PTR_COORD) = put([0.2_dp, 1.1_dp*i, 0.3_dp*i*i])
      end do
      call row(0, 0, 1, [9000.0_dp, 60.0_dp, 0.5_dp], [2.0_dp, 1.1_dp, 0.4_dp])
      call row(1, 1, 1, [150.0_dp, 2.0_dp], [3.0_dp, 0.6_dp])
      call row(2, 0, 1, [2500.0_dp, 11.0_dp], [2.0_dp, 0.9_dp])
      call row(3, 1, 1, [0.3_dp], [0.9_dp])
      nbas = nrow
      call row(0, -1, 2, [1.7_dp], [-1.2_dp])
      call row(0, 1, 2, [2.5_dp], [3.0_dp])
      call row(1, -1, 1, [3.1_dp], [-4.0_dp])
      call row(1, 0, 2, [1.6_dp], [15.0_dp])
      env(AS_ECPBAS_OFFSET) = real(nbas, dp)
      env(AS_NECPBAS) = real(nrow - nbas, dp)
   end subroutine steep_molecule

   subroutine density(d)
      real(dp), intent(out) :: d(:, :)
      integer :: i, j
      do j = 1, size(d, 2)
         do i = 1, j
            d(i, j) = sin(real(7*i + 13*j + i*j, dp))
            d(j, i) = d(i, j)
         end do
      end do
   end subroutine density

   subroutine compare(name, sph, second)
      character(*), intent(in) :: name
      logical, intent(in) :: sph, second   !! second derivatives from the shell pairs
      type(libcint_ecp_mol_t) :: mol
      integer :: loc(0:nbas), n, i, j, c, x, y, k, a, b, ni, nj, nij, ret, part, i1, j1
      real(dp), allocatable :: v(:, :), v0(:, :), d(:, :), g(:, :), h(:, :, :, :), h0(:, :, :, :), dv(:, :, :, :)
      real(dp), allocatable :: dv0(:, :, :, :), g0(:, :), buf(:), vp(:, :), gp(:, :), hp(:, :, :, :), dvp(:, :, :, :), rows(:, :, :)
      real(dp) :: s
      real(dp), parameter :: STEP = 2.0e-3_dp, W(2) = [2.0_dp/3.0_dp, -1.0_dp/12.0_dp]
      logical :: ok

      if (sph) then
         call cint_shells_spheric_offset(loc, bas, nbas)
      else
         call cint_shells_cart_offset(loc, bas, nbas)
      end if
      n = loc(nbas)
      allocate (v(n, n), v0(n, n), d(n, n), g(3, NATM), g0(3, NATM), h(3, NATM, 3, NATM), h0(3, NATM, 3, NATM))
      allocate (dv(n, n, 3, NATM), dv0(n, n, 3, NATM), buf(0:9*40*40 - 1))
      call density(d)
      v = 0.0_dp; g = 0.0_dp; h = 0.0_dp; dv = 0.0_dp
      call libcint_ecp_mol_init(mol, atm, NATM, bas, nbas, env, sph, ok)
      if (.not. ok) error stop 'ecp_mol_check: refused'
      call libcint_ecp_mol_matrix(mol, v)
      call libcint_ecp_mol_gradient(mol, d, g)
      call libcint_ecp_mol_hessian(mol, d, h)
      call libcint_ecp_mol_deriv_matrices(mol, dv)

      v0 = 0.0_dp; g0 = 0.0_dp; h0 = 0.0_dp; dv0 = 0.0_dp
      do j = 0, nbas - 1
         do i = 0, nbas - 1
            ni = loc(i + 1) - loc(i)
            nj = loc(j + 1) - loc(j)
            nij = ni*nj
            a = bas(i*BAS_SLOTS + ATOM_OF) + 1
            b = bas(j*BAS_SLOTS + ATOM_OF) + 1
            if (sph) then
               ret = ecp_scalar_sph(buf, [i, j], atm, NATM, bas, nbas, env)
            else
               ret = ecp_scalar_cart(buf, [i, j], atm, NATM, bas, nbas, env)
            end if
            do j1 = 1, nj
               do i1 = 1, ni
                  if (ret /= 0) v0(loc(i) + i1, loc(j) + j1) = buf((j1 - 1)*ni + i1 - 1)
               end do
            end do
            do c = 1, 2      ! the two atoms with potentials
               env(AS_RINV_ORIG_ATOM) = real(c - 1, dp)
               ! `ip` differentiates with respect to the electron, hence the signs
               ret = ecp_deriv1(.not. sph, .true., buf, [i, j], atm, NATM, bas, env)
               if (ret /= 0) then
                  do x = 1, 3
                     do j1 = 1, nj
                        do i1 = 1, ni
                           s = -buf((x - 1)*nij + (j1 - 1)*ni + i1 - 1)
                           call add_deriv(dv0, loc(i) + i1, loc(j) + j1, x, a, s)
                           call add_deriv(dv0, loc(i) + i1, loc(j) + j1, x, c, -s)
                        end do
                     end do
                  end do
               end if
               do k = 1, merge(2, 0, second)
                  ret = ecp_deriv2(k == 2, .not. sph, .true., buf, [i, j], atm, NATM, bas, env)
                  if (ret == 0) cycle
                  do x = 1, 3
                     do y = 1, 3
                        s = 0.0_dp
                        do j1 = 1, nj
                           do i1 = 1, ni
                              s = s + 2.0_dp*d(loc(i) + i1, loc(j) + j1) &
                                  *buf((3*(x - 1) + y - 1)*nij + (j1 - 1)*ni + i1 - 1)
                           end do
                        end do
                        i1 = merge(a, b, k == 1)
                        h0(x, a, y, i1) = h0(x, a, y, i1) + s
                        h0(x, a, y, c) = h0(x, a, y, c) - s
                        h0(x, c, y, i1) = h0(x, c, y, i1) - s
                        h0(x, c, y, c) = h0(x, c, y, c) + s
                     end do
                  end do
               end do
            end do
         end do
      end do
      do c = 1, NATM
         do x = 1, 3
            g0(x, c) = sum(d*dv0(:, :, x, c))
         end do
      end do
      call report(name//' matrix', maxval(abs(v - v0)), maxval(abs(v0)))
      call report(name//' derivative matrices', maxval(abs(dv - dv0)), maxval(abs(dv0)))
      call report(name//' gradient', maxval(abs(g - g0)), maxval(abs(g0)))
      if (second) then
         call report(name//' second derivatives', maxval(abs(h - h0)), maxval(abs(h0)))
      else
         do c = 1, NATM
            do x = 1, 3
               do k = 1, 2
                  h0(:, :, x, c) = h0(:, :, x, c) + W(k)/STEP &
                                  *(moved(d, sph, c, x, k*STEP) - moved(d, sph, c, x, -k*STEP))
               end do
            end do
         end do
         call report(name//' second derivatives', 1.0e-3_dp*maxval(abs(h - h0)), maxval(abs(h0)))
      end if

      ! The parts add up to the whole, from several threads
      allocate (vp(n, n), gp(3, NATM), hp(3, NATM, 3, NATM), dvp(n, n, 3, NATM))
      vp = 0.0_dp; gp = 0.0_dp; hp = 0.0_dp; dvp = 0.0_dp
      !$omp parallel do schedule(dynamic) reduction(+:vp,gp,hp,dvp) num_threads(4)
      do part = 1, libcint_ecp_mol_parts(mol)
         call libcint_ecp_mol_matrix(mol, vp, part)
         call libcint_ecp_mol_gradient(mol, d, gp, part)
         call libcint_ecp_mol_hessian(mol, d, hp, part)
         call libcint_ecp_mol_deriv_matrices(mol, dvp, part)
      end do
      !$omp end parallel do
      call report(name//' parts, matrix', maxval(abs(v - vp)), maxval(abs(v)))
      call report(name//' parts, gradient', maxval(abs(g - gp)), maxval(abs(g)))
      call report(name//' parts, second derivatives', maxval(abs(h - hp)), maxval(abs(h)))
      call report(name//' parts, derivative matrices', maxval(abs(dv - dvp)), maxval(abs(dv)))

      ! One potential at a time, only the row function differentiated: put
      ! together, the same derivative matrices
      allocate (rows(n, n, 3))
      dvp = 0.0_dp
      do c = 1, NATM
         rows = 0.0_dp
         !$omp parallel do schedule(dynamic) reduction(+:rows) num_threads(4)
         do part = 1, libcint_ecp_mol_atom_parts(mol, c)
            call libcint_ecp_mol_row_derivatives(mol, c, rows, part)
         end do
         !$omp end parallel do
         do i = 0, nbas - 1
            a = bas(i*BAS_SLOTS + ATOM_OF) + 1
            do x = 1, 3
               do j1 = 1, n
                  do i1 = loc(i) + 1, loc(i + 1)
                     if (a == c .and. rows(i1, j1, x) /= 0.0_dp) bad = bad + 1
                     call add_deriv(dvp, i1, j1, x, a, rows(i1, j1, x))
                     call add_deriv(dvp, i1, j1, x, c, -rows(i1, j1, x))
                  end do
               end do
            end do
         end do
         vp = rows(:, :, 1)
         call libcint_ecp_mol_row_derivatives(mol, c, rows)
         if (c <= 2) call report(name//' rows, parts', maxval(abs(rows(:, :, 1) - 2.0_dp*vp)), maxval(abs(vp)))
      end do
      call report(name//' rows', maxval(abs(dv0 - dvp)), maxval(abs(dv0)))
   end subroutine compare

   ! The gradient with one nucleus displaced
   function moved(d, sph, atom, axis, by) result(g)
      real(dp), intent(in) :: d(:, :), by
      logical, intent(in) :: sph
      integer, intent(in) :: atom, axis
      real(dp) :: g(3, NATM)
      type(libcint_ecp_mol_t) :: mol
      logical :: ok
      integer :: at

      at = atm((atom - 1)*ATM_SLOTS + PTR_COORD) + axis - 1
      env(at) = env(at) + by
      call libcint_ecp_mol_init(mol, atm, NATM, bas, nbas, env, sph, ok)
      env(at) = env(at) - by
      g = 0.0_dp
      call libcint_ecp_mol_gradient(mol, d, g)
   end function moved

   subroutine add_deriv(dv, i, j, x, atom, s)
      real(dp), intent(inout) :: dv(:, :, :, :)
      integer, intent(in) :: i, j, x, atom
      real(dp), intent(in) :: s
      dv(i, j, x, atom) = dv(i, j, x, atom) + s
      dv(j, i, x, atom) = dv(j, i, x, atom) + s
   end subroutine add_deriv

   ! An L shell against the s and p shells it is made of
   subroutine l_shells()
      type(libcint_ecp_mol_t) :: mol
      ! Where the functions of s, p, s s, p p go in L and L L
      integer, parameter :: TO(12) = [1, 2, 3, 4, 5, 9, 6, 7, 8, 10, 11, 12]
      real(dp), allocatable :: v(:, :), w(:, :)
      integer, allocatable :: at(:)
      integer :: n, i
      logical :: ok

      call molecule(.false.)
      call libcint_ecp_mol_init(mol, atm, NATM, bas, nbas, env, .true., ok)
      n = 12 + 5 + 9 + 1 + 10 + 7 + 1
      allocate (v(n, n), w(n, n), at(n))
      at = [(i, i=1, n)]
      at(1:12) = TO
      v = 0.0_dp
      call libcint_ecp_mol_matrix(mol, v)
      call molecule(.true.)
      call libcint_ecp_mol_init(mol, atm, NATM, bas, nbas, env, .true., ok)
      w = 0.0_dp
      call libcint_ecp_mol_matrix(mol, w)
      call report('L shells', maxval(abs(v - w(at, at))), maxval(abs(v)))
      call molecule(.false.)
   end subroutine l_shells

   subroutine no_potential()
      type(libcint_ecp_mol_t) :: mol
      real(dp) :: v(1, 1)
      logical :: ok
      call molecule(.false.)
      env(AS_NECPBAS) = 0.0_dp
      v = 0.0_dp
      call libcint_ecp_mol_init(mol, atm, NATM, bas, nbas, env, .false., ok)
      if (ok) call libcint_ecp_mol_matrix(mol, v)
      if (.not. ok .or. libcint_ecp_mol_parts(mol) /= 0 .or. v(1, 1) /= 0.0_dp) then
         bad = bad + 1
         print '(a)', 'no potential: FAILED'
      end if
   end subroutine no_potential

   subroutine too_high_power()
      type(libcint_ecp_mol_t) :: mol
      logical :: ok
      call molecule(.false.)
      bas(nbas*BAS_SLOTS + RADI_POWER) = 5
      call libcint_ecp_mol_init(mol, atm, NATM, bas, nbas, env, .false., ok)
      if (ok) then
         bad = bad + 1
         print '(a)', 'a power that is not covered: FAILED'
      end if
   end subroutine too_high_power

end program ecp_mol_check
