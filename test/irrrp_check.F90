!
! int1e_irrrp, the integrals of three coordinates and the gradient of the
! second function, against differences of int1e_rrr when the atom of that
! function moves: <i|x x x nabla|j> = -d/dR_j <i|x x x|j>.
!
program irrrp_check
   use cint_const, only: dp
   use cint_bas, only: ATM_SLOTS, BAS_SLOTS, ATOM_OF, PTR_COORD, cint_cgto_cart, cint_cgto_spheric
   use cint_envs, only: PTR_ENV_START, PTR_COMMON_ORIG
   use cint_workspace, only: cint_ws
   use cint_test_systems, only: n_reference_basis, reference_basis_name, setup_c2h6_geometry, setup_reference_basis
   use cint_gen_intor1, only: int1e_irrrp_cart, int1e_irrrp_sph, int1e_rrr_cart, int1e_rrr_sph
   implicit none

   integer, parameter :: MAXBAS = 200, NATM = 8
   real(dp), parameter :: STEP = 1.0e-3_dp
   ! relative to the largest integral of the block, or to 1
   real(dp), parameter :: TOL = 1.0e-7_dp
   integer(4) :: catm(ATM_SLOTS, NATM), cbas(BAS_SLOTS, MAXBAS), coff, cnbas
   integer    :: atm(0:ATM_SLOTS*NATM-1)
   integer,  allocatable :: bas(:)
   real(dp) :: env(0:19999), worst
   integer  :: which, nbas, ncmp, nbad

   ncmp = 0; nbad = 0; worst = 0.0_dp
   do which = 1, n_reference_basis
      catm = 0; cbas = 0; env = 0.0_dp
      coff = PTR_ENV_START
      call setup_c2h6_geometry(catm, env, coff)
      call setup_reference_basis(which, cbas, env, cnbas, coff)
      nbas = cnbas
      allocate(bas(0:BAS_SLOTS*nbas-1))
      atm = int(reshape(catm, [ATM_SLOTS*NATM]))
      bas = int(reshape(cbas(:, 1:nbas), [BAS_SLOTS*nbas]))
      env(PTR_COMMON_ORIG:PTR_COMMON_ORIG+2) = [0.7_dp, -0.4_dp, 1.1_dp]
      call sweep(max(1, nbas/12), .true.)
      call sweep(max(1, nbas/12), .false.)
      deallocate(bas)
      print '(2X,2A,I0,A,ES9.2)', trim(reference_basis_name(which)), " values so far ", ncmp, "  worst ", worst
   end do
   print '(2X,A,I0)', "over tolerance ", nbad
   if (nbad > 0 .or. ncmp == 0) stop 1
   print '(A)', "  RESULT: PASS"

contains

   subroutine sweep(stride, spherical)
      integer, intent(in) :: stride
      logical, intent(in) :: spherical
      real(dp), allocatable :: gradients(:,:,:), moved(:,:,:), ref(:,:)
      real(dp) :: scal, err, place
      integer  :: i, j, n, dims(0:3), xyz, at, m
      integer, parameter :: MOVES(4) = [-2, -1, 1, 2]

      do j = 0, nbas - 1, stride
      do i = 0, nbas - 1, stride
         if (bas(ATOM_OF + BAS_SLOTS*i) == bas(ATOM_OF + BAS_SLOTS*j)) cycle
         dims = 1
         if (spherical) then
            dims(0:1) = [cint_cgto_spheric(i, bas), cint_cgto_spheric(j, bas)]
         else
            dims(0:1) = [cint_cgto_cart(i, bas), cint_cgto_cart(j, bas)]
         end if
         n = product(dims)
         allocate(gradients(n, 3, 27), moved(n, 27, 4))
         gradients = 0.0_dp
         call block_of(.true., spherical, dims, i, j, size(gradients), gradients)
         at = atm(PTR_COORD + ATM_SLOTS*bas(ATOM_OF + BAS_SLOTS*j))
         scal = max(1.0_dp, maxval(abs(gradients)))
         do xyz = 1, 3
            place = env(at + xyz - 1)
            moved = 0.0_dp
            do m = 1, 4
               env(at + xyz - 1) = place + MOVES(m)*STEP
               call block_of(.false., spherical, dims, i, j, 27*n, moved(:, :, m))
            end do
            env(at + xyz - 1) = place
            ref = -(8.0_dp*(moved(:, :, 3) - moved(:, :, 2)) - (moved(:, :, 4) - moved(:, :, 1)))/(12.0_dp*STEP)
            err = maxval(abs(ref - gradients(:, xyz, :)))/scal
            ncmp = ncmp + size(ref)
            worst = max(worst, err)
            if (.not. err <= TOL) nbad = nbad + 1
         end do
         deallocate(gradients, moved)
      end do
      end do
   end subroutine sweep

   subroutine block_of(with_gradient, spherical, dims, i, j, length, out)
      logical, intent(in) :: with_gradient, spherical
      integer, intent(in) :: dims(0:3), i, j, length
      real(dp), intent(inout) :: out(length)
      type(cint_ws) :: ws
      logical :: hv

      if (with_gradient .and. spherical) then
         hv = int1e_irrrp_sph(out, dims, [i, j], atm, NATM, bas, nbas, env, ws)
      else if (with_gradient) then
         hv = int1e_irrrp_cart(out, dims, [i, j], atm, NATM, bas, nbas, env, ws)
      else if (spherical) then
         hv = int1e_rrr_sph(out, dims, [i, j], atm, NATM, bas, nbas, env, ws)
      else
         hv = int1e_rrr_cart(out, dims, [i, j], atm, NATM, bas, nbas, env, ws)
      end if
   end subroutine block_of

end program irrrp_check
