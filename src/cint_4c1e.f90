!
! Four-centre one-electron integrals: the overlap of four Gaussians at one
! point, and its derivative on the first centre.
!
! The shells, layout, normalisation and sign are int2e's and int2e_ip1's, with
! delta(r1-r2) in place of 1/r12.  Swapping any two of the four shells only
! transposes the block, so int4c1e_ip1 also gives the derivatives on the other
! centres.  PTR_RANGE_OMEGA is ignored.  An optimizer built for int2e does not
! fit (cint_opt_usable refuses it) and there is none for this family.
!
module cint_4c1e
   use cint_const,     only: dp
   use cint_envs
   use cint_workspace, only: cint_ws
   use cint_g4c1e,     only: cint_init_int4c1e_envvars
   use cint_2e,        only: cint_2e_drv, cint_gout2e
   use cint_gen_grad2, only: CINTgout2e_int2e_ip1
   implicit none
   private

   public :: int4c1e_cart, int4c1e_sph
   public :: int4c1e_ip1_cart, int4c1e_ip1_sph

contains

   function int4c1e_cart(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      type(cint_env_vars) :: envs
      integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]

      call cint_init_int4c1e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)
      envs%f_gout => cint_gout2e
      has_value = cint_2e_drv(out, dims, envs, ws, C2S_CART_2E1)
   end function int4c1e_cart

   function int4c1e_sph(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      type(cint_env_vars) :: envs
      integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]

      call cint_init_int4c1e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)
      envs%f_gout => cint_gout2e
      has_value = cint_2e_drv(out, dims, envs, ws, C2S_SPH_2E1)
   end function int4c1e_sph

   function int4c1e_ip1_cart(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      type(cint_env_vars) :: envs
      integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]

      call cint_init_int4c1e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)
      envs%f_gout => CINTgout2e_int2e_ip1
      has_value = cint_2e_drv(out, dims, envs, ws, C2S_CART_2E1)
   end function int4c1e_ip1_cart

   function int4c1e_ip1_sph(out, dims, shls, atm, natm, bas, nbas, env, ws) result(has_value)
      real(dp), intent(inout) :: out(0:)
      integer,  intent(in)    :: dims(0:), shls(0:), natm, nbas
      integer,  target        :: atm(0:), bas(0:)
      real(dp), target        :: env(0:)
      type(cint_ws), intent(inout) :: ws
      logical :: has_value
      type(cint_env_vars) :: envs
      integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]

      call cint_init_int4c1e_envvars(envs, ng, shls, atm, natm, bas, nbas, env)
      envs%f_gout => CINTgout2e_int2e_ip1
      has_value = cint_2e_drv(out, dims, envs, ws, C2S_SPH_2E1)
   end function int4c1e_ip1_sph

end module cint_4c1e
