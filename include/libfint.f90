!
! libcint_fortran, backed by the Fortran port instead of the C library.
!
! Same module name and the same interfaces as include/libcint_fortran.f90, so
! a caller switches backends by choosing which of the two files to compile --
! WITH_FORTRAN_BACKEND in the top-level CMakeLists -- and changes no source.
! That is the point of the exercise: metalquicha says `use libcint_fortran`
! and never finds out which one it got.
!
! The constants come from libcint_interface, which is nothing but interface
! blocks and parameters: compiling and linking against it needs no C object.
! Taking the numbers from there rather than retyping them is what keeps the
! two backends' slot conventions identical by construction -- the 1-based slot
! names here are NOT the 0-based ones the port uses internally, and confusing
! the two has already cost this port one debugging session.
!
! NOTHING IS COPIED PER SHELL QUARTET.  The public interfaces take atm and bas
! as (SLOTS, *) tables, and the port wants flat 0-based arrays.  Fortran's
! column-major order means those are the same bytes, so the private helpers
! below declare rank-1 explicit-shape dummies and let sequence association do
! the reinterpretation.  Building a flat copy instead would reintroduce
! exactly the per-call cost the port was just measured free of.
!
! The optimizer is real here.  libcint's API hands back an opaque pointer and
! lets the caller free it when they choose, so the optimizers live in a fixed
! pool and the handle is a c_loc into it.  Underneath, the port carries the
! optimizer on the workspace rather than as an argument to every entry point,
! and this module is where the two conventions meet: ws_bind_opt points the
! workspace at the caller's optimizer for the duration of one call, and a
! null or absent handle means no optimizer -- which is exactly what a NULL
! CINTOpt means to libcint.
!
! An optimizer built for one integral must not be used for another.  The C
! does not check; the port does, comparing the ng and the arity it was built
! with, and falls back to computing rather than reading the wrong index map.
!
module libcint_fortran
    use iso_c_binding, only: c_int, c_double, c_double_complex, c_ptr, c_null_ptr, c_loc, c_f_pointer, c_associated
    use iso_fortran_env, only: real64, int32, int64
    use libcint_interface, only: ATM_SLOTS, BAS_SLOTS, CHARGE_OF, PTR_COORD, &
                                 NUC_MOD_OF, PTR_ZETA, ATOM_OF, ANG_OF, &
                                 NPRIM_OF, NCTR_OF, KAPPA_OF, PTR_EXP, PTR_COEFF, &
                                 PTR_EXPCUTOFF, PTR_COMMON_ORIG, PTR_RINV_ORIG, &
                                 PTR_RINV_ZETA, PTR_RANGE_OMEGA, PTR_ENV_START
    use cint_const,     only: port_dp => dp
    use cint_workspace, only: cint_ws
    use cint_rotaxis_2e, only: int2e_rotaxis_cart, int2e_rotaxis_sph, rotaxis_supported
    use cint_hgp_2e,     only: int2e_hgp_cart, int2e_hgp_sph, hgp_supported, &
                               cint_pairs_t, cint_pairs_init, cint_pairs_free, int2e_hgp_pairs
    use cint_rotaxis_grad_2e, only: int2e_ip1_rotaxis_cart, int2e_ip1_rotaxis_sph, &
                                    rotaxis_grad_supported
    use cint_hgp_grad_2e, only: int2e_ip1_hgp_cart, int2e_ip1_hgp_sph, hgp_grad_supported
    use cint_grad4_2e, only: int2e_grad4_cart, int2e_grad4_sph, grad4_supported, &
                             grad4_pairs_t, grad4_pairs_init, grad4_pairs_free, int2e_grad4_pairs
    use cint_envs,      only: cint_opt_t, PTR_GRIDS
    use cint_opt,       only: cint_del_optimizer
    use cint_g1e,       only: cint_all_1e_optimizer
    use cint_g2e,       only: cint_all_2e_optimizer, cint_all_3c2e_optimizer, &
                              cint_all_2c2e_optimizer
    ! The derivative and spinor families the port now has.  They were stubbed
    ! here while they were D9/D10 work; the stubs are gone.
    use cint_gen_grad1,   only: int1e_ipnuc_cart, int1e_ipnuc_sph, &
                                int1e_iprinv_cart, int1e_iprinv_sph
    use cint_gen_grad2,   only: int2e_ip1_cart, int2e_ip1_sph
    use cint_4c1e,        only: int4c1e_cart, int4c1e_sph, int4c1e_ip1_cart, int4c1e_ip1_sph
    use cint_1e_points,   only: int1e_points_cart, int1e_points_sph, int1e_points_pot_cart, int1e_points_pot_sph, &
                                int1e_points_grad_cart, int1e_points_grad_sph, libcint_1e_points_ncomp => points_ncomp
    use cint_1e_moments,  only: int1e_moments_cart, int1e_moments_sph, libcint_solid_harmonics => solid_harmonics
    use cint_1e_quad,     only: int1e_ovlp_quad_cart, int1e_ovlp_quad_sph, int1e_kin_quad_cart, int1e_kin_quad_sph
    use cint_quad,        only: libcint_quad => quad
    ! The scalar ECP integrals. libcint has no ECP code at all, so the C-backed
    ! twin of this module cannot offer these and a caller that wants them has
    ! to be built against this backend -- which is what `ECP_AVAILABLE` on the
    ! metalquicha side is for. Reached here rather than through a hand-written
    ! `bind(C)` interface so that the caller needs no C marshalling of its own.
    use cint_ecp_drv,     only: ecp_scalar_cart, ecp_scalar_sph
    use cint_ecp_deriv,   only: ecp_deriv1, ecp_deriv2
    use cint_ecp_mol,     only: ecp_mol_t, ecp_mol_init, ecp_mol_matrix, ecp_mol_gradient, &
                                ecp_mol_hessian, ecp_mol_deriv_matrices, ecp_mol_atom_parts, &
                                ecp_mol_row_derivatives
    use cint_ecp_num,     only: AS_ECPBAS_OFFSET, AS_NECPBAS, AS_RINV_ORIG_ATOM
    use cint_gen_int3c2e, only: int3c2e_ip1_cart, int3c2e_ip1_sph, &
                                int3c2e_ip2_cart, int3c2e_ip2_sph, &
                                int2c2e_ip1_cart, int2c2e_ip1_sph, &
                                int3c2e_ipip1_cart, int3c2e_ipip1_sph, &
                                int3c2e_ipvip1_cart, int3c2e_ipvip1_sph, &
                                int3c2e_ip1ip2_cart, int3c2e_ip1ip2_sph, &
                                int3c2e_ipip2_cart, int3c2e_ipip2_sph, &
                                int2c2e_ipip1_cart, int2c2e_ipip1_sph, &
                                int2c2e_ip1ip2_cart, int2c2e_ip1ip2_sph
    use cint_gen_intor3,  only: int1e_spnucsp_spinor
    use cint_gen_intor4,  only: int2e_spsp1_spinor
    use cint_bas,       only: KAPPA_SP_SHELL, &
                              cint_cgto_cart, cint_cgto_spheric, cint_cgto_spinor, &
                              cint_tot_cgto_cart, cint_tot_cgto_spheric, &
                              cint_tot_pgto_spheric, cint_gto_norm
    use cint_1e,        only: int1e_nuc_cart, int1e_nuc_sph, &
                              int1e_ovlp_cart, int1e_ovlp_sph
    use cint_gen_intor1, only: int1e_kin_cart, int1e_kin_sph
    ! The multipoles, their nuclear derivative, the field and field gradient of
    ! a point charge, and the second derivatives a Hessian needs.  Every one of
    ! them was already in the port and already behind a C entry point in
    ! cint_c_abi; what a Fortran caller lacked was a way in that is not a
    ! hand-written bind(C) interface and c_loc at every call.
    use cint_gen_intor1, only: int1e_r_cart, int1e_r_sph, int1e_rr_cart, int1e_rr_sph, &
                               int1e_rrr_cart, int1e_rrr_sph, int1e_irp_cart, &
                               int1e_irp_sph, int1e_drinv_cart, int1e_drinv_sph
    ! The integrals a nuclear magnetic shielding over gauge-including orbitals
    ! is built from: the overlap, kinetic, nuclear-attraction and two-electron
    ! integrals differentiated through the London phase, and the diamagnetic
    ! and paramagnetic nuclear-moment operators.  Generated with everything
    ! else and, until now, reachable only by using the generated module
    ! directly, workspace and all.
    use cint_gen_intor1, only: int1e_igovlp_cart, int1e_igovlp_sph, &
                               int1e_igkin_cart, int1e_igkin_sph, &
                               int1e_ignuc_cart, int1e_ignuc_sph, &
                               int1e_giao_irjxp_cart, int1e_giao_irjxp_sph, &
                               int1e_giao_a11part_cart, int1e_giao_a11part_sph, &
                               int1e_a01gp_cart, int1e_a01gp_sph, &
                               int1e_prinvxp_cart, int1e_prinvxp_sph
    use cint_gen_intor2, only: int2e_ig1_cart, int2e_ig1_sph
    ! The relativistic one- and two-electron operators: p.Vp, from which the
    ! one-electron X2C Hamiltonian is built, and p x Vp with its two-electron
    ! counterpart, the Breit-Pauli spin-orbit operator.  Generated with
    ! everything else and reachable only through the generated modules until
    ! now.
    use cint_gen_intor1, only: int1e_pnucp_cart, int1e_pnucp_sph, &
                               int1e_pnucxp_cart, int1e_pnucxp_sph
    use cint_gen_intor2, only: int2e_p1vxp1_cart, int2e_p1vxp1_sph
    ! Their first derivatives, for the X2C gradient: (nabla i|p.Vp|j) over
    ! every nucleus, and (nabla i|p.(1/r_C)p|j) about the origin in
    ! env(PTR_RINV_ORIG), from which the derivative of one nucleus's term is
    ! built as iprinv is for nuc.
    use cint_gen_grad1,  only: int1e_ippnucp_cart, int1e_ippnucp_sph, &
                               int1e_ipprinvp_cart, int1e_ipprinvp_sph
    use cint_gen_hess,   only: int1e_ipipovlp_cart, int1e_ipipovlp_sph, &
                               int1e_ipovlpip_cart, int1e_ipovlpip_sph, &
                               int1e_ipipkin_cart, int1e_ipipkin_sph, &
                               int1e_ipkinip_cart, int1e_ipkinip_sph, &
                               int1e_ipipnuc_cart, int1e_ipipnuc_sph, &
                               int1e_ipnucip_cart, int1e_ipnucip_sph, &
                               int1e_ipiprinv_cart, int1e_ipiprinv_sph, &
                               int1e_iprinvip_cart, int1e_iprinvip_sph, &
                               int2e_ipip1_cart, int2e_ipip1_sph, int2e_ipvip1_cart, &
                               int2e_ipvip1_sph, int2e_ip1ip2_cart, int2e_ip1ip2_sph
    ! The third derivatives about the origin in env(PTR_RINV_ORIG) that a
    ! gradient of a point quadrupole's potential needs.
    use cint_gen_deriv3, only: int1e_ipipiprinv_cart, int1e_ipipiprinv_sph, &
                               int1e_ipiprinvip_cart, int1e_ipiprinvip_sph
    use cint_1e_grids,   only: int1e_grids_cart, int1e_grids_sph
    ! the ip-derivatives live with the other gradients, in grad1.c's module
    use cint_gen_grad1,  only: int1e_ipovlp_cart, int1e_ipovlp_sph, &
                               int1e_ipkin_cart,  int1e_ipkin_sph
    use cint_2e,        only: int2e_cart, int2e_sph
    use cint_3c2e,      only: int3c2e_cart, int3c2e_sph, int2c2e_cart, int2c2e_sph
    implicit none
    private

    public :: dp, ip, zp

    public :: LIBCINT_ATM_SLOTS, LIBCINT_BAS_SLOTS
    public :: LIBCINT_CHARGE_OF, LIBCINT_PTR_COORD, LIBCINT_NUC_MOD_OF, LIBCINT_PTR_ZETA
    public :: LIBCINT_ATOM_OF, LIBCINT_ANG_OF, LIBCINT_NPRIM_OF, LIBCINT_NCTR_OF
    public :: LIBCINT_KAPPA_OF, LIBCINT_PTR_EXP, LIBCINT_PTR_COEFF
    public :: LIBCINT_PTR_EXPCUTOFF, LIBCINT_PTR_COMMON_ORIG, LIBCINT_PTR_RINV_ORIG
    public :: LIBCINT_AS_RINV_ORIG_ATOM, LIBCINT_AS_ECPBAS_OFFSET, LIBCINT_AS_NECPBAS
    public :: LIBCINT_PTR_RINV_ZETA, LIBCINT_PTR_RANGE_OMEGA, LIBCINT_PTR_ENV_START
    public :: LIBCINT_PTR_GRIDS

    public :: libcint_cgto_cart, libcint_cgto_sph, libcint_cgto_spinor
    public :: libcint_tot_cgto_sph, libcint_tot_cgto_cart, libcint_tot_pgto_sph
    public :: libcint_gto_norm

    public :: libcint_1e_ovlp_cart, libcint_1e_kin_cart, libcint_1e_nuc_cart
    public :: libcint_1e_ipovlp_cart
    public :: libcint_ecp_cart, libcint_ecp_sph
    public :: libcint_ecp_ipnuc_cart, libcint_ecp_ipnuc_sph
    public :: libcint_ecp_iprinv_cart, libcint_ecp_iprinv_sph
    public :: libcint_ecp_ipipnuc_cart, libcint_ecp_ipipnuc_sph
    public :: libcint_ecp_ipnucip_cart, libcint_ecp_ipnucip_sph
    public :: libcint_ecp_ipiprinv_cart, libcint_ecp_ipiprinv_sph
    public :: libcint_ecp_iprinvip_cart, libcint_ecp_iprinvip_sph
    public :: libcint_ecp_mol_t, libcint_ecp_mol_init, libcint_ecp_mol_parts, libcint_ecp_mol_matrix
    public :: libcint_ecp_mol_gradient, libcint_ecp_mol_hessian, libcint_ecp_mol_deriv_matrices
    public :: libcint_ecp_mol_atom_parts, libcint_ecp_mol_row_derivatives
    public :: libcint_1e_ovlp_sph, libcint_1e_kin_sph, libcint_1e_nuc_sph
    public :: libcint_1e_ipovlp_sph
    public :: libcint_1e_ipkin_cart, libcint_1e_ipnuc_cart, libcint_1e_iprinv_cart
    public :: libcint_1e_ipkin_sph, libcint_1e_ipnuc_sph, libcint_1e_iprinv_sph
    public :: libcint_1e_spnucsp
    ! multipoles, point-charge field, and the second derivatives
    public :: libcint_1e_r_cart, libcint_1e_r_sph
    public :: libcint_1e_rr_cart, libcint_1e_rr_sph
    public :: libcint_1e_rrr_cart, libcint_1e_rrr_sph
    public :: libcint_1e_irp_cart, libcint_1e_irp_sph
    public :: libcint_1e_drinv_cart, libcint_1e_drinv_sph
    ! magnetic: gauge-including (London) orbitals and nuclear moments
    public :: libcint_1e_igovlp_cart, libcint_1e_igovlp_sph
    public :: libcint_1e_igkin_cart, libcint_1e_igkin_sph
    public :: libcint_1e_ignuc_cart, libcint_1e_ignuc_sph
    public :: libcint_1e_giao_irjxp_cart, libcint_1e_giao_irjxp_sph
    public :: libcint_1e_giao_a11part_cart, libcint_1e_giao_a11part_sph
    public :: libcint_1e_a01gp_cart, libcint_1e_a01gp_sph
    public :: libcint_1e_prinvxp_cart, libcint_1e_prinvxp_sph
    public :: libcint_2e_ig1_cart, libcint_2e_ig1_sph
    ! relativistic: X2C and the spin-orbit operator
    public :: libcint_1e_pnucp_cart, libcint_1e_pnucp_sph
    public :: libcint_1e_pnucxp_cart, libcint_1e_pnucxp_sph
    public :: libcint_1e_ippnucp_cart, libcint_1e_ippnucp_sph
    public :: libcint_1e_ipprinvp_cart, libcint_1e_ipprinvp_sph
    public :: libcint_2e_p1vxp1_cart, libcint_2e_p1vxp1_sph
    public :: libcint_1e_ipipovlp_cart, libcint_1e_ipipovlp_sph
    public :: libcint_1e_ipovlpip_cart, libcint_1e_ipovlpip_sph
    public :: libcint_1e_ipipkin_cart, libcint_1e_ipipkin_sph
    public :: libcint_1e_ipkinip_cart, libcint_1e_ipkinip_sph
    public :: libcint_1e_ipipnuc_cart, libcint_1e_ipipnuc_sph
    public :: libcint_1e_ipnucip_cart, libcint_1e_ipnucip_sph
    public :: libcint_1e_ipiprinv_cart, libcint_1e_ipiprinv_sph
    public :: libcint_1e_iprinvip_cart, libcint_1e_iprinvip_sph
    public :: libcint_1e_ipipiprinv_cart, libcint_1e_ipipiprinv_sph
    public :: libcint_1e_ipiprinvip_cart, libcint_1e_ipiprinvip_sph
    public :: libcint_1e_grids_cart, libcint_1e_grids_sph
    public :: libcint_2e_ipip1_cart, libcint_2e_ipip1_sph
    public :: libcint_2e_ipvip1_cart, libcint_2e_ipvip1_sph
    public :: libcint_2e_ip1ip2_cart, libcint_2e_ip1ip2_sph

    public :: libcint_2e_cart, libcint_2e_sph
    public :: libcint_4c1e_cart, libcint_4c1e_sph
    public :: libcint_4c1e_ip1_cart, libcint_4c1e_ip1_sph
    public :: libcint_1e_points_cart, libcint_1e_points_sph, libcint_1e_points_ncomp
    public :: libcint_1e_points_pot_cart, libcint_1e_points_pot_sph
    public :: libcint_1e_points_grad_cart, libcint_1e_points_grad_sph
    public :: libcint_1e_moments_cart, libcint_1e_moments_sph, libcint_solid_harmonics
    public :: libcint_quad, libcint_1e_ovlp_quad_cart, libcint_1e_ovlp_quad_sph
    public :: libcint_1e_kin_quad_cart, libcint_1e_kin_quad_sph
    public :: libcint_2e_rotaxis_cart, libcint_2e_rotaxis_sph, libcint_rotaxis_supported
    public :: libcint_2e_hgp_cart, libcint_2e_hgp_sph, libcint_hgp_supported
    public :: libcint_pairs_t, libcint_pairs_init, libcint_pairs_free
    public :: libcint_2e_hgp_pairs_cart, libcint_2e_hgp_pairs_sph
    public :: libcint_2e_ip1_rotaxis_cart, libcint_2e_ip1_rotaxis_sph
    public :: libcint_rotaxis_grad_supported
    public :: libcint_2e_ip1_hgp_cart, libcint_2e_ip1_hgp_sph, libcint_hgp_grad_supported
    public :: libcint_2e_grad4_cart, libcint_2e_grad4_sph, libcint_grad4_supported
    public :: libcint_grad4_pairs_t, libcint_grad4_pairs_init, libcint_grad4_pairs_free
    public :: libcint_3c2e_sph, libcint_2c2e_sph
    public :: libcint_3c2e_cart, libcint_2c2e_cart
    public :: libcint_2e_ip1_cart, libcint_2e_ip1_sph
    public :: libcint_3c2e_ip1_cart, libcint_3c2e_ip1_sph
    public :: libcint_3c2e_ip2_cart, libcint_3c2e_ip2_sph
    public :: libcint_2c2e_ip1_cart, libcint_2c2e_ip1_sph
    public :: libcint_3c2e_ipip1_cart, libcint_3c2e_ipip1_sph
    public :: libcint_3c2e_ipvip1_cart, libcint_3c2e_ipvip1_sph
    public :: libcint_3c2e_ip1ip2_cart, libcint_3c2e_ip1ip2_sph
    public :: libcint_3c2e_ipip2_cart, libcint_3c2e_ipip2_sph
    public :: libcint_2c2e_ipip1_cart, libcint_2c2e_ipip1_sph
    public :: libcint_2c2e_ip1ip2_cart, libcint_2c2e_ip1ip2_sph
    public :: libcint_2e_spsp1

    public :: libcint_2e_cart_optimizer, libcint_2e_sph_optimizer
    public :: libcint_3c2e_cart_optimizer, libcint_3c2e_sph_optimizer
    public :: libcint_2c2e_cart_optimizer, libcint_2c2e_sph_optimizer
    public :: libcint_2e_ip1_cart_optimizer, libcint_2e_ip1_sph_optimizer
    public :: libcint_del_optimizer
    public :: libcint_3c2e_ip1_cart_optimizer, libcint_3c2e_ip1_sph_optimizer
    public :: libcint_3c2e_ip2_cart_optimizer, libcint_3c2e_ip2_sph_optimizer
    public :: libcint_2c2e_ip1_cart_optimizer, libcint_2c2e_ip1_sph_optimizer
    public :: libcint_2e_spsp1_optimizer

    integer, parameter :: dp = c_double
    integer, parameter :: ip = c_int
    integer, parameter :: zp = c_double_complex

    integer, parameter :: libcint_real64_is_c_double = 1 / merge(1, 0, real64 == c_double)
    integer, parameter :: libcint_int32_is_c_int     = 1 / merge(1, 0, int32  == c_int)
    ! and the port's own kinds had better be the same ones, since the helpers
    ! below hand it these arrays without conversion
    integer, parameter :: libcint_port_dp_is_c_double = 1 / merge(1, 0, port_dp == c_double)
    integer, parameter :: libcint_port_int_is_c_int   = 1 / merge(1, 0, kind(1) == c_int)

    integer(c_int), parameter :: LIBCINT_ATM_SLOTS = ATM_SLOTS
    integer(c_int), parameter :: LIBCINT_BAS_SLOTS = BAS_SLOTS
    integer(c_int), parameter :: LIBCINT_CHARGE_OF = CHARGE_OF
    integer(c_int), parameter :: LIBCINT_PTR_COORD = PTR_COORD
    integer(c_int), parameter :: LIBCINT_NUC_MOD_OF = NUC_MOD_OF
    integer(c_int), parameter :: LIBCINT_PTR_ZETA = PTR_ZETA
    integer(c_int), parameter :: LIBCINT_ATOM_OF = ATOM_OF
    integer(c_int), parameter :: LIBCINT_ANG_OF = ANG_OF
    integer(c_int), parameter :: LIBCINT_NPRIM_OF = NPRIM_OF
    integer(c_int), parameter :: LIBCINT_NCTR_OF = NCTR_OF
    integer(c_int), parameter :: LIBCINT_KAPPA_OF = KAPPA_OF
    integer(c_int), parameter :: LIBCINT_PTR_EXP = PTR_EXP
    integer(c_int), parameter :: LIBCINT_PTR_COEFF = PTR_COEFF
    integer(c_int), parameter :: LIBCINT_PTR_EXPCUTOFF = PTR_EXPCUTOFF
    integer(c_int), parameter :: LIBCINT_PTR_COMMON_ORIG = PTR_COMMON_ORIG
    integer(c_int), parameter :: LIBCINT_PTR_RINV_ORIG = PTR_RINV_ORIG
    integer(c_int), parameter :: LIBCINT_PTR_RINV_ZETA = PTR_RINV_ZETA
    ! The three env slots the ECP integrals read, zero-based like the rest:
    ! the atom a one-atom integral (libcint_ecp_iprinv_*) refers to, itself
    ! zero-based; the first ECP row of `bas`; and how many rows there are.
    integer(c_int), parameter :: LIBCINT_AS_RINV_ORIG_ATOM = AS_RINV_ORIG_ATOM
    integer(c_int), parameter :: LIBCINT_AS_ECPBAS_OFFSET = AS_ECPBAS_OFFSET
    integer(c_int), parameter :: LIBCINT_AS_NECPBAS = AS_NECPBAS
    integer(c_int), parameter :: LIBCINT_PTR_RANGE_OMEGA = PTR_RANGE_OMEGA
    integer(c_int), parameter :: LIBCINT_PTR_ENV_START = PTR_ENV_START
    ! Where libcint_1e_grids finds its points: env(LIBCINT_PTR_GRIDS + 1) holds
    ! the 0-based env offset of the first one.  A 0-based offset like the
    ! other PTR_ slots, and taken from the port so it cannot drift from it.
    integer(c_int), parameter :: LIBCINT_PTR_GRIDS = PTR_GRIDS

    ! Which integral a dispatcher should evaluate.
    integer, parameter :: K_OVLP = 1, K_KIN = 2, K_NUC = 3, K_IPOVLP = 4, K_IPKIN = 5
    integer, parameter :: K_R = 6, K_RR = 7, K_RRR = 8, K_IRP = 9
    integer, parameter :: K_DRINV = 10, K_IPIPOVLP = 11, K_IPOVLPIP = 12
    integer, parameter :: K_IPIPKIN = 13, K_IPKINIP = 14, K_IPIPNUC = 15
    integer, parameter :: K_IPNUCIP = 16, K_IPIPRINV = 17, K_IPRINVIP = 18
    integer, parameter :: K_IGOVLP = 19, K_IGKIN = 20, K_IGNUC = 21, K_GIAO_IRJXP = 22
    integer, parameter :: K_GIAO_A11PART = 23, K_A01GP = 24, K_PRINVXP = 25
    integer, parameter :: K_PNUCP = 26, K_PNUCXP = 27, K_IPPNUCP = 28, K_IPPRINVP = 29
    integer, parameter :: K_IPIPIPRINV = 30, K_IPIPRINVIP = 31
    ! Components per shell pair, indexed by the code above: the Cartesian tensor
    ! in full, so 9 for rr and 27 for rrr rather than the 6 and 10 unique ones.
    ! The magnetic ones: three for a derivative with respect to the field or
    ! a cross product, nine for the field-by-moment tensors, row-major.
    ! The relativistic ones: one for the scalar p.Vp, three for p x Vp and
    ! for each of the two derivatives of p.Vp.
    ! The third derivatives: 27, the last nabla fastest.
    integer, parameter :: NCOMP_1E(31) = [1, 1, 1, 3, 3, 3, 9, 27, 9, 3, 9, 9, 9, 9, 9, 9, 9, 9, &
                                          3, 3, 3, 3, 9, 9, 3, 1, 3, 3, 3, 27, 27]
    integer, parameter :: K2_IPIP1 = 1, K2_IPVIP1 = 2, K2_IP1IP2 = 3
    integer, parameter :: K3_IPIP1 = 1, K3_IPVIP1 = 2, K3_IP1IP2 = 3, K3_IPIP2 = 4
    integer, parameter :: K2C_IPIP1 = 5, K2C_IP1IP2 = 6
    integer, parameter :: POINTS_MATRIX = 1, POINTS_POT = 2, POINTS_GRAD = 3

    ! What the HGP path needs of every shell pair, computed once instead of in
    ! every quartet.  Read-only once made, so threads share it.
    type :: libcint_pairs_t
        private
        type(cint_pairs_t) :: table
    end type libcint_pairs_t

    ! The same for libcint_2e_grad4_*.
    type :: libcint_grad4_pairs_t
        private
        type(grad4_pairs_t) :: table
    end type libcint_grad4_pairs_t

    ! The shells and core potentials of a molecule, for libcint_ecp_mol_*.
    type :: libcint_ecp_mol_t
        private
        type(ecp_mol_t) :: table
    end type libcint_ecp_mol_t

    ! Scratch, reused across calls.  One per thread: metalquicha runs OpenMP
    ! over shell pairs, and a shared workspace would have two threads bump-
    ! allocating from one buffer.  With OpenMP off the directive is a comment
    ! and this is an ordinary saved variable, which is right for one thread.
    type(cint_ws), save :: ws
    !$omp threadprivate(ws)

    ! The optimizers the caller has built.  libcint's API hands back an opaque
    ! pointer and lets the caller decide when to release it, so these have to
    ! outlive the call that makes them; a fixed pool with c_loc handles is the
    ! smallest thing that does.
    !
    ! Shared, not threadprivate, unlike the workspace.  An optimizer is
    ! written once and only read afterwards, and the usual shape of a caller
    ! is to build it before a parallel region and use it inside -- which a
    ! threadprivate copy would break, because the thread that built it is not
    ! the one that reads it.
    integer, parameter :: LIBCINT_MAX_OPT = 64
    type(cint_opt_t), target, save :: opt_pool(LIBCINT_MAX_OPT)
    logical, save :: opt_taken(LIBCINT_MAX_OPT) = .false.

contains

    ! ========================================================================
    ! Bookkeeping.  Each public entry hands its (SLOTS, *) table to a helper
    ! whose dummy is the flat rank-1 equivalent, sized from the count it also
    ! receives; the association is the standard's sequence rule, not a copy.
    ! ========================================================================

    function libcint_cgto_cart(bas_id, bas) result(dim)
        integer(ip), intent(in) :: bas_id
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip) :: dim
        dim = cgto_cart_(bas_id, bas)
    end function libcint_cgto_cart

    function cgto_cart_(bas_id, bas) result(dim)
        integer(ip), intent(in) :: bas_id
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*(bas_id+1_ip) - 1)
        integer(ip) :: dim
        dim = cint_cgto_cart(bas_id, bas)
    end function cgto_cart_

    function libcint_cgto_sph(bas_id, bas) result(dim)
        integer(ip), intent(in) :: bas_id
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip) :: dim
        dim = cgto_sph_(bas_id, bas)
    end function libcint_cgto_sph

    function cgto_sph_(bas_id, bas) result(dim)
        integer(ip), intent(in) :: bas_id
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*(bas_id+1_ip) - 1)
        integer(ip) :: dim
        dim = cint_cgto_spheric(bas_id, bas)
    end function cgto_sph_

    function libcint_cgto_spinor(bas_id, bas) result(dim)
        integer(ip), intent(in) :: bas_id
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip) :: dim
        dim = cgto_spinor_(bas_id, bas)
    end function libcint_cgto_spinor

    function cgto_spinor_(bas_id, bas) result(dim)
        integer(ip), intent(in) :: bas_id
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*(bas_id+1_ip) - 1)
        integer(ip) :: dim
        dim = cint_cgto_spinor(bas_id, bas)
    end function cgto_spinor_

    function libcint_tot_cgto_sph(bas, nbas) result(ntot)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        integer(ip) :: ntot
        ntot = tot_cgto_sph_(bas, nbas)
    end function libcint_tot_cgto_sph

    function tot_cgto_sph_(bas, nbas) result(ntot)
        integer(ip), intent(in) :: nbas
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip) :: ntot
        ntot = cint_tot_cgto_spheric(bas, nbas)
    end function tot_cgto_sph_

    function libcint_tot_cgto_cart(bas, nbas) result(ntot)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        integer(ip) :: ntot
        ntot = tot_cgto_cart_(bas, nbas)
    end function libcint_tot_cgto_cart

    function tot_cgto_cart_(bas, nbas) result(ntot)
        integer(ip), intent(in) :: nbas
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip) :: ntot
        ntot = cint_tot_cgto_cart(bas, nbas)
    end function tot_cgto_cart_

    function libcint_tot_pgto_sph(bas, nbas) result(ntot)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        integer(ip) :: ntot
        ntot = tot_pgto_sph_(bas, nbas)
    end function libcint_tot_pgto_sph

    function tot_pgto_sph_(bas, nbas) result(ntot)
        integer(ip), intent(in) :: nbas
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip) :: ntot
        ntot = cint_tot_pgto_spheric(bas, nbas)
    end function tot_pgto_sph_

    function libcint_gto_norm(n, alpha) result(norm)
        integer(ip), intent(in) :: n
        real(dp), intent(in) :: alpha
        real(dp) :: norm
        norm = cint_gto_norm(n, alpha)
    end function libcint_gto_norm

    ! ========================================================================
    ! How much of env the port can reach.
    !
    ! The port holds env by reference, so it needs an extent -- and an
    ! assumed-size dummy has none.  Rather than guess, bound it: the only
    ! offsets read are the fixed header slots, the exponent and coefficient
    ! blocks of the shells named in shls, and the coordinate and
    ! nuclear-model slots of every atom, which int1e_nuc walks in full.
    ! nbas does not enter, so this stays cheap inside the quartet loop.
    ! ========================================================================
    ! The width of a shell's coefficient block in columns.  NCTR_OF for a
    ! plain shell; TWICE that for an L shell, whose block is the s columns
    ! followed by the p columns (see KAPPA_SP_SHELL in cint_bas).  Every
    ! reader of the block -- the optimizer's coefficient bound, the
    ! contraction, the pair screening -- takes the doubled width, so the
    ! env extent handed to them has to as well.  It did not, and the read
    ! past the slice landed on the caller's own p coefficients: right
    ! answers, undefined behaviour, and a bounds-checked ifx build stopped
    ! on it (metalquicha, Pople basis, direct Fock build).
    !
    ! Declared exactly as env_extent declares `bas` -- explicit shape from
    ! nbas, the slot constants only in expressions of that form -- because
    ! that is the shape LFortran accepts in a pure procedure; with `bas(0:)`
    ! it turned LIBCINT_BAS_SLOTS into a getter call and refused it.
    pure function coeff_columns(bas, nbas, sh) result(nc)
        integer(ip), intent(in) :: nbas, sh
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip) :: nc
        nc = bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_NCTR_OF - 1)
        if (bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_KAPPA_OF - 1) == KAPPA_SP_SHELL) nc = 2_ip*nc
    end function coeff_columns

    pure function env_extent(shls, nsh, atm, natm, bas, nbas) result(n)
        integer(ip), intent(in) :: nsh, natm, nbas
        integer(ip), intent(in) :: shls(nsh)
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip) :: n
        integer(ip) :: i, sh, np, nc
        n = LIBCINT_PTR_ENV_START
        do i = 1, nsh
            sh = shls(i)                          ! 0-based shell id
            np = bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_NPRIM_OF - 1)
            nc = coeff_columns(bas, nbas, sh)
            n = max(n, bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_PTR_EXP   - 1) + np)
            n = max(n, bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_PTR_COEFF - 1) + np*nc)
        end do
        do i = 0, natm - 1
            n = max(n, atm(LIBCINT_ATM_SLOTS*i + LIBCINT_PTR_COORD - 1) + 3_ip)
            ! PTR_ZETA and, one past it, PTR_FRAC_CHARGE, for which
            ! libcint_interface has no name
            n = max(n, atm(LIBCINT_ATM_SLOTS*i + LIBCINT_PTR_ZETA - 1) + 2_ip)
        end do
    end function env_extent

    ! `env_extent` for the two alternate quartet paths, which read nothing of
    ! env but their own four shells and those shells' atoms.  Walking every
    ! atom, as env_extent has to for the entry points that sum over nuclei,
    ! makes each quartet cost something proportional to the molecule.
    pure function env_extent_quartet(shls, atm, natm, bas, nbas) result(n)
        integer,     intent(in) :: shls(4)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer :: n
        integer :: i, b, np, nc
        n = LIBCINT_PTR_ENV_START
        do i = 1, 4
            b = LIBCINT_BAS_SLOTS*shls(i)
            np = bas(b + LIBCINT_NPRIM_OF - 1)
            nc = bas(b + LIBCINT_NCTR_OF - 1)
            if (bas(b + LIBCINT_KAPPA_OF - 1) == KAPPA_SP_SHELL) nc = 2*nc
            n = max(n, bas(b + LIBCINT_PTR_EXP - 1) + np, bas(b + LIBCINT_PTR_COEFF - 1) + np*nc, &
                    atm(LIBCINT_ATM_SLOTS*bas(b + LIBCINT_ATOM_OF - 1) + LIBCINT_PTR_COORD - 1) + 3)
        end do
    end function env_extent_quartet

    ! `env_extent` for a call that also reads ECP shells.
    !
    ! An ECP row lives in the same `bas` array as the orbital shells but past
    ! them, at `ecpoff`, and its exponents and coefficients live in `env` like
    ! any other -- so the extent has to cover them or the callee reads past the
    ! end of what the caller passed. Slot 3 of an ECP row is RADI_POWER, the r
    ! exponent, sitting where NCTR_OF sits in an orbital row and meaning
    ! something else entirely: reading it as a contraction count gives an
    ! extent that is too short for an r^0 term and past the buffer for an r^2
    ! one. An ECP shell has one coefficient per primitive, so `np` alone.
    ! Not `pure`, and `bas` arrives already cut to length rather than assumed
    ! size. Both are for lfortran: it reports `LIBCINT_BAS_SLOTS` as a call to
    ! an impure getter when a PURE procedure uses it to slice an assumed-size
    ! dummy in an executable statement, which is how this was first written.
    ! `env_extent` beside it stays pure because it only uses the parameter in a
    ! specification expression, which lfortran accepts. Nothing here is hot --
    ! one call per shell pair against a kernel that integrates a radial grid --
    ! so the attribute bought nothing worth working around it for.
    function ecp_env_extent(shls, atm, natm, bas, nbas, ecpoff, necpbas) result(n)
        integer(ip), intent(in) :: natm, nbas, ecpoff, necpbas
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:)
        integer(ip) :: n
        integer(ip) :: i, sh, np

        n = env_extent(shls, 2_ip, atm, natm, bas(0:LIBCINT_BAS_SLOTS*nbas - 1), nbas)
        do i = 0, necpbas - 1
            sh = ecpoff + i
            np = bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_NPRIM_OF - 1)
            n = max(n, bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_PTR_EXP   - 1) + np)
            n = max(n, bas(LIBCINT_BAS_SLOTS*sh + LIBCINT_PTR_COEFF - 1) + np)
        end do
    end function ecp_env_extent

    ! ========================================================================
    ! One- and two-electron dispatch.  These take the flat views; the public
    ! entry points below are one line each.
    ! ========================================================================

    function run1e(which, cart, buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        type(c_ptr), intent(in), optional :: opt
        integer,     intent(in) :: which
        logical,     intent(in) :: cart
        integer(ip), intent(in) :: natm, nbas
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(2)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        integer(ip) :: ret

        integer :: dims(0:3), fshls(0:1), di, dj, ncomp, nenv
        logical :: hv

        call ws_bind_opt(opt)
        fshls(0) = shls(1); fshls(1) = shls(2)
        if (cart) then
            di = cint_cgto_cart(fshls(0), bas);    dj = cint_cgto_cart(fshls(1), bas)
        else
            di = cint_cgto_spheric(fshls(0), bas); dj = cint_cgto_spheric(fshls(1), bas)
        end if
        ncomp = NCOMP_1E(which)
        dims = [di, dj, 1, 1]
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)

        select case (which)
        case (K_OVLP)
            if (cart) then
                hv = int1e_ovlp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                     bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ovlp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            end if
        case (K_KIN)
            if (cart) then
                hv = int1e_kin_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_kin_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_NUC)
            if (cart) then
                hv = int1e_nuc_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_nuc_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPOVLP)
            if (cart) then
                hv = int1e_ipovlp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                       bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipovlp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                      bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPKIN)
            if (cart) then
                hv = int1e_ipkin_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                      bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipkin_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                     bas, nbas, env(1:nenv), ws)
            end if
        case (K_R)
            if (cart) then
                hv = int1e_r_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_r_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_RR)
            if (cart) then
                hv = int1e_rr_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_rr_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_RRR)
            if (cart) then
                hv = int1e_rrr_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_rrr_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IRP)
            if (cart) then
                hv = int1e_irp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_irp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_DRINV)
            if (cart) then
                hv = int1e_drinv_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_drinv_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPIPOVLP)
            if (cart) then
                hv = int1e_ipipovlp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipipovlp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPOVLPIP)
            if (cart) then
                hv = int1e_ipovlpip_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipovlpip_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPIPKIN)
            if (cart) then
                hv = int1e_ipipkin_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipipkin_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPKINIP)
            if (cart) then
                hv = int1e_ipkinip_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipkinip_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPIPNUC)
            if (cart) then
                hv = int1e_ipipnuc_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipipnuc_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPNUCIP)
            if (cart) then
                hv = int1e_ipnucip_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipnucip_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPIPRINV)
            if (cart) then
                hv = int1e_ipiprinv_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipiprinv_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPRINVIP)
            if (cart) then
                hv = int1e_iprinvip_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_iprinvip_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IGOVLP)
            if (cart) then
                hv = int1e_igovlp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_igovlp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IGKIN)
            if (cart) then
                hv = int1e_igkin_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_igkin_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_IGNUC)
            if (cart) then
                hv = int1e_ignuc_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ignuc_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_GIAO_IRJXP)
            if (cart) then
                hv = int1e_giao_irjxp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_giao_irjxp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_GIAO_A11PART)
            if (cart) then
                hv = int1e_giao_a11part_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_giao_a11part_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_A01GP)
            if (cart) then
                hv = int1e_a01gp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_a01gp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_PRINVXP)
            if (cart) then
                hv = int1e_prinvxp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                    bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_prinvxp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                   bas, nbas, env(1:nenv), ws)
            end if
        case (K_PNUCP)
            if (cart) then
                hv = int1e_pnucp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                      bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_pnucp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                     bas, nbas, env(1:nenv), ws)
            end if
        case (K_PNUCXP)
            if (cart) then
                hv = int1e_pnucxp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                       bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_pnucxp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                      bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPPNUCP)
            if (cart) then
                hv = int1e_ippnucp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                        bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ippnucp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                       bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPPRINVP)
            if (cart) then
                hv = int1e_ipprinvp_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                         bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipprinvp_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                        bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPIPIPRINV)
            if (cart) then
                hv = int1e_ipipiprinv_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                         bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipipiprinv_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                        bas, nbas, env(1:nenv), ws)
            end if
        case (K_IPIPRINVIP)
            if (cart) then
                hv = int1e_ipiprinvip_cart(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                         bas, nbas, env(1:nenv), ws)
            else
                hv = int1e_ipiprinvip_sph(buf(1:di*dj*ncomp), dims, fshls, atm, natm, &
                                        bas, nbas, env(1:nenv), ws)
            end if
        case default
            error stop "libcint_fortran: unknown 1e integral"
        end select
        ret = merge(1_ip, 0_ip, hv)
    end function run1e

    ! ncen is 2, 3 or 4: the shorter forms name fewer shells and take a
    ! different envs setup, but one output convention.
    function run2e(ncen, cart, buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        integer(ip), intent(in) :: ncen, natm, nbas
        logical,     intent(in) :: cart
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(ncen)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        integer(ip) :: ret

        type(c_ptr), intent(in), optional :: opt
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv

        call ws_bind_opt(opt)
        fshls = 0
        dims = 1
        do i = 1, ncen
            fshls(i-1) = shls(i)
            if (cart) then
                dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
            else
                dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
            end if
        end do
        n = product(dims)
        nenv = env_extent(shls, ncen, atm, natm, bas, nbas)

        select case (ncen)
        case (4)
            if (cart) then
                hv = int2e_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (3)
            if (cart) then
                hv = int3c2e_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int3c2e_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (2)
            if (cart) then
                hv = int2c2e_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2c2e_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case default
            error stop "libcint_fortran: unknown 2e centre count"
        end select
        ret = merge(1_ip, 0_ip, hv)
    end function run2e

    ! The three four-centre second derivatives a Hessian's two-electron term is
    ! built from.  Nine components each, the derivative pair fastest-varying
    ! after the four shells, as libcint lays them out.
    function run2e_hess(which, cart, buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        integer,     intent(in) :: which
        logical,     intent(in) :: cart
        integer(ip), intent(in) :: natm, nbas
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(4)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv

        call ws_bind_opt(opt)
        do i = 1, 4
            fshls(i-1) = shls(i)
            if (cart) then
                dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
            else
                dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
            end if
        end do
        n = product(dims) * 9
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)

        select case (which)
        case (K2_IPIP1)
            if (cart) then
                hv = int2e_ipip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_ipip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K2_IPVIP1)
            if (cart) then
                hv = int2e_ipvip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_ipvip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K2_IP1IP2)
            if (cart) then
                hv = int2e_ip1ip2_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_ip1ip2_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case default
            error stop "libcint_fortran: unknown 2e second derivative"
        end select
        ret = merge(1_ip, 0_ip, hv)
    end function run2e_hess

    ! The overlap of four shells at one point (ncomp = 1) and its derivative
    ! on the first centre (ncomp = 3), in the layout and sign of int2e and
    ! int2e_ip1.  No optimizer: there is none for this family.
    function run4c1e(ncomp, cart, buf, shls, atm, natm, bas, nbas, env) result(ret)
        integer,     intent(in) :: ncomp
        logical,     intent(in) :: cart
        integer(ip), intent(in) :: natm, nbas
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(4)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv

        call ws_bind_opt()
        do i = 1, 4
            fshls(i-1) = shls(i)
            if (cart) then
                dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
            else
                dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
            end if
        end do
        n = product(dims) * ncomp
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)

        if (ncomp == 1) then
            if (cart) then
                hv = int4c1e_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int4c1e_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        else
            if (cart) then
                hv = int4c1e_ip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int4c1e_ip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        end if
        ret = merge(1_ip, 0_ip, hv)
    end function run4c1e

    ! One pair of shells against many point operators,
    !
    !    rank 0..3 :  exp(-a(g) r^2) sum_c w(c,g) d^c (1/r),  r = |r1 - xyz(:,g)|
    !    rank -1   :  w(1,g) exp(-a(g) r^2)
    !
    ! c runs over the derivatives with respect to the electron up to order
    ! `rank`: 1; x y z; xx xy xz yy yz zz; xxx xxy xxz xyy xyz xzz yyy yyz yzz
    ! zzz, libcint_1e_points_ncomp(rank) of them.  Each is listed once, so the
    ! 2 of an xy pair belongs in its weight.  a(g) = 0 is the undamped operator.
    ! The points are summed in the matrix, and added to in the other two:
    ! pot(c,g) += sum_ij dens(i,j) <i| O_cg |j> without a weight, and the
    ! gradient of sum_ij dens(i,j) <i| operator |j> on the shells' centres and
    ! on each point.  dens is one shell block, as the matrix is laid out.
    function run1e_points(what, cart, shls, atm, natm, bas, nbas, env, npt, xyz, a, rank, &
                          buf, dens, w, pot, gi, gj, gpt) result(ret)
        integer,     intent(in) :: what
        logical,     intent(in) :: cart
        integer(ip), intent(in) :: natm, nbas, npt, rank
        integer(ip), intent(in),  target :: shls(2)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        real(dp),    intent(in) :: xyz(3, npt), a(npt)
        real(dp),    intent(out),   optional :: buf(*)
        real(dp),    intent(in),    optional :: dens(*), w(libcint_1e_points_ncomp(rank), npt)
        real(dp),    intent(inout), optional :: pot(libcint_1e_points_ncomp(rank), npt)
        real(dp),    intent(inout), optional :: gi(3), gj(3), gpt(3, npt)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:1), i, n, nenv
        logical :: hv

        if (rank < -1 .or. rank > 3) error stop "libcint_1e_points: rank must be -1 to 3"
        call ws_bind_opt()
        dims = 1
        do i = 0, 1
            fshls(i) = shls(i+1)
            if (cart) then
                dims(i) = cint_cgto_cart(fshls(i), bas)
            else
                dims(i) = cint_cgto_spheric(fshls(i), bas)
            end if
        end do
        n = product(dims)
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)

        hv = .false.
        select case (what)
        case (POINTS_MATRIX)
            if (cart) then
                hv = int1e_points_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws, &
                                       npt, xyz, a, rank, w)
            else
                hv = int1e_points_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws, &
                                      npt, xyz, a, rank, w)
            end if
        case (POINTS_POT)
            if (cart) then
                hv = int1e_points_pot_cart(pot, dens(1:n), fshls, atm, natm, bas, nbas, env(1:nenv), ws, &
                                           npt, xyz, a, rank)
            else
                hv = int1e_points_pot_sph(pot, dens(1:n), fshls, atm, natm, bas, nbas, env(1:nenv), ws, &
                                          npt, xyz, a, rank)
            end if
        case (POINTS_GRAD)
            if (cart) then
                hv = int1e_points_grad_cart(gi, gj, gpt, dens(1:n), fshls, atm, natm, bas, nbas, env(1:nenv), ws, &
                                            npt, xyz, a, rank, w)
            else
                hv = int1e_points_grad_sph(gi, gj, gpt, dens(1:n), fshls, atm, natm, bas, nbas, env(1:nenv), ws, &
                                           npt, xyz, a, rank, w)
            end if
        end select
        ret = merge(1_ip, 0_ip, hv)
    end function run1e_points

    ! <i| U_lm(r - c) |j> for l = 0..lmax, (lmax+1)**2 blocks one after the
    ! other, U_lm at l*l + l + m counted from zero.  With P_l^m free of the
    ! Condon-Shortley phase,
    !
    !    U_lm = r^l P_l^|m|(cos theta) / (l+|m|)! * cos(m phi), m >= 0
    !                                             * sin(|m| phi), m < 0
    !
    ! so U_1 = (y/2, z, x/2).  libcint_solid_harmonics(r, lmax, u) gives the
    ! functions themselves.
    function run1e_moments(cart, buf, shls, atm, natm, bas, nbas, env, c, lmax) result(ret)
        logical,     intent(in) :: cart
        integer(ip), intent(in) :: natm, nbas, lmax
        integer(ip), intent(in),  target :: shls(2)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        real(dp),    intent(in) :: c(3)
        real(dp),    intent(out) :: buf(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:1), i, n, nenv
        logical :: hv

        call ws_bind_opt()
        dims = 1
        do i = 0, 1
            fshls(i) = shls(i+1)
            if (cart) then
                dims(i) = cint_cgto_cart(fshls(i), bas)
            else
                dims(i) = cint_cgto_spheric(fshls(i), bas)
            end if
        end do
        n = product(dims) * (lmax+1)**2
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        if (cart) then
            hv = int1e_moments_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws, c, lmax)
        else
            hv = int1e_moments_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws, c, lmax)
        end if
        ret = merge(1_ip, 0_ip, hv)
    end function run1e_moments

    ! The second derivatives of the fitting integrals a density-fitted Hessian
    ! is built from: four three-centre `(ij|P)` kernels and two two-centre
    ! `(P|Q)` ones.  Nine components each, the derivative pair fastest-varying
    ! after the shells, as libcint lays them out.  `ncen` is 3 for the K3_
    ! kernels and 2 for the K2C_ ones; nothing checks the two agree beyond the
    ! case table, which is why the wrappers are the only callers.
    function run_fit_hess(which, ncen, cart, buf, shls, atm, natm, bas, nbas, env, opt) &
            result(ret)
        integer,     intent(in) :: which
        integer(ip), intent(in) :: ncen, natm, nbas
        logical,     intent(in) :: cart
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(ncen)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv

        call ws_bind_opt(opt)
        fshls = 0
        dims = 1
        do i = 1, ncen
            fshls(i-1) = shls(i)
            if (cart) then
                dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
            else
                dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
            end if
        end do
        n = product(dims) * 9
        nenv = env_extent(shls, ncen, atm, natm, bas, nbas)

        select case (which)
        case (K3_IPIP1)
            if (cart) then
                hv = int3c2e_ipip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int3c2e_ipip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K3_IPVIP1)
            if (cart) then
                hv = int3c2e_ipvip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int3c2e_ipvip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K3_IP1IP2)
            if (cart) then
                hv = int3c2e_ip1ip2_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int3c2e_ip1ip2_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K3_IPIP2)
            if (cart) then
                hv = int3c2e_ipip2_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int3c2e_ipip2_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K2C_IPIP1)
            if (cart) then
                hv = int2c2e_ipip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2c2e_ipip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case (K2C_IP1IP2)
            if (cart) then
                hv = int2c2e_ip1ip2_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2c2e_ip1ip2_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        case default
            error stop "libcint_fortran: unknown fitting-integral second derivative"
        end select
        ret = merge(1_ip, 0_ip, hv)
    end function run_fit_hess

    ! `<i| 1/|r - R_g| |j>` for every grid point R_g in a half-open range.
    !
    ! Not the shape of the other one-electron integrals: `shls` carries four
    ! entries -- the two shells, then the first grid point and one past the
    ! last, both 0-based -- and the block is di*dj*ngrids.  The points are
    ! read from env: env(PTR_GRIDS) is the 0-based offset of the first one's
    ! x, and the points follow as consecutive (x, y, z) triples, so env has to
    ! reach three past the last point named as well as the shells' own data.
    function run1e_grids(cart, buf, shls, atm, natm, bas, nbas, env) result(ret)
        logical,     intent(in) :: cart
        integer(ip), intent(in) :: natm, nbas
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(4)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), di, dj, ngrids, nenv
        logical :: hv

        ws%opt => null()
        fshls = shls
        ngrids = fshls(3) - fshls(2)
        if (cart) then
            di = cint_cgto_cart(fshls(0), bas);    dj = cint_cgto_cart(fshls(1), bas)
        else
            di = cint_cgto_spheric(fshls(0), bas); dj = cint_cgto_spheric(fshls(1), bas)
        end if
        dims = [di, dj, ngrids, 1]
        nenv = max(env_extent(shls(1:2), 2_ip, atm, natm, bas, nbas), &
                   int(env(PTR_GRIDS + 1)) + 3*fshls(3))
        if (cart) then
            hv = int1e_grids_cart(buf(1:di*dj*ngrids), dims, fshls, atm, natm, &
                                  bas, nbas, env(1:nenv), ws)
        else
            hv = int1e_grids_sph(buf(1:di*dj*ngrids), dims, fshls, atm, natm, &
                                 bas, nbas, env(1:nenv), ws)
        end if
        ret = merge(1_ip, 0_ip, hv)
    end function run1e_grids

    ! ========================================================================
    ! One-electron entry points
    ! ========================================================================

    ! ========================================================================
    ! Scalar ECP over a shell pair.
    !
    ! Signature deliberately the same shape as the 1e integrals above, so a
    ! caller that already has `libcint_1e_nuc_sph` working needs nothing new to
    ! call this. The ECP shells are not passed: they travel in `bas` past the
    ! orbital ones, and `env` slots 18 and 19 say where they start and how many
    ! there are, which is the convention PySCF writes and libcint reads.

    ! run2e's shape for the two alternate paths: same dims and 0-based
    ! views, no optimizer binding.
    function run2e_alt(cart, rotaxis, buf, shls, atm, natm, bas, nbas, env) result(ret)
        integer(ip), intent(in) :: natm, nbas
        logical,     intent(in) :: cart, rotaxis
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(4)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv

        do i = 1, 4
            fshls(i-1) = shls(i)
            if (cart) then
                dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
            else
                dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
            end if
        end do
        n = product(dims)
        nenv = env_extent_quartet(fshls, atm, natm, bas, nbas)
        if (rotaxis) then
            if (cart) then
                hv = int2e_rotaxis_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_rotaxis_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        else
            if (cart) then
                hv = int2e_hgp_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_hgp_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        end if
        ret = merge(1_ip, 0_ip, hv)
    end function run2e_alt

    ! run2e_alt's shape for the gradient path: three blocks rather than one.
    function run2e_grad_alt(cart, rotaxis, buf, shls, atm, natm, bas, nbas, env) result(ret)
        integer(ip), intent(in) :: natm, nbas
        logical,     intent(in) :: cart, rotaxis
        real(dp),    intent(out), target :: buf(*)
        integer(ip), intent(in),  target :: shls(4)
        integer(ip), intent(in),  target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in),  target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp),    intent(in),  target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv

        do i = 1, 4
            fshls(i-1) = shls(i)
            if (cart) then
                dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
            else
                dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
            end if
        end do
        n = 3*product(dims)
        nenv = env_extent(shls, 4, atm, natm, bas, nbas)
        if (rotaxis) then
            if (cart) then
                hv = int2e_ip1_rotaxis_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_ip1_rotaxis_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        else
            if (cart) then
                hv = int2e_ip1_hgp_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            else
                hv = int2e_ip1_hgp_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
            end if
        end if
        ret = merge(1_ip, 0_ip, hv)
    end function run2e_grad_alt

    function run_ecp(cart, buf, shls, atm, natm, bas, nbas, env) result(ret)
        logical,     intent(in)  :: cart
        integer(ip), intent(in)  :: natm, nbas
        real(dp),    intent(out) :: buf(*)
        integer(ip), intent(in)  :: shls(2)
        integer(ip), intent(in)  :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        ! Plain assumed-size, one-based, which is what every other wrapper in
        ! this file takes. The ECP rows put its real length past `nbas`, so it
        ! cannot be sized by `nbas` the way `run1e`'s is.
        integer(ip), intent(in)  :: bas(*)
        real(dp),    intent(in)  :: env(*)
        integer(ip) :: ret

        integer(ip) :: fshls(0:1), di, dj, ecpoff, necpbas, nb_all, nenv

        ! Slots 18 and 19 sit below PTR_ENV_START, so they are readable before
        ! anything else about `env` is known.
        ecpoff  = int(env(AS_ECPBAS_OFFSET + 1), ip)
        necpbas = int(env(AS_NECPBAS + 1), ip)
        if (necpbas <= 0) then
            ! No ECP shells in this molecule. The block is zero rather than
            ! absent, so a caller can add it unconditionally.
            ret = 0_ip
            return
        end if
        ! Not `nbas + necpbas`: nothing requires the ECP rows to begin exactly
        ! where the orbital ones end. PySCF stacks them that way and the C never
        ! assumes it, so neither does this.
        nb_all = max(nbas, ecpoff + necpbas)

        fshls(0) = shls(1); fshls(1) = shls(2)
        ! Sliced rather than passed whole: `bas` is assumed-size here, because
        ! the ECP rows put its real length past `nbas`, and an assumed-size
        ! array cannot be handed to the assumed-shape dummies below.
        if (cart) then
            di = cint_cgto_cart(fshls(0), bas(1:LIBCINT_BAS_SLOTS*nb_all))
            dj = cint_cgto_cart(fshls(1), bas(1:LIBCINT_BAS_SLOTS*nb_all))
        else
            di = cint_cgto_spheric(fshls(0), bas(1:LIBCINT_BAS_SLOTS*nb_all))
            dj = cint_cgto_spheric(fshls(1), bas(1:LIBCINT_BAS_SLOTS*nb_all))
        end if
        nenv = ecp_env_extent(shls, atm, natm, bas(1:LIBCINT_BAS_SLOTS*nb_all), &
                              nbas, ecpoff, necpbas)

        if (cart) then
            ret = int(ecp_scalar_cart(buf(1:di*dj), fshls, atm, natm, &
                                      bas(1:LIBCINT_BAS_SLOTS*nb_all), nbas, &
                                      env(1:nenv), [di, dj]), ip)
        else
            ret = int(ecp_scalar_sph(buf(1:di*dj), fshls, atm, natm, &
                                     bas(1:LIBCINT_BAS_SLOTS*nb_all), nbas, &
                                     env(1:nenv), [di, dj]), ip)
        end if
    end function run_ecp

    function libcint_ecp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp(.true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_cart

    function libcint_ecp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp(.false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_sph

    ! ========================================================================
    ! First and second derivatives of the scalar ECP over a shell pair.
    !
    ! `ipnuc` is < nabla mu | U | nu > with U summed over every ECP centre;
    ! `iprinv` is the same with the potential of one atom alone, the atom
    ! being the zero-based index at `env(LIBCINT_AS_RINV_ORIG_ATOM + 1)`,
    ! which is where PySCF's `with_rinv_at_nucleus` puts it. `buf` receives
    ! three blocks, x then y
    ! then z, each (di, dj). nabla acts on the electron, so the derivative
    ! with respect to the centre of mu is minus this.
    !
    ! The second derivatives have nine blocks, 3 a + b: `ipipnuc` is
    ! < nabla_a nabla_b mu | U | nu > and `ipnucip` is
    ! < nabla_a mu | U | nabla_b nu >; `ipiprinv` and `iprinvip` are the same
    ! for one atom's potential.

    function run_ecp_deriv(which, cart, one_atom, buf, shls, atm, natm, bas, nbas, env) result(ret)
        integer,     intent(in)  :: which   ! 1 ip, 2 ipip, 3 ip on both sides
        logical,     intent(in)  :: cart, one_atom
        integer(ip), intent(in)  :: natm, nbas
        real(dp),    intent(out) :: buf(*)
        integer(ip), intent(in)  :: shls(2)
        integer(ip), intent(in)  :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in)  :: bas(*)
        real(dp),    intent(in)  :: env(*)
        integer(ip) :: ret

        integer(ip) :: fshls(0:1), di, dj, ecpoff, necpbas, nb_all, nenv, nc

        fshls(0) = shls(1); fshls(1) = shls(2)
        ecpoff  = int(env(AS_ECPBAS_OFFSET + 1), ip)
        necpbas = int(env(AS_NECPBAS + 1), ip)
        ! With no ECP shells the rows past `nbas` do not exist, so the block
        ! is sized from the orbital shells alone and zeroed here.
        nb_all = nbas
        if (necpbas > 0) nb_all = max(nbas, ecpoff + necpbas)
        if (cart) then
            di = cint_cgto_cart(fshls(0), bas(1:LIBCINT_BAS_SLOTS*nb_all))
            dj = cint_cgto_cart(fshls(1), bas(1:LIBCINT_BAS_SLOTS*nb_all))
        else
            di = cint_cgto_spheric(fshls(0), bas(1:LIBCINT_BAS_SLOTS*nb_all))
            dj = cint_cgto_spheric(fshls(1), bas(1:LIBCINT_BAS_SLOTS*nb_all))
        end if
        nc = merge(3, 9, which == 1)
        if (necpbas <= 0) then
            buf(1:nc*di*dj) = 0.0_dp
            ret = 0_ip
            return
        end if
        nenv = ecp_env_extent(shls, atm, natm, bas(1:LIBCINT_BAS_SLOTS*nb_all), &
                              nbas, ecpoff, necpbas)

        if (which == 1) then
            ret = int(ecp_deriv1(cart, one_atom, buf(1:nc*di*dj), fshls, atm, natm, &
                                 bas(1:LIBCINT_BAS_SLOTS*nb_all), env(1:nenv)), ip)
        else
            ret = int(ecp_deriv2(which == 3, cart, one_atom, buf(1:nc*di*dj), fshls, atm, natm, &
                                 bas(1:LIBCINT_BAS_SLOTS*nb_all), env(1:nenv)), ip)
        end if
    end function run_ecp_deriv

    ! ---- The core potentials of a whole molecule ----
    !
    ! Many times faster than the shell pairs one by one, because functions and
    ! radial grids are shared between pairs (see cint_ecp_mol).
    !
    ! `atm`, `bas` and `env` are those of libcint_ecp_cart, L shells included,
    ! and `spherical` chooses the functions; matrices are over all of them, in
    ! the order of the shells.  The object holds copies, so it has to be made
    ! again when the geometry changes.
    !
    ! The routines ADD to their result.  The work comes in parts, 1 to
    ! libcint_ecp_mol_parts(mol): with `part` a call does that one, and the sum
    ! over the parts is the whole; without it a call does all.  Parts differ in
    ! size, so hand them out dynamically.  The object is only read, and threads
    ! share it, each with a result of its own.

    !> Read the shells and potentials.  `ok` is false, and `mol` not usable, if
    !> a potential has a power of r outside r^-2 to r^2.
    subroutine libcint_ecp_mol_init(mol, atm, natm, bas, nbas, env, spherical, ok)
        type(libcint_ecp_mol_t), intent(out) :: mol
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(*)
        real(dp), intent(in) :: env(*)
        logical, intent(in) :: spherical
        logical, intent(out) :: ok
        integer(ip) :: nrows, ecpoff, necpbas, nenv
        integer :: i

        ecpoff  = int(env(AS_ECPBAS_OFFSET + 1), ip)
        necpbas = max(int(env(AS_NECPBAS + 1), ip), 0_ip)
        nrows = nbas
        if (necpbas > 0) nrows = max(nbas, ecpoff + necpbas)
        nenv = LIBCINT_PTR_ENV_START
        do i = 0, nbas - 1
            nenv = max(nenv, env_extent_quartet([i, i, i, i], atm, natm, bas(1:LIBCINT_BAS_SLOTS*nbas), nbas))
        end do
        if (necpbas > 0) nenv = max(nenv, ecp_env_extent([0_ip, 0_ip], atm, natm, &
                                                         bas(1:LIBCINT_BAS_SLOTS*nrows), nbas, ecpoff, necpbas))
        do i = 0, natm - 1
            nenv = max(nenv, atm(LIBCINT_ATM_SLOTS*i + LIBCINT_PTR_COORD - 1) + 3)
        end do
        call ecp_mol_init(mol%table, atm, natm, bas(1:LIBCINT_BAS_SLOTS*nrows), nbas, env(1:nenv), spherical, ok)
    end subroutine libcint_ecp_mol_init

    !> How many parts the work has; 0 without core potentials
    pure integer function libcint_ecp_mol_parts(mol) result(n)
        type(libcint_ecp_mol_t), intent(in) :: mol
        n = mol%table%nparts
    end function libcint_ecp_mol_parts

    !> v(n, n) = v + <mu| U |nu>, both triangles
    subroutine libcint_ecp_mol_matrix(mol, v, part)
        type(libcint_ecp_mol_t), intent(in) :: mol
        real(dp), intent(inout) :: v(:, :)
        integer, intent(in), optional :: part
        call ecp_mol_matrix(mol%table, v, part)
    end subroutine libcint_ecp_mol_matrix

    !> grad(3, natm): the derivatives of sum_mn D_mn <m| U |n> with respect to
    !> the nuclei, as centres of functions and of potentials, at fixed D.
    !> `d` has to be symmetric.
    subroutine libcint_ecp_mol_gradient(mol, d, grad, part)
        type(libcint_ecp_mol_t), intent(in) :: mol
        real(dp), intent(in) :: d(:, :)
        real(dp), intent(inout) :: grad(:, :)
        integer, intent(in), optional :: part
        call ecp_mol_gradient(mol%table, d, grad, part)
    end subroutine libcint_ecp_mol_gradient

    !> hess(3, natm, 3, natm): the second derivatives of the same sum
    subroutine libcint_ecp_mol_hessian(mol, d, hess, part)
        type(libcint_ecp_mol_t), intent(in) :: mol
        real(dp), intent(in) :: d(:, :)
        real(dp), intent(inout) :: hess(:, :, :, :)
        integer, intent(in), optional :: part
        call ecp_mol_hessian(mol%table, d, hess, part)
    end subroutine libcint_ecp_mol_hessian

    !> dv(n, n, 3, natm): the derivatives of the matrix with respect to the nuclei
    subroutine libcint_ecp_mol_deriv_matrices(mol, dv, part)
        type(libcint_ecp_mol_t), intent(in) :: mol
        real(dp), intent(inout) :: dv(:, :, :, :)
        integer, intent(in), optional :: part
        call ecp_mol_deriv_matrices(mol%table, dv, part)
    end subroutine libcint_ecp_mol_deriv_matrices

    !> dv(mu, nu, x) = dv + < d mu/dX_mu | U_C | nu >: the potential of one
    !> nucleus C, and the derivative with respect to the centre of mu only.
    !> Not symmetric. The derivative by the centre of nu is its transpose, and
    !> that by C minus the sum of the two. `atom` is C, counted from 1. Rows of
    !> functions on C are not touched: they move with the potential.
    !>
    !> This needs 3 n^2 numbers where libcint_ecp_mol_deriv_matrices needs that
    !> for each nucleus. `part` runs to libcint_ecp_mol_atom_parts(mol, atom).
    subroutine libcint_ecp_mol_row_derivatives(mol, atom, dv, part)
        type(libcint_ecp_mol_t), intent(in) :: mol
        integer, intent(in) :: atom
        real(dp), intent(inout) :: dv(:, :, :)
        integer, intent(in), optional :: part
        call ecp_mol_row_derivatives(mol%table, atom, dv, part)
    end subroutine libcint_ecp_mol_row_derivatives

    !> The parts of the work for one nucleus, counted from 1; 0 if it has no
    !> potential
    pure integer function libcint_ecp_mol_atom_parts(mol, atom) result(n)
        type(libcint_ecp_mol_t), intent(in) :: mol
        integer, intent(in) :: atom
        n = ecp_mol_atom_parts(mol%table, atom)
    end function libcint_ecp_mol_atom_parts

    function libcint_ecp_ipnuc_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(1, .true., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipnuc_cart

    function libcint_ecp_ipnuc_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(1, .false., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipnuc_sph

    function libcint_ecp_iprinv_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(1, .true., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_iprinv_cart

    function libcint_ecp_iprinv_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(1, .false., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_iprinv_sph

    function libcint_ecp_ipipnuc_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(2, .true., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipipnuc_cart

    function libcint_ecp_ipipnuc_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(2, .false., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipipnuc_sph

    function libcint_ecp_ipnucip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(3, .true., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipnucip_cart

    function libcint_ecp_ipnucip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(3, .false., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipnucip_sph

    function libcint_ecp_ipiprinv_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(2, .true., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipiprinv_cart

    function libcint_ecp_ipiprinv_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(2, .false., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_ipiprinv_sph

    function libcint_ecp_iprinvip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(3, .true., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_iprinvip_cart

    function libcint_ecp_iprinvip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run_ecp_deriv(3, .false., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_ecp_iprinvip_sph

    function libcint_1e_ovlp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_OVLP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ovlp_cart

    function libcint_1e_ovlp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_OVLP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ovlp_sph

    function libcint_1e_kin_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_KIN, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_kin_cart

    function libcint_1e_kin_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_KIN, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_kin_sph

    function libcint_1e_nuc_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_NUC, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_nuc_cart

    function libcint_1e_nuc_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_NUC, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_nuc_sph

    function libcint_1e_ipovlp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPOVLP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipovlp_cart

    function libcint_1e_ipovlp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPOVLP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipovlp_sph

    function libcint_1e_ipkin_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPKIN, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipkin_cart

    function libcint_1e_ipkin_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPKIN, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipkin_sph

    ! ========================================================================
    ! Two-electron entry points
    ! ========================================================================

    function libcint_2e_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e(4_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_cart

    ! The rotated-axis McMurchie-Davidson path (cint_rotaxis_2e): the same
    ! integrals as libcint_2e_cart/sph, by a different algorithm, for quartets
    ! of s, p and L shells only -- ask libcint_rotaxis_supported first; a
    ! quartet beyond that is an error stop, not a fallback.
    !
    ! Thread safety: the driver keeps no state between calls -- its pair
    ! tables and transforms are locals, the kernels are pure arithmetic on
    ! their arguments, and the module has no variables -- so it is safe from
    ! inside an OpenMP loop over quartets exactly as the Rys path is.  `ws`
    ! is accepted for signature parity and not touched.
    !
    ! `opt` is IGNORED, never refused: an optimizer built for the Rys path
    ! carries nothing this path uses, and passing one is harmless.
    function libcint_2e_rotaxis_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_alt(.true., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_rotaxis_cart

    function libcint_2e_rotaxis_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_alt(.false., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_rotaxis_sph

    ! True when every shell of the quartet is s, p or L, which is what the
    ! generated rotated-axis kernels cover.
    function libcint_rotaxis_supported(shls, bas, nbas) result(yes)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        logical :: yes
        integer :: fshls(0:3), fbas(0:LIBCINT_BAS_SLOTS*nbas - 1), i
        fshls = int(shls)
        do i = 1, nbas
            fbas(LIBCINT_BAS_SLOTS*(i-1):LIBCINT_BAS_SLOTS*i - 1) = int(bas(:, i))
        end do
        yes = rotaxis_supported(fshls, fbas)
    end function libcint_rotaxis_supported

    ! The Obara-Saika/HGP path (cint_hgp_2e): the same integrals again, by a
    ! third algorithm, for quartets of s, p, L and d shells -- ask
    ! libcint_hgp_supported first.  Same contract as the rotated-axis pair
    ! above: no state between calls, so safe from inside an OpenMP loop over
    ! quartets, and `opt` is accepted and ignored.
    function libcint_2e_hgp_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_alt(.true., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_hgp_cart

    function libcint_2e_hgp_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_alt(.false., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_hgp_sph

    ! The shell-pair table for libcint_2e_hgp_pairs_*.  It belongs to the atm,
    ! bas and env it is made from: after a change to any of them other than
    ! env(PTR_RANGE_OMEGA), make it again.  `max_mb` bounds its size (default
    ! 512); pairs that do not fit are computed in every quartet, as without it.
    subroutine libcint_pairs_init(pairs, atm, natm, bas, nbas, env, max_mb)
        type(libcint_pairs_t), intent(out) :: pairs
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, intent(in), optional :: max_mb
        integer :: i, nenv, mb

        mb = 512
        if (present(max_mb)) mb = max_mb
        nenv = 0
        do i = 0, nbas - 1
            nenv = max(nenv, env_extent_quartet([i, i, i, i], atm, natm, bas, nbas))
        end do
        call cint_pairs_init(pairs%table, atm, bas, nbas, env(1:nenv), int(mb, int64)*131072)
    end subroutine libcint_pairs_init

    subroutine libcint_pairs_free(pairs)
        type(libcint_pairs_t), intent(inout) :: pairs
        call cint_pairs_free(pairs%table)
    end subroutine libcint_pairs_free

    ! libcint_2e_hgp_* with the shell pairs from a table.
    !
    ! `cutoff` leaves out the primitive integrals that are estimated to be below
    ! exp(-cutoff), contraction coefficients included; for the gradient, their
    ! derivatives.  A caller who knows the density the quartet meets can give a
    ! low one: ln(density/threshold).  It is for this call alone, may be below
    ! the least value PTR_EXPCUTOFF takes, and does nothing above the table's
    ! own or for a quartet that is not in the table.
    function libcint_2e_hgp_pairs_cart(buf, shls, atm, natm, bas, nbas, env, pairs, cutoff) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(libcint_pairs_t), intent(in) :: pairs
        real(dp), intent(in), optional :: cutoff
        integer(ip) :: ret
        logical :: hv
        if (int2e_hgp_pairs(buf, shls, pairs%table, env(PTR_RANGE_OMEGA + 1), .false., hv, cutoff)) then
            ret = merge(1_ip, 0_ip, hv)
        else
            ret = run2e_alt(.true., .false., buf, shls, atm, natm, bas, nbas, env)
        end if
    end function libcint_2e_hgp_pairs_cart

    function libcint_2e_hgp_pairs_sph(buf, shls, atm, natm, bas, nbas, env, pairs, cutoff) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(libcint_pairs_t), intent(in) :: pairs
        real(dp), intent(in), optional :: cutoff
        integer(ip) :: ret
        logical :: hv
        if (int2e_hgp_pairs(buf, shls, pairs%table, env(PTR_RANGE_OMEGA + 1), .true., hv, cutoff)) then
            ret = merge(1_ip, 0_ip, hv)
        else
            ret = run2e_alt(.false., .false., buf, shls, atm, natm, bas, nbas, env)
        end if
    end function libcint_2e_hgp_pairs_sph

    ! True when every shell of the quartet is s, p, L or d.
    function libcint_hgp_supported(shls, bas, nbas) result(yes)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        logical :: yes
        integer :: fshls(0:3), fbas(0:LIBCINT_BAS_SLOTS*nbas - 1), i
        fshls = int(shls)
        do i = 1, nbas
            fbas(LIBCINT_BAS_SLOTS*(i-1):LIBCINT_BAS_SLOTS*i - 1) = int(bas(:, i))
        end do
        yes = hgp_supported(fshls, fbas)
    end function libcint_hgp_supported

    ! d/dA of the two-electron integral by the rotated-axis expansion: what
    ! libcint_2e_ip1_* computes, same sign and same layout -- three blocks,
    ! the derivative direction slowest -- for quartets of s, p and L shells.
    ! Ask libcint_rotaxis_grad_supported first.
    !
    ! NOTE the asymmetry with the energy entries: a derivative names one
    ! centre, so this differentiates the shell the caller puts in slot 0 and
    ! the quartet is NOT permuted internally.  `opt` is accepted and ignored,
    ! and there is no state between calls.
    function libcint_2e_ip1_rotaxis_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_grad_alt(.true., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_ip1_rotaxis_cart

    function libcint_2e_ip1_rotaxis_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_grad_alt(.false., .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_ip1_rotaxis_sph

    function libcint_rotaxis_grad_supported(shls, bas, nbas) result(yes)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        logical :: yes
        integer :: fshls(0:3), fbas(0:LIBCINT_BAS_SLOTS*nbas - 1), i
        fshls = int(shls)
        do i = 1, nbas
            fbas(LIBCINT_BAS_SLOTS*(i-1):LIBCINT_BAS_SLOTS*i - 1) = int(bas(:, i))
        end do
        yes = rotaxis_grad_supported(fshls, fbas)
    end function libcint_rotaxis_grad_supported

    ! d/dA by Obara-Saika/HGP.  Same contract as the rotated-axis gradient
    ! pair above, including that the quartet is not permuted: the caller's
    ! slot 0 is the centre differentiated.
    function libcint_2e_ip1_hgp_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_grad_alt(.true., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_ip1_hgp_cart

    function libcint_2e_ip1_hgp_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_grad_alt(.false., .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_2e_ip1_hgp_sph

    function libcint_hgp_grad_supported(shls, bas, nbas) result(yes)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        logical :: yes
        integer :: fshls(0:3), fbas(0:LIBCINT_BAS_SLOTS*nbas - 1), i
        fshls = int(shls)
        do i = 1, nbas
            fbas(LIBCINT_BAS_SLOTS*(i-1):LIBCINT_BAS_SLOTS*i - 1) = int(bas(:, i))
        end do
        yes = hgp_grad_supported(fshls, fbas)
    end function libcint_hgp_grad_supported

    !> The gradient of a shell quartet contracted with its density:
    !> grad(:, x) = sum over the quartet of gam * d(ij|kl)/dR_x, for all four
    !> centres x at once.
    !>
    !> gam is laid out as libcint_2e_cart lays out the integrals.  The sign is
    !> that of the derivative by the centre, MINUS what int2e_ip1 has.  Ask
    !> libcint_grad4_supported first.  Returns 0, and a gradient of zero, for a
    !> quartet screened out.
    !>
    !> With `pairs`, from libcint_grad4_pairs_init, the shell pairs come from
    !> that table.  `cutoff` is as for libcint_2e_hgp_pairs_*.
    function libcint_2e_grad4_cart(grad, gam, shls, atm, natm, bas, nbas, env, pairs, cutoff) result(ret)
        real(dp), intent(out) :: grad(3, 4)
        real(dp), intent(in) :: gam(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        type(libcint_grad4_pairs_t), intent(in), optional :: pairs
        real(dp), intent(in), optional :: cutoff
        integer(ip) :: ret
        integer :: fshls(0:3), i, n, nenv
        logical :: hv
        fshls = int(shls)
        if (present(pairs)) then
            if (int2e_grad4_pairs(grad, gam, fshls, pairs%table, env(PTR_RANGE_OMEGA + 1), .false., hv, cutoff)) then
                ret = merge(1_ip, 0_ip, hv)
                return
            end if
        end if
        n = 1
        do i = 0, 3
            n = n*cint_cgto_cart(fshls(i), bas)
        end do
        nenv = env_extent_quartet(fshls, atm, natm, bas, nbas)
        ret = merge(1_ip, 0_ip, int2e_grad4_cart(grad, gam(1:n), fshls, atm, natm, bas, nbas, env(1:nenv), &
                                                 cutoff))
    end function libcint_2e_grad4_cart

    function libcint_2e_grad4_sph(grad, gam, shls, atm, natm, bas, nbas, env, pairs, cutoff) result(ret)
        real(dp), intent(out) :: grad(3, 4)
        real(dp), intent(in) :: gam(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        type(libcint_grad4_pairs_t), intent(in), optional :: pairs
        real(dp), intent(in), optional :: cutoff
        integer(ip) :: ret
        integer :: fshls(0:3), i, n, nenv
        logical :: hv
        fshls = int(shls)
        if (present(pairs)) then
            if (int2e_grad4_pairs(grad, gam, fshls, pairs%table, env(PTR_RANGE_OMEGA + 1), .true., hv, cutoff)) then
                ret = merge(1_ip, 0_ip, hv)
                return
            end if
        end if
        n = 1
        do i = 0, 3
            n = n*cint_cgto_spheric(fshls(i), bas)
        end do
        nenv = env_extent_quartet(fshls, atm, natm, bas, nbas)
        ret = merge(1_ip, 0_ip, int2e_grad4_sph(grad, gam(1:n), fshls, atm, natm, bas, nbas, env(1:nenv), &
                                                 cutoff))
    end function libcint_2e_grad4_sph

    !> The shell-pair table for libcint_2e_grad4_*, under the same rules as
    !> that of libcint_pairs_init.
    subroutine libcint_grad4_pairs_init(pairs, atm, natm, bas, nbas, env, max_mb)
        type(libcint_grad4_pairs_t), intent(out) :: pairs
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, intent(in), optional :: max_mb
        integer :: i, nenv, mb

        mb = 512
        if (present(max_mb)) mb = max_mb
        nenv = 0
        do i = 0, nbas - 1
            nenv = max(nenv, env_extent_quartet([i, i, i, i], atm, natm, bas, nbas))
        end do
        call grad4_pairs_init(pairs%table, atm, bas, nbas, env(1:nenv), int(mb, int64)*131072)
    end subroutine libcint_grad4_pairs_init

    subroutine libcint_grad4_pairs_free(pairs)
        type(libcint_grad4_pairs_t), intent(inout) :: pairs
        call grad4_pairs_free(pairs%table)
    end subroutine libcint_grad4_pairs_free

    !> Any shells, with omega >= 0. Those above d take longer: they have no
    !> kernels and no place in the table of shell pairs.
    function libcint_grad4_supported(shls, bas, nbas, env) result(yes)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: nbas
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        logical :: yes
        yes = grad4_supported(env(1:LIBCINT_PTR_ENV_START))
    end function libcint_grad4_supported

    function libcint_2e_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e(4_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_sph

    !> Three-centre ERI, the (mu nu | P) of density fitting.  shls has four
    !> entries though only three centres contribute; the fourth is ignored.
    function libcint_3c2e_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e(3_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_cart

    function libcint_3c2e_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e(3_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_sph

    function libcint_2c2e_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e(2_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2c2e_cart

    function libcint_2c2e_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e(2_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2c2e_sph

    ! ========================================================================
    ! Optimizers.  The port has none; a null pointer is what every libcint
    ! entry point already reads as "no optimizer, use the general loop", so
    ! this is a supported state rather than a sentinel being abused.
    ! ========================================================================

    subroutine libcint_2e_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2e_cart_optimizer

    subroutine libcint_2e_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2e_sph_optimizer

    subroutine libcint_3c2e_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_3c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_3c2e_cart_optimizer

    subroutine libcint_3c2e_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_3c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_3c2e_sph_optimizer

    subroutine libcint_2c2e_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2c2e_cart_optimizer

    subroutine libcint_2c2e_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 0, 0, 0, 1, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2c2e_sph_optimizer

    subroutine libcint_2e_ip1_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2e_ip1_cart_optimizer

    subroutine libcint_2e_ip1_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2e_ip1_sph_optimizer

    subroutine libcint_3c2e_ip1_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_3c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_3c2e_ip1_cart_optimizer

    subroutine libcint_3c2e_ip1_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_3c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_3c2e_ip1_sph_optimizer

    subroutine libcint_3c2e_ip2_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 1, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_3c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_3c2e_ip2_cart_optimizer

    subroutine libcint_3c2e_ip2_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [0, 0, 1, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_3c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_3c2e_ip2_sph_optimizer

    subroutine libcint_2c2e_ip1_cart_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2c2e_ip1_cart_optimizer

    subroutine libcint_2c2e_ip1_sph_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 0, 0, 0, 1, 1, 1, 3]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2c2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2c2e_ip1_sph_optimizer

    subroutine libcint_2e_spsp1_optimizer(opt, atm, natm, bas, nbas, env)
        type(c_ptr), intent(out) :: opt
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        real(dp), intent(in) :: env(*)
        integer, parameter :: ng(0:7) = [1, 1, 0, 0, 2, 4, 1, 1]
        integer :: slot, nenv
        slot = opt_claim()
        nenv = env_extent_all(atm, natm, bas, nbas)
        call cint_all_2e_optimizer(opt_pool(slot), ng, atm, natm, bas, nbas, env(1:nenv))
        opt = c_loc(opt_pool(slot))
    end subroutine libcint_2e_spsp1_optimizer

    ! Find the pool slot by comparing C addresses, not by ASSOCIATED.  A
    ! pointer obtained from C_F_POINTER is not required to compare associated
    ! with the module target it happens to address, and nvfortran indeed says
    ! it is not: the slot would never be found, every free would be a silent
    ! no-op, and the pool would fill after LIBCINT_MAX_OPT optimizers.
    subroutine libcint_del_optimizer(opt)
        type(c_ptr), intent(inout) :: opt
        integer :: i
        if (c_associated(opt)) then
            do i = 1, LIBCINT_MAX_OPT
                if (c_associated(opt, c_loc(opt_pool(i)))) then
                    call cint_del_optimizer(opt_pool(i))
                    opt_taken(i) = .false.
                    exit
                end if
            end do
        end if
        opt = c_null_ptr
    end subroutine libcint_del_optimizer

    ! Point the workspace at the caller's optimizer for the duration of one
    ! call.  The C passes CINTOpt as an argument to every entry point; here it
    ! rides on the workspace, so the front door is where the two conventions
    ! meet.  A null or absent pointer means no optimizer, which is exactly
    ! what libcint's own API says a NULL CINTOpt means.
    subroutine ws_bind_opt(opt)
        type(c_ptr), intent(in), optional :: opt
        type(cint_opt_t), pointer :: p
        ws%opt => null()
        if (.not. present(opt)) return
        if (.not. c_associated(opt)) return
        call c_f_pointer(opt, p)
        ws%opt => p
    end subroutine ws_bind_opt

    ! The next free slot in the pool.  Serial by construction: an optimizer is
    ! built before the work that uses it, not during.
    integer function opt_claim() result(slot)
        integer :: i
        do i = 1, LIBCINT_MAX_OPT
            if (.not. opt_taken(i)) then
                opt_taken(i) = .true.
                slot = i
                return
            end if
        end do
        error stop "libcint_fortran: more than LIBCINT_MAX_OPT live optimizers"
    end function opt_claim

    ! env_extent bounds env from the shells a call names; an optimizer names
    ! none, so it needs the bound over every shell as well as every atom.
    pure function env_extent_all(atm, natm, bas, nbas) result(n)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip) :: n
        integer(ip) :: i, np, nc
        n = LIBCINT_PTR_ENV_START
        do i = 0, nbas - 1
            np = bas(LIBCINT_BAS_SLOTS*i + LIBCINT_NPRIM_OF - 1)
            nc = coeff_columns(bas, nbas, i)
            n = max(n, bas(LIBCINT_BAS_SLOTS*i + LIBCINT_PTR_EXP   - 1) + np)
            n = max(n, bas(LIBCINT_BAS_SLOTS*i + LIBCINT_PTR_COEFF - 1) + np*nc)
        end do
        do i = 0, natm - 1
            n = max(n, atm(LIBCINT_ATM_SLOTS*i + LIBCINT_PTR_COORD - 1) + 3_ip)
            n = max(n, atm(LIBCINT_ATM_SLOTS*i + LIBCINT_PTR_ZETA  - 1) + 2_ip)
        end do
    end function env_extent_all

    ! ========================================================================
    ! The derivative and spinor families.  These were stubs while they were
    ! D9 and D10 work; they run on the port now, like everything else here.
    ! ========================================================================

    function libcint_1e_ipnuc_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), di, dj, nenv
        logical :: hv
        ws%opt => null()
        fshls = 0; fshls(0) = shls(1); fshls(1) = shls(2)
        di = cint_cgto_cart(fshls(0), bas);    dj = cint_cgto_cart(fshls(1), bas)
        dims = [di, dj, 1, 1]
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int1e_ipnuc_cart(buf(1:di*dj*3), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_1e_ipnuc_cart

    function libcint_1e_ipnuc_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), di, dj, nenv
        logical :: hv
        ws%opt => null()
        fshls = 0; fshls(0) = shls(1); fshls(1) = shls(2)
        di = cint_cgto_spheric(fshls(0), bas); dj = cint_cgto_spheric(fshls(1), bas)
        dims = [di, dj, 1, 1]
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int1e_ipnuc_sph(buf(1:di*dj*3), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_1e_ipnuc_sph

    function libcint_1e_iprinv_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), di, dj, nenv
        logical :: hv
        ws%opt => null()
        fshls = 0; fshls(0) = shls(1); fshls(1) = shls(2)
        di = cint_cgto_cart(fshls(0), bas);    dj = cint_cgto_cart(fshls(1), bas)
        dims = [di, dj, 1, 1]
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int1e_iprinv_cart(buf(1:di*dj*3), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_1e_iprinv_cart

    function libcint_1e_iprinv_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), di, dj, nenv
        logical :: hv
        ws%opt => null()
        fshls = 0; fshls(0) = shls(1); fshls(1) = shls(2)
        di = cint_cgto_spheric(fshls(0), bas); dj = cint_cgto_spheric(fshls(1), bas)
        dims = [di, dj, 1, 1]
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int1e_iprinv_sph(buf(1:di*dj*3), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_1e_iprinv_sph

    function libcint_2e_ip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_ip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2e_ip1_cart

    function libcint_2e_ip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_ip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2e_ip1_sph

    function libcint_3c2e_ip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(3)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 3
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 3_ip, atm, natm, bas, nbas)
        hv = int3c2e_ip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_3c2e_ip1_cart

    function libcint_3c2e_ip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(3)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 3
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 3_ip, atm, natm, bas, nbas)
        hv = int3c2e_ip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_3c2e_ip1_sph

    function libcint_3c2e_ip2_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(3)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 3
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 3_ip, atm, natm, bas, nbas)
        hv = int3c2e_ip2_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_3c2e_ip2_cart

    function libcint_3c2e_ip2_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(3)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 3
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 3_ip, atm, natm, bas, nbas)
        hv = int3c2e_ip2_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_3c2e_ip2_sph

    function libcint_2c2e_ip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 2
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int2c2e_ip1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2c2e_ip1_cart

    function libcint_2c2e_ip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 2
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int2c2e_ip1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2c2e_ip1_sph

    ! A subroutine, not a function, because that is what the C-backed
    ! libcint_fortran declares.  A caller writing `call libcint_1e_spnucsp(...)`
    ! has to compile against either backend, and it did not.
    subroutine libcint_1e_spnucsp(buf, shls, atm, natm, bas, nbas, env)
        complex(zp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(2)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer :: dims(0:3), fshls(0:3), di, dj, nenv
        logical :: hv
        ws%opt => null()
        fshls = 0; fshls(0) = shls(1); fshls(1) = shls(2)
        di = cint_cgto_spinor(fshls(0), bas); dj = cint_cgto_spinor(fshls(1), bas)
        dims = [di, dj, 1, 1]
        nenv = env_extent(shls, 2_ip, atm, natm, bas, nbas)
        hv = int1e_spnucsp_spinor(buf(1:di*dj), dims, fshls, atm, natm, bas, nbas, &
                                  env(1:nenv), ws)
    end subroutine libcint_1e_spnucsp

    subroutine libcint_2e_spsp1(buf, shls, atm, natm, bas, nbas, env, opt)
        complex(zp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        call ws_bind_opt(opt)
        fshls = 0; dims = 1
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spinor(fshls(i-1), bas)
        end do
        n = product(dims)
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_spsp1_spinor(buf(1:n), dims, fshls, atm, natm, bas, nbas, &
                                env(1:nenv), ws)
    end subroutine libcint_2e_spsp1

    ! ========================================================================
    ! Multipoles, the point-charge field, and second derivatives.
    !
    ! The same integrals cint_c_abi exports under libcint's C names, here so a
    ! Fortran caller reaches them the way it reaches the overlap: (SLOTS, *)
    ! tables, no c_loc, the output shape derived from the shells.
    !
    ! r, rr and rrr are expanded about env(PTR_COMMON_ORIG); drinv, ipiprinv and
    ! iprinvip about env(PTR_RINV_ORIG).  Those are libcint's 0-based offsets,
    ! so a Fortran caller writes env(LIBCINT_PTR_COMMON_ORIG + 1) -- unlike the
    ! atm and bas column constants, which are already 1-based.
    !
    ! Components run slowest, one di*dj block each.  irp is <i| r nabla |j>,
    ! the nuclear derivative of the dipole: the nabla index varies fastest.
    ! ========================================================================

    function libcint_1e_r_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_R, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_r_cart

    function libcint_1e_r_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_R, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_r_sph

    function libcint_1e_rr_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_RR, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_rr_cart

    function libcint_1e_rr_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_RR, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_rr_sph

    function libcint_1e_rrr_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_RRR, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_rrr_cart

    function libcint_1e_rrr_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_RRR, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_rrr_sph

    function libcint_1e_irp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IRP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_irp_cart

    function libcint_1e_irp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IRP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_irp_sph

    ! ---- magnetic: gauge-including orbitals and nuclear moments -----------
    !
    ! Each is the real matrix multiplying i, with libcint's sign and
    ! libcint's component order.  The three that carry 1/r read its origin
    ! from env(LIBCINT_PTR_RINV_ORIG + 1 : + 3), as iprinv does.  None is
    ! symmetric: igovlp, ignuc and prinvxp are antisymmetric, the rest
    ! neither, so a caller computes both (i, j) and (j, i).
    function libcint_1e_igovlp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IGOVLP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_igovlp_cart

    function libcint_1e_igovlp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IGOVLP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_igovlp_sph

    function libcint_1e_igkin_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IGKIN, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_igkin_cart

    function libcint_1e_igkin_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IGKIN, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_igkin_sph

    function libcint_1e_ignuc_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IGNUC, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ignuc_cart

    function libcint_1e_ignuc_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IGNUC, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ignuc_sph

    function libcint_1e_giao_irjxp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_GIAO_IRJXP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_giao_irjxp_cart

    function libcint_1e_giao_irjxp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_GIAO_IRJXP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_giao_irjxp_sph

    function libcint_1e_giao_a11part_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_GIAO_A11PART, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_giao_a11part_cart

    function libcint_1e_giao_a11part_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_GIAO_A11PART, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_giao_a11part_sph

    function libcint_1e_a01gp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_A01GP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_a01gp_cart

    function libcint_1e_a01gp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_A01GP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_a01gp_sph

    function libcint_1e_prinvxp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_PRINVXP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_prinvxp_cart

    function libcint_1e_prinvxp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_PRINVXP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_prinvxp_sph

    ! ---- relativistic: X2C and the spin-orbit operator --------------------
    !
    ! libcint's sign and component order, which PySCF's X2C and spin-orbit
    ! code are written against.  The nuclear potential V is summed over every
    ! atom in `atm`, with each atom's nuclear model, as nuc is.  pnucp is
    ! symmetric; pnucxp, three components (x, y, z) of the cross product, is
    ! antisymmetric, so a caller computes both (i, j) and (j, i) or fills one
    ! triangle by antisymmetry.
    function libcint_1e_pnucp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_PNUCP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_pnucp_cart

    function libcint_1e_pnucp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_PNUCP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_pnucp_sph

    function libcint_1e_pnucxp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_PNUCXP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_pnucxp_cart

    function libcint_1e_pnucxp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_PNUCXP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_pnucxp_sph

    ! The first derivatives of p.Vp for the X2C gradient, three components
    ! each with nabla on the bra, libcint's sign.  ippnucp sums over every
    ! nucleus, as pnucp does; ipprinvp is the operator p.(1/|r - C|)p about
    ! the origin C in env(PTR_RINV_ORIG), unscaled by any charge, as iprinv is.
    function libcint_1e_ippnucp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPPNUCP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ippnucp_cart

    function libcint_1e_ippnucp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPPNUCP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ippnucp_sph

    function libcint_1e_ipprinvp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPPRINVP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipprinvp_cart

    function libcint_1e_ipprinvp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPPRINVP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipprinvp_sph

    ! (g i j|k l): the two-electron integral differentiated through the
    ! gauge factor of the first pair.  Three components, the field's.
    ! Antisymmetric in (i, j) and symmetric in (k, l).
    function libcint_2e_ig1_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        ws%opt => null()
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_ig1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2e_ig1_cart

    ! (g i j|k l): the two-electron integral differentiated through the
    ! gauge factor of the first pair.  Three components, the field's.
    ! Antisymmetric in (i, j) and symmetric in (k, l).
    function libcint_2e_ig1_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        ws%opt => null()
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_ig1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2e_ig1_sph

    ! (p i x V p j | k l): the two-electron spin-orbit integral, V the
    ! electron-electron Coulomb operator of the first pair.  Three components
    ! of the cross product.  Antisymmetric in (i, j) and symmetric in (k, l).
    function libcint_2e_p1vxp1_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        ws%opt => null()
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_cart(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_p1vxp1_cart(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2e_p1vxp1_cart

    ! (p i x V p j | k l): the two-electron spin-orbit integral, V the
    ! electron-electron Coulomb operator of the first pair.  Three components
    ! of the cross product.  Antisymmetric in (i, j) and symmetric in (k, l).
    function libcint_2e_p1vxp1_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out), target :: buf(*)
        integer(ip), intent(in), target :: shls(4)
        integer(ip), intent(in), target :: atm(0:LIBCINT_ATM_SLOTS*natm - 1)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in), target :: bas(0:LIBCINT_BAS_SLOTS*nbas - 1)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in), target :: env(*)
        integer(ip) :: ret
        integer :: dims(0:3), fshls(0:3), i, n, nenv
        logical :: hv
        ws%opt => null()
        do i = 1, 4
            fshls(i-1) = shls(i)
            dims(i-1) = cint_cgto_spheric(fshls(i-1), bas)
        end do
        n = product(dims) * 3
        nenv = env_extent(shls, 4_ip, atm, natm, bas, nbas)
        hv = int2e_p1vxp1_sph(buf(1:n), dims, fshls, atm, natm, bas, nbas, env(1:nenv), ws)
        ret = merge(1_ip, 0_ip, hv)
    end function libcint_2e_p1vxp1_sph

    function libcint_1e_drinv_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_DRINV, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_drinv_cart

    function libcint_1e_drinv_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_DRINV, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_drinv_sph

    function libcint_1e_ipipovlp_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPOVLP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipovlp_cart

    function libcint_1e_ipipovlp_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPOVLP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipovlp_sph

    function libcint_1e_ipovlpip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPOVLPIP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipovlpip_cart

    function libcint_1e_ipovlpip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPOVLPIP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipovlpip_sph

    function libcint_1e_ipipkin_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPKIN, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipkin_cart

    function libcint_1e_ipipkin_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPKIN, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipkin_sph

    function libcint_1e_ipkinip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPKINIP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipkinip_cart

    function libcint_1e_ipkinip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPKINIP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipkinip_sph

    function libcint_1e_ipipnuc_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPNUC, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipnuc_cart

    function libcint_1e_ipipnuc_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPNUC, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipnuc_sph

    function libcint_1e_ipnucip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPNUCIP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipnucip_cart

    function libcint_1e_ipnucip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPNUCIP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipnucip_sph

    function libcint_1e_ipiprinv_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPRINV, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipiprinv_cart

    function libcint_1e_ipiprinv_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPRINV, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipiprinv_sph

    function libcint_1e_iprinvip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPRINVIP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_iprinvip_cart

    function libcint_1e_iprinvip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPRINVIP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_iprinvip_sph

    ! The third derivatives of 1/|r - C| about the origin C in
    ! env(PTR_RINV_ORIG), unscaled by any charge: (nabla nabla nabla i|1/r_C|j)
    ! and (nabla nabla i|1/r_C|nabla j).  27 components, the last nabla
    ! fastest: a, b, c in the order they are written is 9*(a-1)+3*(b-1)+c.
    function libcint_1e_ipipiprinv_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPIPRINV, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipiprinv_cart

    function libcint_1e_ipipiprinv_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPIPRINV, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipipiprinv_sph

    function libcint_1e_ipiprinvip_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPRINVIP, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipiprinvip_cart

    function libcint_1e_ipiprinvip_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e(K_IPIPRINVIP, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_ipiprinvip_sph

    function libcint_1e_grids_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e_grids(.true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_grids_cart

    function libcint_1e_grids_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run1e_grids(.false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_1e_grids_sph

    function libcint_4c1e_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run4c1e(1, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_4c1e_cart

    function libcint_4c1e_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run4c1e(1, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_4c1e_sph

    function libcint_4c1e_ip1_cart(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run4c1e(3, .true., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_4c1e_ip1_cart

    function libcint_4c1e_ip1_sph(buf, shls, atm, natm, bas, nbas, env) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip) :: ret
        ret = run4c1e(3, .false., buf, shls, atm, natm, bas, nbas, env)
    end function libcint_4c1e_ip1_sph

    function libcint_1e_points_cart(buf, shls, atm, natm, bas, nbas, env, &
                                    npt, xyz, a, rank, w) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip), intent(in) :: npt, rank
        real(dp), intent(in) :: xyz(3, npt), a(npt)
        real(dp), intent(in) :: w(libcint_1e_points_ncomp(rank), npt)
        integer(ip) :: ret
        ret = run1e_points(POINTS_MATRIX, .true., shls, atm, natm, bas, nbas, env, &
                           npt, xyz, a, rank, buf=buf, w=w)
    end function libcint_1e_points_cart

    function libcint_1e_points_sph(buf, shls, atm, natm, bas, nbas, env, &
                                   npt, xyz, a, rank, w) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip), intent(in) :: npt, rank
        real(dp), intent(in) :: xyz(3, npt), a(npt)
        real(dp), intent(in) :: w(libcint_1e_points_ncomp(rank), npt)
        integer(ip) :: ret
        ret = run1e_points(POINTS_MATRIX, .false., shls, atm, natm, bas, nbas, env, &
                           npt, xyz, a, rank, buf=buf, w=w)
    end function libcint_1e_points_sph

    function libcint_1e_points_pot_cart(pot, dens, shls, atm, natm, bas, nbas, env, &
                                        npt, xyz, a, rank) result(ret)
        real(dp), intent(in) :: dens(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip), intent(in) :: npt, rank
        real(dp), intent(in) :: xyz(3, npt), a(npt)
        real(dp), intent(inout) :: pot(libcint_1e_points_ncomp(rank), npt)
        integer(ip) :: ret
        ret = run1e_points(POINTS_POT, .true., shls, atm, natm, bas, nbas, env, &
                           npt, xyz, a, rank, dens=dens, pot=pot)
    end function libcint_1e_points_pot_cart

    function libcint_1e_points_pot_sph(pot, dens, shls, atm, natm, bas, nbas, env, &
                                       npt, xyz, a, rank) result(ret)
        real(dp), intent(in) :: dens(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip), intent(in) :: npt, rank
        real(dp), intent(in) :: xyz(3, npt), a(npt)
        real(dp), intent(inout) :: pot(libcint_1e_points_ncomp(rank), npt)
        integer(ip) :: ret
        ret = run1e_points(POINTS_POT, .false., shls, atm, natm, bas, nbas, env, &
                           npt, xyz, a, rank, dens=dens, pot=pot)
    end function libcint_1e_points_pot_sph

    function libcint_1e_points_grad_cart(gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, &
                                         npt, xyz, a, rank, w) result(ret)
        real(dp), intent(inout) :: gi(3), gj(3)
        real(dp), intent(in) :: dens(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip), intent(in) :: npt, rank
        real(dp), intent(in) :: xyz(3, npt), a(npt)
        real(dp), intent(inout) :: gpt(3, npt)
        real(dp), intent(in) :: w(libcint_1e_points_ncomp(rank), npt)
        integer(ip) :: ret
        ret = run1e_points(POINTS_GRAD, .true., shls, atm, natm, bas, nbas, env, &
                           npt, xyz, a, rank, dens=dens, w=w, gi=gi, gj=gj, gpt=gpt)
    end function libcint_1e_points_grad_cart

    function libcint_1e_points_grad_sph(gi, gj, gpt, dens, shls, atm, natm, bas, nbas, env, &
                                        npt, xyz, a, rank, w) result(ret)
        real(dp), intent(inout) :: gi(3), gj(3)
        real(dp), intent(in) :: dens(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        integer(ip), intent(in) :: npt, rank
        real(dp), intent(in) :: xyz(3, npt), a(npt)
        real(dp), intent(inout) :: gpt(3, npt)
        real(dp), intent(in) :: w(libcint_1e_points_ncomp(rank), npt)
        integer(ip) :: ret
        ret = run1e_points(POINTS_GRAD, .false., shls, atm, natm, bas, nbas, env, &
                           npt, xyz, a, rank, dens=dens, w=w, gi=gi, gj=gj, gpt=gpt)
    end function libcint_1e_points_grad_sph

    function libcint_1e_moments_cart(buf, shls, atm, natm, bas, nbas, env, c, lmax) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        real(dp), intent(in) :: c(3)
        integer(ip), intent(in) :: lmax
        integer(ip) :: ret
        ret = run1e_moments(.true., buf, shls, atm, natm, bas, nbas, env, c, lmax)
    end function libcint_1e_moments_cart

    function libcint_1e_moments_sph(buf, shls, atm, natm, bas, nbas, env, c, lmax) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        real(dp), intent(in) :: c(3)
        integer(ip), intent(in) :: lmax
        integer(ip) :: ret
        ret = run1e_moments(.false., buf, shls, atm, natm, bas, nbas, env, c, lmax)
    end function libcint_1e_moments_sph

    ! The overlap and the kinetic energy in quadruple precision, from the
    ! exact values of the doubles in env.  libcint_quad is the sixteen bytes of
    ! a binary128: transfer(buf(k), 0.0_real128) where the compiler has it.
    subroutine libcint_1e_ovlp_quad_cart(buf, shls, atm, natm, bas, nbas, env)
        type(libcint_quad), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, natm)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, nbas)
        real(dp), intent(in) :: env(*)
        call int1e_ovlp_quad_cart(buf, shls, atm, bas, env)
    end subroutine libcint_1e_ovlp_quad_cart

    subroutine libcint_1e_ovlp_quad_sph(buf, shls, atm, natm, bas, nbas, env)
        type(libcint_quad), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, natm)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, nbas)
        real(dp), intent(in) :: env(*)
        call int1e_ovlp_quad_sph(buf, shls, atm, bas, env)
    end subroutine libcint_1e_ovlp_quad_sph

    subroutine libcint_1e_kin_quad_cart(buf, shls, atm, natm, bas, nbas, env)
        type(libcint_quad), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, natm)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, nbas)
        real(dp), intent(in) :: env(*)
        call int1e_kin_quad_cart(buf, shls, atm, bas, env)
    end subroutine libcint_1e_kin_quad_cart

    subroutine libcint_1e_kin_quad_sph(buf, shls, atm, natm, bas, nbas, env)
        type(libcint_quad), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: natm, nbas
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, natm)
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, nbas)
        real(dp), intent(in) :: env(*)
        call int1e_kin_quad_sph(buf, shls, atm, bas, env)
    end subroutine libcint_1e_kin_quad_sph

    function libcint_2e_ipip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_hess(K2_IPIP1, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_ipip1_cart

    function libcint_2e_ipip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_hess(K2_IPIP1, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_ipip1_sph

    function libcint_2e_ipvip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_hess(K2_IPVIP1, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_ipvip1_cart

    function libcint_2e_ipvip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_hess(K2_IPVIP1, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_ipvip1_sph

    function libcint_2e_ip1ip2_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_hess(K2_IP1IP2, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_ip1ip2_cart

    function libcint_2e_ip1ip2_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(4)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run2e_hess(K2_IP1IP2, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2e_ip1ip2_sph

    function libcint_3c2e_ipip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IPIP1, 3_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ipip1_cart

    function libcint_3c2e_ipip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IPIP1, 3_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ipip1_sph

    function libcint_3c2e_ipvip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IPVIP1, 3_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ipvip1_cart

    function libcint_3c2e_ipvip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IPVIP1, 3_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ipvip1_sph

    function libcint_3c2e_ip1ip2_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IP1IP2, 3_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ip1ip2_cart

    function libcint_3c2e_ip1ip2_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IP1IP2, 3_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ip1ip2_sph

    function libcint_3c2e_ipip2_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IPIP2, 3_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ipip2_cart

    function libcint_3c2e_ipip2_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(3)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K3_IPIP2, 3_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_3c2e_ipip2_sph

    function libcint_2c2e_ipip1_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K2C_IPIP1, 2_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2c2e_ipip1_cart

    function libcint_2c2e_ipip1_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K2C_IPIP1, 2_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2c2e_ipip1_sph

    function libcint_2c2e_ip1ip2_cart(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K2C_IP1IP2, 2_ip, .true., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2c2e_ip1ip2_cart

    function libcint_2c2e_ip1ip2_sph(buf, shls, atm, natm, bas, nbas, env, opt) result(ret)
        real(dp), intent(out) :: buf(*)
        integer(ip), intent(in) :: shls(2)
        integer(ip), intent(in) :: atm(LIBCINT_ATM_SLOTS, *)
        integer(ip), intent(in) :: natm
        integer(ip), intent(in) :: bas(LIBCINT_BAS_SLOTS, *)
        integer(ip), intent(in) :: nbas
        real(dp), intent(in) :: env(*)
        type(c_ptr), intent(in), optional :: opt
        integer(ip) :: ret
        ret = run_fit_hess(K2C_IP1IP2, 2_ip, .false., buf, shls, atm, natm, bas, nbas, env, opt)
    end function libcint_2c2e_ip1ip2_sph

end module libcint_fortran
