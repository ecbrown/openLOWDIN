! Copyright (C) 2026 Eric C. Brown
! Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE).
!!******************************************************************************
!!  This code is part of LOWDIN Quantum chemistry package
!!
!!  this program has been developed under direction of:
!!
!!  Prof. A REYES' Lab. Universidad Nacional de Colombia
!!    http://www.qcc.unal.edu.co
!!  Prof. R. FLORES' Lab. Universidad de Guadalajara
!!    http://www.cucei.udg.mx/~robertof
!!
!!    Todos los derechos reservados, 2013
!!
!!******************************************************************************

!>
!! @brief Canonical 14-group AIM HDF5 v1.0 (.aimh5) exporter with
!!        /multicomponent/species_<s> and ea_2rdm support.
!!
module AimH5Exporter_
  use, intrinsic :: iso_c_binding
  use AimStateBuilder_
  implicit none

  public :: &
    AimH5Exporter_isEnabled, &
    AimH5Exporter_writeFile, &
    AimH5Exporter_exportDefault, &
    AimH5Exporter_autoExportFromEnv

  private

  interface
    function openlowdin_aim_h5_is_enabled() bind(C, name="openlowdin_aim_h5_is_enabled")
      import :: c_int32_t
      integer(c_int32_t) :: openlowdin_aim_h5_is_enabled
    end function openlowdin_aim_h5_is_enabled

    function openlowdin_aim_h5_doc_create( &
        title, model, energy_hartree, virial_ratio, net_charge, n_electrons, &
        n_alpha, n_beta, multiplicity, xc_tier, pair_density_unavailable, no_exchange, &
        n_atoms, atomic_Z, atom_xyz, has_electrons, n_e_prims, e_prim_ctr_1based, &
        e_prim_lxyz, e_prim_exp, n_e_shell_records, n_e_shell_prims, e_shell_ctr_1based, &
        e_shell_l, e_shell_cart, e_shell_group, e_shell_normalized, e_shell_offsets, &
        e_shell_exp, e_shell_coeff, separate_e_spin_shells, n_beta_shell_records, n_beta_shell_prims, &
        beta_shell_ctr_1based, beta_shell_l, beta_shell_cart, beta_shell_group, beta_shell_normalized, &
        beta_shell_offsets, beta_shell_exp, beta_shell_coeff, &
        n_e_mo, e_mo_occ, e_mo_energy, e_mo_spin, e_mo_prim_c) &
        bind(C, name="openlowdin_aim_h5_doc_create")
      import :: c_ptr, c_char, c_double, c_int32_t
      character(kind=c_char), intent(in) :: title(*)
      character(kind=c_char), intent(in) :: model(*)
      real(c_double), value :: energy_hartree, virial_ratio, net_charge, n_electrons
      integer(c_int32_t), value :: n_alpha, n_beta, multiplicity, xc_tier
      integer(c_int32_t), value :: pair_density_unavailable, no_exchange
      integer(c_int32_t), value :: n_atoms, has_electrons, n_e_prims, n_e_shell_records, n_e_shell_prims
      integer(c_int32_t), value :: separate_e_spin_shells, n_beta_shell_records, n_beta_shell_prims, n_e_mo
      type(c_ptr), value :: atomic_Z, atom_xyz
      type(c_ptr), value :: e_prim_ctr_1based, e_prim_lxyz, e_prim_exp
      type(c_ptr), value :: e_shell_ctr_1based, e_shell_l, e_shell_cart, e_shell_group
      type(c_ptr), value :: e_shell_normalized, e_shell_offsets, e_shell_exp, e_shell_coeff
      type(c_ptr), value :: beta_shell_ctr_1based, beta_shell_l, beta_shell_cart, beta_shell_group
      type(c_ptr), value :: beta_shell_normalized, beta_shell_offsets, beta_shell_exp, beta_shell_coeff
      type(c_ptr), value :: e_mo_occ, e_mo_energy, e_mo_spin, e_mo_prim_c
      type(c_ptr) :: openlowdin_aim_h5_doc_create
    end function openlowdin_aim_h5_doc_create

    function openlowdin_aim_h5_doc_set_active_2rdm(doc_ptr, n_active, rdm2) &
        bind(C, name="openlowdin_aim_h5_doc_set_active_2rdm")
      import :: c_ptr, c_int32_t
      type(c_ptr), value :: doc_ptr, rdm2
      integer(c_int32_t), value :: n_active
      integer(c_int32_t) :: openlowdin_aim_h5_doc_set_active_2rdm
    end function openlowdin_aim_h5_doc_set_active_2rdm

    function openlowdin_aim_h5_doc_set_state_1rdm(doc_ptr, dimension, state_index, kind, rdm1) &
        bind(C, name="openlowdin_aim_h5_doc_set_state_1rdm")
      import :: c_ptr, c_char, c_int32_t
      type(c_ptr), value :: doc_ptr, rdm1
      integer(c_int32_t), value :: dimension, state_index
      character(kind=c_char), intent(in) :: kind(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_set_state_1rdm
    end function openlowdin_aim_h5_doc_set_state_1rdm

    function openlowdin_aim_h5_doc_add_species( &
        doc_ptr, symbol, statistics, mass_me, charge, spin, n_particles, &
        n_prims, prim_xyz, prim_lxyz, prim_exp, n_orb, mo_occ, mo_prim_c, &
        n_shell_records, n_shell_prims, shell_ctr_1based, shell_l, shell_cart, shell_group, &
        shell_normalized, shell_offsets, shell_exp, shell_coeff, &
        has_ea_2rdm, ea_n_e_orb, ea_n_sp_orb, gamma_ea) &
        bind(C, name="openlowdin_aim_h5_doc_add_species")
      import :: c_ptr, c_char, c_double, c_int32_t
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: symbol(*)
      character(kind=c_char), intent(in) :: statistics(*)
      real(c_double), value :: mass_me, charge, spin, n_particles
      integer(c_int32_t), value :: n_prims, n_orb, n_shell_records, n_shell_prims
      integer(c_int32_t), value :: has_ea_2rdm, ea_n_e_orb, ea_n_sp_orb
      type(c_ptr), value :: prim_xyz, prim_lxyz, prim_exp
      type(c_ptr), value :: shell_ctr_1based, shell_l, shell_cart, shell_group, shell_normalized
      type(c_ptr), value :: shell_offsets, shell_exp, shell_coeff
      type(c_ptr), value :: mo_occ, mo_prim_c, gamma_ea
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_species
    end function openlowdin_aim_h5_doc_add_species

    function openlowdin_aim_h5_doc_add_rdm_state( &
        doc_ptr, state_id, has_native_root, native_root, root_index_base, root_resolved, has_ensemble_id, ensemble_id, &
        has_ensemble_member, ensemble_member, has_multiplicity, multiplicity, has_spin_projection, spin_projection, &
        has_energy, energy, has_ensemble_weight, ensemble_weight, solved, converged, selected, &
        producer, method, symmetry, spin_sector, label, ensemble_label, data_status) &
        bind(C, name="openlowdin_aim_h5_doc_add_rdm_state")
      import :: c_ptr, c_char, c_int32_t, c_int64_t, c_double
      type(c_ptr), value :: doc_ptr
      integer(c_int64_t), value :: state_id, native_root, ensemble_id
      integer(c_int32_t), value :: has_native_root, root_index_base, root_resolved, has_ensemble_id, has_ensemble_member
      integer(c_int32_t), value :: ensemble_member, has_multiplicity, multiplicity, has_spin_projection
      integer(c_int32_t), value :: has_energy, has_ensemble_weight, solved, converged, selected
      real(c_double), value :: spin_projection, energy, ensemble_weight
      character(kind=c_char), intent(in) :: producer(*), method(*), symmetry(*), spin_sector(*)
      character(kind=c_char), intent(in) :: label(*), ensemble_label(*), data_status(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_rdm_state
    end function openlowdin_aim_h5_doc_add_rdm_state

    function openlowdin_aim_h5_doc_add_rdm_link( &
        doc_ptr, state_id, record_id, rank, wfx_ordinal, density_kind, storage) &
        bind(C, name="openlowdin_aim_h5_doc_add_rdm_link")
      import :: c_ptr, c_char, c_int32_t, c_int64_t
      type(c_ptr), value :: doc_ptr
      integer(c_int64_t), value :: state_id, record_id, rank
      integer(c_int32_t), value :: wfx_ordinal
      character(kind=c_char), intent(in) :: density_kind(*), storage(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_rdm_link
    end function openlowdin_aim_h5_doc_add_rdm_link

    function openlowdin_aim_h5_doc_add_rdm_basis_root(doc_ptr, basis_id, n_functions) &
        bind(C, name="openlowdin_aim_h5_doc_add_rdm_basis_root")
      import :: c_ptr, c_char, c_int32_t, c_int64_t
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: basis_id(*)
      integer(c_int64_t), value :: n_functions
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_rdm_basis_root
    end function openlowdin_aim_h5_doc_add_rdm_basis_root

    function openlowdin_aim_h5_doc_add_rdm_tensor( &
        doc_ptr, record_id, state_id, rank, density_kind, normalization, basis_scope, representation, &
        index_convention, source_index_convention, metric_convention, label, &
        species0, basis0, spin0, dimension0, species1, basis1, spin1, dimension1, &
        species2, basis2, spin2, dimension2, species3, basis3, spin3, dimension3, &
        has_source_axis_permutation, permutation0, permutation1, permutation2, permutation3, &
        value_count, real_values, has_trace, trace_real, trace_imag, has_expected_trace, &
        expected_trace_real, expected_trace_imag, trace_tolerance, trace_verified) &
        bind(C, name="openlowdin_aim_h5_doc_add_rdm_tensor")
      import :: c_ptr, c_char, c_int32_t, c_int64_t, c_double
      type(c_ptr), value :: doc_ptr, real_values
      integer(c_int64_t), value :: record_id, state_id, rank
      character(kind=c_char), intent(in) :: density_kind(*), normalization(*), basis_scope(*), representation(*)
      character(kind=c_char), intent(in) :: index_convention(*), source_index_convention(*)
      character(kind=c_char), intent(in) :: metric_convention(*), label(*)
      character(kind=c_char), intent(in) :: species0(*), basis0(*), spin0(*)
      character(kind=c_char), intent(in) :: species1(*), basis1(*), spin1(*)
      character(kind=c_char), intent(in) :: species2(*), basis2(*), spin2(*)
      character(kind=c_char), intent(in) :: species3(*), basis3(*), spin3(*)
      integer(c_int64_t), value :: dimension0, dimension1, dimension2, dimension3
      integer(c_int32_t), value :: has_source_axis_permutation, has_trace, has_expected_trace, trace_verified
      integer(c_int64_t), value :: permutation0, permutation1, permutation2, permutation3, value_count
      real(c_double), value :: trace_real, trace_imag, expected_trace_real, expected_trace_imag, trace_tolerance
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_rdm_tensor
    end function openlowdin_aim_h5_doc_add_rdm_tensor

    function openlowdin_aim_h5_doc_add_rdm_coverage( &
        doc_ptr, state_id, rank, species0, species1, species2, density_kind, coverage_status, reason) &
        bind(C, name="openlowdin_aim_h5_doc_add_rdm_coverage")
      import :: c_ptr, c_char, c_int32_t, c_int64_t
      type(c_ptr), value :: doc_ptr
      integer(c_int64_t), value :: state_id, rank
      character(kind=c_char), intent(in) :: species0(*), species1(*), species2(*)
      character(kind=c_char), intent(in) :: density_kind(*), coverage_status(*), reason(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_rdm_coverage
    end function openlowdin_aim_h5_doc_add_rdm_coverage

    function openlowdin_aim_h5_doc_add_operator_text(doc_ptr, key, value) &
        bind(C, name="openlowdin_aim_h5_doc_add_operator_text")
      import :: c_ptr, c_char, c_int32_t
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: key(*), value(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_operator_text
    end function openlowdin_aim_h5_doc_add_operator_text

    function openlowdin_aim_h5_doc_add_operator_species( &
        doc_ptr, index, symbol, kind, mass_me, charge, spin, statistics, n_particles, spin_sector, &
        n_alpha, n_beta, n_ref, ref_centres) &
        bind(C, name="openlowdin_aim_h5_doc_add_operator_species")
      import :: c_ptr, c_char, c_int32_t, c_double
      type(c_ptr), value :: doc_ptr, ref_centres
      integer(c_int32_t), value :: index, n_alpha, n_beta, n_ref
      character(kind=c_char), intent(in) :: symbol(*), kind(*), statistics(*), spin_sector(*)
      real(c_double), value :: mass_me, charge, spin, n_particles
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_operator_species
    end function openlowdin_aim_h5_doc_add_operator_species

    function openlowdin_aim_h5_doc_set_reference_centres(doc_ptr, n, centre, species, particle) &
        bind(C, name="openlowdin_aim_h5_doc_set_reference_centres")
      import :: c_ptr, c_int32_t
      type(c_ptr), value :: doc_ptr, centre, species, particle
      integer(c_int32_t), value :: n
      integer(c_int32_t) :: openlowdin_aim_h5_doc_set_reference_centres
    end function openlowdin_aim_h5_doc_set_reference_centres

    function openlowdin_aim_h5_doc_set_native_terms(doc_ptr, state, identity, n, names, values) &
        bind(C, name="openlowdin_aim_h5_doc_set_native_terms")
      import :: c_ptr, c_char, c_int32_t, c_double
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: state(*), identity(*)
      integer(c_int32_t), value :: n
      character(kind=c_char), intent(in) :: names(*)
      real(c_double), intent(in) :: values(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_set_native_terms
    end function openlowdin_aim_h5_doc_set_native_terms

    function openlowdin_aim_h5_doc_set_energy_components( &
        doc_ptr, state, identity, n, classes, species_a, species_b, values) &
        bind(C, name="openlowdin_aim_h5_doc_set_energy_components")
      import :: c_ptr, c_char, c_int32_t, c_double
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: state(*), identity(*)
      integer(c_int32_t), value :: n
      character(kind=c_char), intent(in) :: classes(*), species_a(*), species_b(*)
      real(c_double), intent(in) :: values(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_set_energy_components
    end function openlowdin_aim_h5_doc_set_energy_components

    function openlowdin_aim_h5_doc_write(doc_ptr, out_path) &
        bind(C, name="openlowdin_aim_h5_doc_write")
      import :: c_ptr, c_char, c_int32_t
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: out_path(*)
      integer(c_int32_t) :: openlowdin_aim_h5_doc_write
    end function openlowdin_aim_h5_doc_write

    subroutine openlowdin_aim_h5_doc_destroy(doc_ptr) &
        bind(C, name="openlowdin_aim_h5_doc_destroy")
      import :: c_ptr
      type(c_ptr), value :: doc_ptr
    end subroutine openlowdin_aim_h5_doc_destroy
  end interface

contains

  logical function AimH5Exporter_isEnabled() result(enabled)
    implicit none
    enabled = (openlowdin_aim_h5_is_enabled() /= 0_c_int32_t)
  end function AimH5Exporter_isEnabled

  subroutine AimH5Exporter_writeFile(state, path, statusOut)
    implicit none
    type(AimExportState), intent(in), target :: state
    character(*), intent(in) :: path
    integer, intent(out), optional :: statusOut

    type(c_ptr) :: doc
    type(c_ptr) :: pAtomZ, pAtomXYZ
    type(c_ptr) :: pECtr, pELXYZ, pEExp, pEShellCtr, pEShellL, pEShellCart, pEShellGroup
    type(c_ptr) :: pEShellNorm, pEShellOffsets, pEShellExp, pEShellCoeff
    type(c_ptr) :: pEBShellCtr, pEBShellL, pEBShellCart, pEBShellGroup, pEBShellNorm
    type(c_ptr) :: pEBShellOffsets, pEBShellExp, pEBShellCoeff, pEOcc, pEEne, pESpin, pEC
    type(c_ptr) :: pSXYZ, pSLXYZ, pSExp, pSShellCtr, pSShellL, pSShellCart, pSShellGroup
    type(c_ptr) :: pSShellNorm, pSShellOffsets, pSShellExp, pSShellCoeff, pSOcc, pSC, pGEA
    integer(c_int32_t) :: rc, hasE, pairUnavail, noExch, hasEA
    real(c_double) :: netCharge
    integer :: s, i

    if (present(statusOut)) statusOut = 0
    if (.not. AimH5Exporter_isEnabled()) then
      if (present(statusOut)) statusOut = -1
      return
    end if
    if (state%refused) then
      if (present(statusOut)) statusOut = -3
      return
    end if

    netCharge = real(state%netCharge, c_double)

    pAtomZ = c_null_ptr
    pAtomXYZ = c_null_ptr
    if (state%nAtoms > 0) then
      pAtomZ = c_loc(state%atomicZ(1))
      pAtomXYZ = c_loc(state%atomXYZ(1, 1))
    end if

    hasE = 0_c_int32_t
    pECtr = c_null_ptr
    pELXYZ = c_null_ptr
    pEExp = c_null_ptr
    pEShellCtr = c_null_ptr
    pEShellL = c_null_ptr
    pEShellCart = c_null_ptr
    pEShellGroup = c_null_ptr
    pEShellNorm = c_null_ptr
    pEShellOffsets = c_null_ptr
    pEShellExp = c_null_ptr
    pEShellCoeff = c_null_ptr
    pEBShellCtr = c_null_ptr
    pEBShellL = c_null_ptr
    pEBShellCart = c_null_ptr
    pEBShellGroup = c_null_ptr
    pEBShellNorm = c_null_ptr
    pEBShellOffsets = c_null_ptr
    pEBShellExp = c_null_ptr
    pEBShellCoeff = c_null_ptr
    pEOcc = c_null_ptr
    pEEne = c_null_ptr
    pESpin = c_null_ptr
    pEC = c_null_ptr
    if (state%hasElectrons .and. state%nEPrims > 0 .and. state%nEMO > 0) then
      hasE = 1_c_int32_t
      pECtr = c_loc(state%ePrimCtr(1))
      pELXYZ = c_loc(state%ePrimLXYZ(1, 1))
      pEExp = c_loc(state%ePrimExp(1))
      pEOcc = c_loc(state%eMOOcc(1))
      pEEne = c_loc(state%eMOEnergy(1))
      pESpin = c_loc(state%eMOSpin(1))
      pEC = c_loc(state%eMOPrimC(1, 1))
    end if
    if (state%eBasisShells%nRecords > 0 .and. state%eBasisShells%nPrimitives > 0) then
      pEShellCtr = c_loc(state%eBasisShells%center(1))
      pEShellL = c_loc(state%eBasisShells%angularMomentum(1))
      pEShellCart = c_loc(state%eBasisShells%isCartesian(1))
      pEShellGroup = c_loc(state%eBasisShells%groupIndex(1))
      pEShellNorm = c_loc(state%eBasisShells%coefficientsAreNormalized(1))
      pEShellOffsets = c_loc(state%eBasisShells%primitiveOffsets(1))
      pEShellExp = c_loc(state%eBasisShells%exponents(1))
      pEShellCoeff = c_loc(state%eBasisShells%contractionCoefficients(1))
    end if
    if (state%hasSeparateElectronBasisShells .and. state%eBetaBasisShells%nRecords > 0 .and. &
        state%eBetaBasisShells%nPrimitives > 0) then
      pEBShellCtr = c_loc(state%eBetaBasisShells%center(1))
      pEBShellL = c_loc(state%eBetaBasisShells%angularMomentum(1))
      pEBShellCart = c_loc(state%eBetaBasisShells%isCartesian(1))
      pEBShellGroup = c_loc(state%eBetaBasisShells%groupIndex(1))
      pEBShellNorm = c_loc(state%eBetaBasisShells%coefficientsAreNormalized(1))
      pEBShellOffsets = c_loc(state%eBetaBasisShells%primitiveOffsets(1))
      pEBShellExp = c_loc(state%eBetaBasisShells%exponents(1))
      pEBShellCoeff = c_loc(state%eBetaBasisShells%contractionCoefficients(1))
    end if

    pairUnavail = merge(1_c_int32_t, 0_c_int32_t, state%pairDensityUnavailable)
    noExch = merge(1_c_int32_t, 0_c_int32_t, state%noExchange)

    doc = openlowdin_aim_h5_doc_create( &
        trim(state%title)//c_null_char, &
        trim(state%model)//c_null_char, &
        real(state%totalEnergy, c_double), &
        real(state%virialRatio, c_double), &
        netCharge, &
        real(state%nElectrons, c_double), &
        int(state%nAlpha, c_int32_t), &
        int(state%nBeta, c_int32_t), &
        int(state%multiplicity, c_int32_t), &
        int(state%xcTier, c_int32_t), &
        pairUnavail, &
        noExch, &
        int(state%nAtoms, c_int32_t), &
        pAtomZ, &
        pAtomXYZ, &
        hasE, &
        int(state%nEPrims, c_int32_t), &
        pECtr, &
        pELXYZ, &
        pEExp, &
        int(state%eBasisShells%nRecords, c_int32_t), &
        int(state%eBasisShells%nPrimitives, c_int32_t), &
        pEShellCtr, pEShellL, pEShellCart, pEShellGroup, pEShellNorm, pEShellOffsets, pEShellExp, pEShellCoeff, &
        merge(1_c_int32_t, 0_c_int32_t, state%hasSeparateElectronBasisShells), &
        int(state%eBetaBasisShells%nRecords, c_int32_t), &
        int(state%eBetaBasisShells%nPrimitives, c_int32_t), &
        pEBShellCtr, pEBShellL, pEBShellCart, pEBShellGroup, pEBShellNorm, pEBShellOffsets, pEBShellExp, pEBShellCoeff, &
        int(state%nEMO, c_int32_t), &
        pEOcc, &
        pEEne, &
        pESpin, &
        pEC)

    if (.not. c_associated(doc)) then
      if (present(statusOut)) statusOut = -2
      return
    end if

    if (state%hasActiveERDM) then
      if (state%nEActive <= 0 .or. .not. allocated(state%eActiveRDM1)) then
        rc = -1_c_int32_t
      else
        rc = openlowdin_aim_h5_doc_set_state_1rdm( &
            doc, int(state%nEActive, c_int32_t), 0_c_int32_t, &
            "CI_UNRELAXED"//c_null_char, c_loc(state%eActiveRDM1(1)))
      end if
      if (rc /= 0_c_int32_t) then
        call openlowdin_aim_h5_doc_destroy(doc)
        if (present(statusOut)) statusOut = int(rc)
        return
      end if

      if (state%nEActive <= 0 .or. .not. allocated(state%eActiveRDM2)) then
        rc = -1_c_int32_t
      else
        rc = openlowdin_aim_h5_doc_set_active_2rdm( &
            doc, int(state%nEActive, c_int32_t), c_loc(state%eActiveRDM2(1)))
      end if
      if (rc /= 0_c_int32_t) then
        call openlowdin_aim_h5_doc_destroy(doc)
        if (present(statusOut)) statusOut = int(rc)
        return
      end if
    end if

    rc = AimH5Exporter_addRDMArchive(doc, state)
    if (rc /= 0_c_int32_t) then
      call openlowdin_aim_h5_doc_destroy(doc)
      if (present(statusOut)) statusOut = int(rc)
      return
    end if
    rc = AimH5Exporter_addOperatorRecord(doc, state)
    if (rc /= 0_c_int32_t) then
      call openlowdin_aim_h5_doc_destroy(doc)
      if (present(statusOut)) statusOut = int(rc)
      return
    end if

    rc = 0_c_int32_t
    do s = 1, state%nQSpecies
      if (state%qSpecies(s)%nPrims <= 0) cycle
      pSXYZ = c_loc(state%qSpecies(s)%primCenterXYZ(1, 1))
      pSLXYZ = c_loc(state%qSpecies(s)%primLXYZ(1, 1))
      pSExp = c_loc(state%qSpecies(s)%primExp(1))
      pSShellCtr = c_null_ptr
      pSShellL = c_null_ptr
      pSShellCart = c_null_ptr
      pSShellGroup = c_null_ptr
      pSShellNorm = c_null_ptr
      pSShellOffsets = c_null_ptr
      pSShellExp = c_null_ptr
      pSShellCoeff = c_null_ptr
      if (state%qSpecies(s)%basisShells%nRecords > 0 .and. state%qSpecies(s)%basisShells%nPrimitives > 0) then
        pSShellCtr = c_loc(state%qSpecies(s)%basisShells%center(1))
        pSShellL = c_loc(state%qSpecies(s)%basisShells%angularMomentum(1))
        pSShellCart = c_loc(state%qSpecies(s)%basisShells%isCartesian(1))
        pSShellGroup = c_loc(state%qSpecies(s)%basisShells%groupIndex(1))
        pSShellNorm = c_loc(state%qSpecies(s)%basisShells%coefficientsAreNormalized(1))
        pSShellOffsets = c_loc(state%qSpecies(s)%basisShells%primitiveOffsets(1))
        pSShellExp = c_loc(state%qSpecies(s)%basisShells%exponents(1))
        pSShellCoeff = c_loc(state%qSpecies(s)%basisShells%contractionCoefficients(1))
      end if
      pSOcc = c_null_ptr
      pSC = c_null_ptr
      if (state%qSpecies(s)%nOrb > 0) then
        pSOcc = c_loc(state%qSpecies(s)%moOcc(1))
        pSC = c_loc(state%qSpecies(s)%moPrimC(1, 1))
      end if
      hasEA = 0_c_int32_t
      pGEA = c_null_ptr
      if (state%qSpecies(s)%hasEA2RDM .and. allocated(state%qSpecies(s)%gammaEA)) then
        hasEA = 1_c_int32_t
        pGEA = c_loc(state%qSpecies(s)%gammaEA(1))
      end if

      rc = openlowdin_aim_h5_doc_add_species( &
          doc, &
          trim(state%qSpecies(s)%symbol)//c_null_char, &
          trim(state%qSpecies(s)%statistics)//c_null_char, &
          real(state%qSpecies(s)%massMe, c_double), &
          real(state%qSpecies(s)%charge, c_double), &
          real(state%qSpecies(s)%spin, c_double), &
          real(state%qSpecies(s)%nParticles, c_double), &
          int(state%qSpecies(s)%nPrims, c_int32_t), &
          pSXYZ, &
          pSLXYZ, &
          pSExp, &
          int(state%qSpecies(s)%nOrb, c_int32_t), &
          pSOcc, &
          pSC, &
          int(state%qSpecies(s)%basisShells%nRecords, c_int32_t), &
          int(state%qSpecies(s)%basisShells%nPrimitives, c_int32_t), &
          pSShellCtr, pSShellL, pSShellCart, pSShellGroup, pSShellNorm, pSShellOffsets, pSShellExp, pSShellCoeff, &
          hasEA, &
          int(state%qSpecies(s)%eaNEOrb, c_int32_t), &
          int(state%qSpecies(s)%eaNSpOrb, c_int32_t), &
          pGEA)
      if (rc /= 0_c_int32_t) exit
    end do

    if (rc == 0_c_int32_t) then
      rc = openlowdin_aim_h5_doc_write(doc, trim(path)//c_null_char)
    end if
    call openlowdin_aim_h5_doc_destroy(doc)
    if (present(statusOut)) statusOut = int(rc)
  end subroutine AimH5Exporter_writeFile

  integer(c_int32_t) function AimH5Exporter_addRDMArchive(doc, state) result(rc)
    implicit none
    type(c_ptr), intent(in) :: doc
    type(AimExportState), intent(in), target :: state
    integer :: i, j, selectedIndex, rankOrdinal, rankOrdinals(2)
    type(c_ptr) :: pValues

    rc = 0_c_int32_t
    if (state%rdmStateCount <= 0) return
    selectedIndex = 0
    do i = 1, state%rdmStateCount
      associate (root => state%rdmStates(i))
        rc = openlowdin_aim_h5_doc_add_rdm_state( &
            doc, int(root%stateID, c_int64_t), int(root%hasNativeRoot, c_int32_t), int(root%nativeRoot, c_int64_t), &
            int(root%rootIndexBase, c_int32_t), int(root%rootResolved, c_int32_t), &
            int(root%hasEnsembleID, c_int32_t), int(root%ensembleID, c_int64_t), &
            int(root%hasEnsembleMember, c_int32_t), int(root%ensembleMember, c_int32_t), &
            int(root%hasMultiplicity, c_int32_t), int(root%multiplicity, c_int32_t), &
            int(root%hasSpinProjection, c_int32_t), real(root%spinProjection, c_double), &
            int(root%hasEnergy, c_int32_t), real(root%energy, c_double), &
            int(root%hasEnsembleWeight, c_int32_t), real(root%ensembleWeight, c_double), &
            int(root%solved, c_int32_t), int(root%converged, c_int32_t), int(root%selected, c_int32_t), &
            trim(root%producer)//c_null_char, trim(root%method)//c_null_char, &
            trim(root%symmetry)//c_null_char, trim(root%spinSector)//c_null_char, &
            trim(root%label)//c_null_char, trim(root%ensembleLabel)//c_null_char, trim(root%dataStatus)//c_null_char)
        if (rc /= 0_c_int32_t) return
        if (root%selected /= 0) selectedIndex = i
      end associate
    end do
    if (selectedIndex > 0) then
      rc = openlowdin_aim_h5_doc_add_rdm_link( &
          doc, int(state%rdmStates(selectedIndex)%stateID, c_int64_t), -1_c_int64_t, 1_c_int64_t, &
          1_c_int32_t, "PRIMARY_ORBITALS"//c_null_char, "PRIMARY_ORBITALS"//c_null_char)
      if (rc /= 0_c_int32_t) return
    end if
    do i = 1, state%rdmBasisRootCount
      rc = openlowdin_aim_h5_doc_add_rdm_basis_root( &
          doc, trim(state%rdmBasisRoots(i)%basisID)//c_null_char, &
          int(state%rdmBasisRoots(i)%nFunctions, c_int64_t))
      if (rc /= 0_c_int32_t) return
    end do
    do i = 1, state%rdmRecordCount
      associate (record => state%rdmRecords(i))
        if (.not. allocated(record%realValues) .or. size(record%realValues) <= 0) then
          rc = -1_c_int32_t
          return
        end if
        pValues = c_loc(record%realValues(1))
        rc = openlowdin_aim_h5_doc_add_rdm_tensor( &
            doc, int(record%recordID, c_int64_t), int(record%braStateID, c_int64_t), &
            int(record%rank, c_int64_t), trim(record%densityKind)//c_null_char, &
            trim(record%normalization)//c_null_char, trim(record%basisScope)//c_null_char, &
            trim(record%representation)//c_null_char, trim(record%indexConvention)//c_null_char, &
            trim(record%sourceIndexConvention)//c_null_char, trim(record%metricConvention)//c_null_char, &
            trim(record%label)//c_null_char, &
            trim(record%speciesAxis(1))//c_null_char, trim(record%basisAxis(1))//c_null_char, &
            trim(record%spinAxis(1))//c_null_char, int(record%dimensions(1), c_int64_t), &
            trim(record%speciesAxis(2))//c_null_char, trim(record%basisAxis(2))//c_null_char, &
            trim(record%spinAxis(2))//c_null_char, int(record%dimensions(2), c_int64_t), &
            trim(record%speciesAxis(3))//c_null_char, trim(record%basisAxis(3))//c_null_char, &
            trim(record%spinAxis(3))//c_null_char, int(record%dimensions(3), c_int64_t), &
            trim(record%speciesAxis(4))//c_null_char, trim(record%basisAxis(4))//c_null_char, &
            trim(record%spinAxis(4))//c_null_char, int(record%dimensions(4), c_int64_t), &
            int(merge(1, 0, len_trim(record%sourceIndexConvention) > 0), c_int32_t), &
            int(record%sourceAxisPermutation(1), c_int64_t), int(record%sourceAxisPermutation(2), c_int64_t), &
            int(record%sourceAxisPermutation(3), c_int64_t), int(record%sourceAxisPermutation(4), c_int64_t), &
            int(record%valueCount, c_int64_t), pValues, int(record%hasTrace, c_int32_t), &
            real(record%traceReal, c_double), real(record%traceImag, c_double), &
            int(record%hasExpectedTrace, c_int32_t), real(record%expectedTraceReal, c_double), &
            real(record%expectedTraceImag, c_double), real(record%traceTolerance, c_double), &
            int(record%traceVerified, c_int32_t))
        if (rc /= 0_c_int32_t) return
      end associate
    end do
    do i = 1, state%rdmStateCount
      rankOrdinals = 0
      do j = 1, state%rdmRecordCount
        associate (record => state%rdmRecords(j))
          if (record%braStateID /= state%rdmStates(i)%stateID .and. &
              record%ketStateID /= state%rdmStates(i)%stateID) cycle
          if (record%rank < 1 .or. record%rank > size(rankOrdinals)) then
            rc = -1_c_int32_t
            return
          end if
          rankOrdinal = record%rank
          rankOrdinals(rankOrdinal) = rankOrdinals(rankOrdinal) + 1
          rc = openlowdin_aim_h5_doc_add_rdm_link( &
              doc, int(state%rdmStates(i)%stateID, c_int64_t), int(record%recordID, c_int64_t), &
              int(record%rank, c_int64_t), int(rankOrdinals(rankOrdinal), c_int32_t), &
              trim(record%densityKind)//c_null_char, "RDM_BLOCK"//c_null_char)
          if (rc /= 0_c_int32_t) return
        end associate
      end do
    end do
    do i = 1, state%rdmCoverageCount
      associate (coverage => state%rdmCoverage(i))
        rc = openlowdin_aim_h5_doc_add_rdm_coverage( &
            doc, int(coverage%stateID, c_int64_t), int(coverage%rank, c_int64_t), &
            trim(coverage%speciesLeg(1))//c_null_char, trim(coverage%speciesLeg(2))//c_null_char, &
            trim(coverage%speciesLeg(3))//c_null_char, &
            trim(coverage%densityKind)//c_null_char, trim(coverage%status)//c_null_char, &
            trim(coverage%reason)//c_null_char)
        if (rc /= 0_c_int32_t) return
      end associate
    end do
  end function AimH5Exporter_addRDMArchive

  !> Operator record, quantum reference centres and energy ledger (proposed layout AIM-MC-EXPORT-1).
  integer(c_int32_t) function AimH5Exporter_addOperatorRecord(doc, state) result(rc)
    implicit none
    type(c_ptr), intent(in) :: doc
    type(AimExportState), intent(in), target :: state
    integer :: k, n
    integer(c_int32_t), allocatable, target :: refC(:), refS(:), refP(:)
    character(kind=c_char, len=32), allocatable, target :: names(:), classes(:), speciesA(:), speciesB(:)
    real(c_double), allocatable :: values(:)
    type(c_ptr) :: pRef
    character(32) :: tokenA, tokenB
    character(64) :: line

    rc = 0_c_int32_t
    rc = openlowdin_aim_h5_doc_add_operator_text(doc, "layout_version"//c_null_char, &
           "AIM-MC-EXPORT-1 openLOWDIN proposed"//c_null_char)
    if (rc /= 0) return
    rc = addText("operator_class", "NONRELATIVISTIC_COULOMB"); if (rc /= 0) return
    rc = addText("nuclear_treatment", state%nuclearTreatment); if (rc /= 0) return
    rc = addText("method", state%operatorMethod); if (rc /= 0) return
    rc = addText("model_label", state%model); if (rc /= 0) return
    rc = addText("quantum_nuclei_are_point_charges", "0"); if (rc /= 0) return
    rc = addText("exchange_fraction", state%exchangeFractionNote); if (rc /= 0) return
    rc = addText("density_functional", state%densityFunctional); if (rc /= 0) return
    rc = addText("interspecies_correlation", state%interspeciesCorrelation); if (rc /= 0) return
    rc = addText("solvent", state%solvent); if (rc /= 0) return
    rc = addText("external_terms", state%externalTerms); if (rc /= 0) return
    rc = addText("kinetic_modifiers", state%kineticModifiers); if (rc /= 0) return
    write (line, '(I0)') state%nFixedCharges
    rc = addText("fixed_charge_count", line); if (rc /= 0) return
    rc = addText("energy_terms_status", state%ledger%status); if (rc /= 0) return
    if (state%hasElectrons) then
      rc = addText("electron_orbital_set", state%orbitalSetKind); if (rc /= 0) return
      write (line, '(ES23.15E3)') state%orbitalGramDeviation
      rc = addText("electron_orbital_gram_deviation", line); if (rc /= 0) return
      write (line, '(ES23.15E3)') state%orbitalProjectionResidual
      rc = addText("electron_orbital_projection_residual", line); if (rc /= 0) return
    end if

    do k = 1, state%nOpSpecies
      associate (op => state%opSpecies(k))
        pRef = c_null_ptr
        if (op%nRefCenters > 0) then
          allocate (refC(op%nRefCenters))
          refC = int(op%refCenters(1:op%nRefCenters), c_int32_t)
          pRef = c_loc(refC(1))
        end if
        rc = openlowdin_aim_h5_doc_add_operator_species( &
            doc, int(op%index, c_int32_t), trim(op%symbol)//c_null_char, trim(op%kind)//c_null_char, &
            real(op%massMe, c_double), real(op%charge, c_double), real(op%spin, c_double), &
            trim(op%statistics)//c_null_char, real(op%nParticles, c_double), trim(op%spinSector)//c_null_char, &
            int(op%nAlpha, c_int32_t), int(op%nBeta, c_int32_t), int(op%nRefCenters, c_int32_t), pRef)
        if (allocated(refC)) deallocate (refC)
        if (rc /= 0) return
      end associate
    end do

    if (state%nRefCentres > 0) then
      allocate (refC(state%nRefCentres), refS(state%nRefCentres), refP(state%nRefCentres))
      refC = int(state%refCentre(1:state%nRefCentres), c_int32_t)
      refS = int(state%refSpecies(1:state%nRefCentres), c_int32_t)
      refP = int(state%refParticle(1:state%nRefCentres), c_int32_t)
      rc = openlowdin_aim_h5_doc_set_reference_centres(doc, int(state%nRefCentres, c_int32_t), &
             c_loc(refC(1)), c_loc(refS(1)), c_loc(refP(1)))
      deallocate (refC, refS, refP)
      if (rc /= 0) return
    end if

    if (state%ledger%present) then
      n = state%ledger%nTerms
      allocate (names(n), values(n))
      do k = 1, n
        names(k) = trim(state%ledger%terms(k)%name)
        values(k) = real(state%ledger%terms(k)%value, c_double)
      end do
      rc = openlowdin_aim_h5_doc_set_native_terms(doc, trim(state%ledger%stateTag)//c_null_char, &
             trim(state%ledger%identity)//c_null_char, int(n, c_int32_t), names, values)
      deallocate (names, values)
      if (rc /= 0) return

      n = state%ledger%nComponents
      allocate (classes(n), speciesA(n), speciesB(n), values(n))
      do k = 1, n
        associate (c => state%ledger%components(k))
          tokenA = "-"
          tokenB = "-"
          if (c%speciesA > 0) tokenA = state%opSpecies(c%speciesA)%symbol
          if (c%speciesB > 0) tokenB = state%opSpecies(c%speciesB)%symbol
          classes(k) = trim(c%class)
          speciesA(k) = trim(tokenA)
          speciesB(k) = trim(tokenB)
          values(k) = real(c%value, c_double)
        end associate
      end do
      rc = openlowdin_aim_h5_doc_set_energy_components(doc, trim(state%ledger%stateTag)//c_null_char, &
             "total = sum of all entries; species are symbols of the operator table, - when unused"//c_null_char, &
             int(n, c_int32_t), classes, speciesA, speciesB, values)
      deallocate (classes, speciesA, speciesB, values)
    end if

  contains

    integer(c_int32_t) function addText(key, value) result(r)
      character(*), intent(in) :: key, value
      r = openlowdin_aim_h5_doc_add_operator_text(doc, trim(key)//c_null_char, trim(value)//c_null_char)
    end function addText

  end function AimH5Exporter_addOperatorRecord

  subroutine AimH5Exporter_exportDefault(outPath)
    implicit none
    character(*), intent(out) :: outPath
    type(AimExportState) :: state
    character(256) :: basePrefix
    integer :: rc

    if (.not. AimH5Exporter_isEnabled()) then
      outPath = ""
      return
    end if
    call AimStateBuilder_getExportPrefix(basePrefix)
    outPath = trim(basePrefix)//".in.aimh5"
    call AimStateBuilder_build(state)
    if (state%refused) then
      call AimStateBuilder_reportRefusal(state, ".", trim(basePrefix))
      outPath = ""
    else
      call AimH5Exporter_writeFile(state, trim(outPath), rc)
    end if
    call AimStateBuilder_destroy(state)
  end subroutine AimH5Exporter_exportDefault

  subroutine AimH5Exporter_autoExportFromEnv()
    implicit none
    character(512) :: exportDir, basePrefix, h5Path
    integer :: dirLen, rc
    type(AimExportState) :: state

    if (.not. AimH5Exporter_isEnabled()) return
    call get_environment_variable("OPENLOWDIN_AIM_EXPORT_DIR", exportDir, length=dirLen)
    if (dirLen <= 0) return

    call execute_command_line("mkdir -p '"//trim(adjustl(exportDir))//"'")
    call AimStateBuilder_getExportPrefix(basePrefix)
    h5Path = trim(adjustl(exportDir))//"/"//trim(basePrefix)//".in.aimh5"

    call AimStateBuilder_build(state)
    if (state%refused) then
      call AimStateBuilder_reportRefusal(state, trim(adjustl(exportDir)), trim(basePrefix))
      call AimStateBuilder_destroy(state)
      return
    end if
    call AimH5Exporter_writeFile(state, trim(h5Path), rc)
    call AimStateBuilder_destroy(state)
    if (rc == 0) then
      write (*, "(A,A)") " [AIM-H5-1.0] Exported: ", trim(h5Path)
    else
      write (*, "(A,A,A,I0)") " [AIM-H5-1.0] Export failed for ", trim(h5Path), " rc=", rc
    end if
  end subroutine AimH5Exporter_autoExportFromEnv

end module AimH5Exporter_
