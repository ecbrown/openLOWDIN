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
        e_prim_lxyz, e_prim_exp, n_e_mo, e_mo_occ, e_mo_energy, e_mo_spin, e_mo_prim_c) &
        bind(C, name="openlowdin_aim_h5_doc_create")
      import :: c_ptr, c_char, c_double, c_int32_t
      character(kind=c_char), intent(in) :: title(*)
      character(kind=c_char), intent(in) :: model(*)
      real(c_double), value :: energy_hartree, virial_ratio, net_charge, n_electrons
      integer(c_int32_t), value :: n_alpha, n_beta, multiplicity, xc_tier
      integer(c_int32_t), value :: pair_density_unavailable, no_exchange
      integer(c_int32_t), value :: n_atoms, has_electrons, n_e_prims, n_e_mo
      type(c_ptr), value :: atomic_Z, atom_xyz
      type(c_ptr), value :: e_prim_ctr_1based, e_prim_lxyz, e_prim_exp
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

    function openlowdin_aim_h5_doc_add_species( &
        doc_ptr, symbol, statistics, mass_me, charge, spin, n_particles, &
        n_prims, prim_xyz, prim_lxyz, prim_exp, n_orb, mo_occ, mo_prim_c, &
        has_ea_2rdm, ea_n_e_orb, ea_n_sp_orb, gamma_ea) &
        bind(C, name="openlowdin_aim_h5_doc_add_species")
      import :: c_ptr, c_char, c_double, c_int32_t
      type(c_ptr), value :: doc_ptr
      character(kind=c_char), intent(in) :: symbol(*)
      character(kind=c_char), intent(in) :: statistics(*)
      real(c_double), value :: mass_me, charge, spin, n_particles
      integer(c_int32_t), value :: n_prims, n_orb, has_ea_2rdm, ea_n_e_orb, ea_n_sp_orb
      type(c_ptr), value :: prim_xyz, prim_lxyz, prim_exp
      type(c_ptr), value :: mo_occ, mo_prim_c, gamma_ea
      integer(c_int32_t) :: openlowdin_aim_h5_doc_add_species
    end function openlowdin_aim_h5_doc_add_species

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
    type(c_ptr) :: pECtr, pELXYZ, pEExp, pEOcc, pEEne, pESpin, pEC
    type(c_ptr) :: pSXYZ, pSLXYZ, pSExp, pSOcc, pSC, pGEA
    integer(c_int32_t) :: rc, hasE, pairUnavail, noExch, hasEA
    real(c_double) :: netCharge
    integer :: s, i

    if (present(statusOut)) statusOut = 0
    if (.not. AimH5Exporter_isEnabled()) then
      if (present(statusOut)) statusOut = -1
      return
    end if

    netCharge = 0.0_c_double
    do i = 1, state%nAtoms
      netCharge = netCharge + real(state%atomicZ(i), c_double)
    end do
    netCharge = netCharge - real(state%nElectrons, c_double)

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

    rc = 0_c_int32_t
    do s = 1, state%nQSpecies
      if (state%qSpecies(s)%nPrims <= 0) cycle
      pSXYZ = c_loc(state%qSpecies(s)%primCenterXYZ(1, 1))
      pSLXYZ = c_loc(state%qSpecies(s)%primLXYZ(1, 1))
      pSExp = c_loc(state%qSpecies(s)%primExp(1))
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
    call AimH5Exporter_writeFile(state, trim(outPath), rc)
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
    call AimH5Exporter_writeFile(state, trim(h5Path), rc)
    call AimStateBuilder_destroy(state)
    if (rc == 0) then
      write (*, "(A,A)") " [AIM-H5-1.0] Exported: ", trim(h5Path)
    else
      write (*, "(A,A,A,I0)") " [AIM-H5-1.0] Export failed for ", trim(h5Path), " rc=", rc
    end if
  end subroutine AimH5Exporter_autoExportFromEnv

end module AimH5Exporter_
