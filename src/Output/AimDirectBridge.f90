! Copyright (C) 2026 Eric C. Brown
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
!! @brief Optional direct libaim 0.0.1 C17 amalgamation bridge
!!        (enabled only when configured with OPENLOWDIN_ENABLE_AIM_DIRECT=ON).
!!
module AimDirectBridge_
  use, intrinsic :: iso_c_binding
  use AimStateBuilder_
  use AimWfxExporter_, only: AIM_ELEMENT_SYMBOLS
  implicit none

  public :: &
    AimDirectBridge_isEnabled, &
    AimDirectBridge_run, &
    AimDirectBridge_autoRunFromEnv

  private

  interface
    function openlowdin_aim_direct_is_enabled() &
        bind(C, name="openlowdin_aim_direct_is_enabled")
      import :: c_int32_t
      integer(c_int32_t) :: openlowdin_aim_direct_is_enabled
    end function openlowdin_aim_direct_is_enabled

    function openlowdin_aim_direct_ctx_create( &
        n_atoms, atomic_Z, atom_xyz, has_electrons, n_e_prims, &
        e_prim_ctr_1based, e_prim_lxyz, e_prim_exp, n_e_mo, e_mo_occ, e_mo_prim_c, &
        has_e_active_2rdm, n_e_active, e_active_rdm1, e_active_rdm2) &
        bind(C, name="openlowdin_aim_direct_ctx_create")
      import :: c_ptr, c_int32_t
      integer(c_int32_t), value :: n_atoms, has_electrons, n_e_prims, n_e_mo
      integer(c_int32_t), value :: has_e_active_2rdm, n_e_active
      type(c_ptr), value :: atomic_Z, atom_xyz
      type(c_ptr), value :: e_prim_ctr_1based, e_prim_lxyz, e_prim_exp
      type(c_ptr), value :: e_mo_occ, e_mo_prim_c
      type(c_ptr), value :: e_active_rdm1, e_active_rdm2
      type(c_ptr) :: openlowdin_aim_direct_ctx_create
    end function openlowdin_aim_direct_ctx_create

    function openlowdin_aim_direct_add_species( &
        ctx_ptr, symbol, mass_me, charge, spin, stats_code, n_particles, &
        n_prims, prim_xyz, prim_keith_types, prim_exp, n_orb, mo_occ, mo_prim_c, &
        has_ea_2rdm, ea_n_e_orb, ea_n_sp_orb, gamma_ea) &
        bind(C, name="openlowdin_aim_direct_add_species")
      import :: c_ptr, c_char, c_double, c_int32_t
      type(c_ptr), value :: ctx_ptr
      character(kind=c_char), intent(in) :: symbol(*)
      real(c_double), value :: mass_me, charge, spin, n_particles
      integer(c_int32_t), value :: stats_code, n_prims, n_orb
      integer(c_int32_t), value :: has_ea_2rdm, ea_n_e_orb, ea_n_sp_orb
      type(c_ptr), value :: prim_xyz, prim_keith_types, prim_exp
      type(c_ptr), value :: mo_occ, mo_prim_c, gamma_ea
      integer(c_int32_t) :: openlowdin_aim_direct_add_species
    end function openlowdin_aim_direct_add_species

    function openlowdin_aim_direct_integrate( &
        ctx_ptr, out_json_path, n_basins_out, sum_gamma_n_out, nucleus_gap_out) &
        bind(C, name="openlowdin_aim_direct_integrate")
      import :: c_ptr, c_char, c_int32_t, c_double
      type(c_ptr), value :: ctx_ptr
      character(kind=c_char), intent(in) :: out_json_path(*)
      integer(c_int32_t), intent(out) :: n_basins_out
      real(c_double), intent(out) :: sum_gamma_n_out
      real(c_double), intent(inout) :: nucleus_gap_out(4, *)  !! filled when the result is -101
      integer(c_int32_t) :: openlowdin_aim_direct_integrate
    end function openlowdin_aim_direct_integrate

    subroutine openlowdin_aim_direct_ctx_destroy(ctx_ptr) &
        bind(C, name="openlowdin_aim_direct_ctx_destroy")
      import :: c_ptr
      type(c_ptr), value :: ctx_ptr
    end subroutine openlowdin_aim_direct_ctx_destroy
  end interface

contains

  logical function AimDirectBridge_isEnabled() result(enabled)
    implicit none
    enabled = (openlowdin_aim_direct_is_enabled() /= 0_c_int32_t)
  end function AimDirectBridge_isEnabled

  subroutine AimDirectBridge_run(state, jsonPath, statusOut)
    implicit none
    type(AimExportState), intent(in), target :: state
    character(*), intent(in) :: jsonPath
    integer, intent(out), optional :: statusOut

    type(c_ptr) :: dctx
    type(c_ptr) :: pAtomZ, pAtomXYZ, pECtr, pELXYZ, pEExp, pEOcc, pEC
    type(c_ptr) :: pEActiveRDM1, pEActiveRDM2
    type(c_ptr) :: pSXYZ, pSKType, pSExp, pSOcc, pSC, pGEA
    integer(c_int32_t) :: rc, hasE, hasEA, hasERDM, nBasins
    real(c_double) :: sumGN
    real(c_double), allocatable :: nucleusGap(:, :)
    integer :: s

    if (present(statusOut)) statusOut = 0
    if (.not. AimDirectBridge_isEnabled()) then
      if (present(statusOut)) statusOut = -1
      return
    end if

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
    pEC = c_null_ptr
    hasERDM = 0_c_int32_t
    pEActiveRDM1 = c_null_ptr
    pEActiveRDM2 = c_null_ptr
    if (state%hasElectrons .and. state%nEPrims > 0 .and. state%nEMO > 0) then
      hasE = 1_c_int32_t
      pECtr = c_loc(state%ePrimCtr(1))
      pELXYZ = c_loc(state%ePrimLXYZ(1, 1))
      pEExp = c_loc(state%ePrimExp(1))
      pEOcc = c_loc(state%eMOOcc(1))
      pEC = c_loc(state%eMOPrimC(1, 1))
    end if

    if (state%hasActiveERDM) then
      if (state%nEActive <= 0 .or. state%nEActive > 64 .or. state%nEActive /= state%nEMO) then
        if (present(statusOut)) statusOut = -3
        return
      end if
      if (.not. allocated(state%eActiveRDM1) .or. .not. allocated(state%eActiveRDM2)) then
        if (present(statusOut)) statusOut = -3
        return
      end if
      if (size(state%eActiveRDM1, kind=8) /= int(state%nEActive, 8)**2 .or. &
          size(state%eActiveRDM2, kind=8) /= int(state%nEActive, 8)**4) then
        if (present(statusOut)) statusOut = -3
        return
      end if
      hasERDM = 1_c_int32_t
      pEActiveRDM1 = c_loc(state%eActiveRDM1(1))
      pEActiveRDM2 = c_loc(state%eActiveRDM2(1))
    end if

    dctx = openlowdin_aim_direct_ctx_create( &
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
        pEC, &
        hasERDM, &
        int(state%nEActive, c_int32_t), &
        pEActiveRDM1, &
        pEActiveRDM2)

    if (.not. c_associated(dctx)) then
      if (present(statusOut)) statusOut = -2
      return
    end if

    rc = 0_c_int32_t
    do s = 1, state%nQSpecies
      if (state%qSpecies(s)%nPrims <= 0) cycle
      pSXYZ = c_loc(state%qSpecies(s)%primCenterXYZ(1, 1))
      pSKType = c_loc(state%qSpecies(s)%primType(1))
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

      rc = openlowdin_aim_direct_add_species( &
          dctx, &
          trim(state%qSpecies(s)%symbol)//c_null_char, &
          real(state%qSpecies(s)%massMe, c_double), &
          real(state%qSpecies(s)%charge, c_double), &
          real(state%qSpecies(s)%spin, c_double), &
          int(state%qSpecies(s)%statsCode, c_int32_t), &
          real(state%qSpecies(s)%nParticles, c_double), &
          int(state%qSpecies(s)%nPrims, c_int32_t), &
          pSXYZ, &
          pSKType, &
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

    nBasins = 0_c_int32_t
    sumGN = 0.0_c_double
    allocate (nucleusGap(4, max(1, state%nAtoms)))
    nucleusGap = 0.0_c_double
    if (rc == 0_c_int32_t) then
      rc = openlowdin_aim_direct_integrate(dctx, trim(jsonPath)//c_null_char, nBasins, sumGN, nucleusGap)
    end if
    call openlowdin_aim_direct_ctx_destroy(dctx)
    if (present(statusOut)) statusOut = int(rc)
    if (rc == 0_c_int32_t) then
      write (*, "(A,I0,A,F12.6)") " [AIM-DIRECT] Integrated MC basins: ", int(nBasins), " sum_Gamma_N=", sumGN
    else if (rc == -101_c_int32_t) then
      call AimDirectBridge_reportRefusal(state, nucleusGap, trim(jsonPath))
    else if (rc == 6_c_int32_t .or. rc == -6_c_int32_t) then
      !! AIM_ERR_CONVERGE: the integration ran but not every basin converged; the JSON says which
      write (*, "(A,I0,A,A)") " [AIM-DIRECT] Integration ended with an unconverged basin (rc=", int(rc), &
        "), see ", trim(jsonPath)
    else
      write (*, "(A,I0,A,A)") " [AIM-DIRECT] FAILED rc=", int(rc), "; status written to ", trim(jsonPath)
      write (0, "(A,I0)") "AIM-DIRECT failed, rc=", int(rc)
    end if
  end subroutine AimDirectBridge_run

  !> The message of a refusal: each nucleus without a density maximum of its own, the nearest maximum and its distance
  subroutine AimDirectBridge_reportRefusal(state, gap, jsonPath)
    implicit none
    type(AimExportState), intent(in) :: state
    real(c_double), intent(in) :: gap(4, *)
    character(*), intent(in) :: jsonPath
    character(16) :: name
    integer :: a, z

    write (*, "(A)") " [AIM-DIRECT] REFUSED (status -101): no atomic basins for this wavefunction."
    do a = 1, state%nAtoms
      if (gap(1, a) == -1.0_c_double) cycle
      z = nint(state%atomicZ(a))
      if (z >= 1 .and. z <= size(AIM_ELEMENT_SYMBOLS)) then
        write (name, "(A,I0)") trim(AIM_ELEMENT_SYMBOLS(z)), a
      else
        write (name, "(A,I0)") "X", a
      end if
      write (*, "(A,A,A,I0,A,A,A)") " [AIM-DIRECT] Atom ", trim(name), " (center ", a, ") at (", &
        trim(point(state%atomXYZ(:, a))), ") bohr has no density maximum of its own."
      if (gap(1, a) >= 0.0_c_double) then
        write (*, "(A,A,A,A,A)") " [AIM-DIRECT] The nearest maximum is at (", trim(point(gap(2:4, a))), &
          ") bohr, ", trim(number(gap(1, a))), " bohr away; an atom needs one of its own within 0.3 bohr."
      end if
    end do
    write (*, "(A)") " [AIM-DIRECT] No atomic table and no BIE. `aim run` on the WFX export of this run " // &
      "(OPENLOWDIN_AIM_EXPORT_DIR) reports the multinuclear basin."
    write (*, "(A,A)") " [AIM-DIRECT] Status written to ", trim(jsonPath)
    write (0, "(A)") "AIM-DIRECT refused: a nucleus has no density maximum of its own (status -101)"

  contains

    pure function number(x) result(text)
      real(c_double), intent(in) :: x
      character(24) :: text
      write (text, "(F24.6)") x
      text = adjustl(text)
    end function number

    pure function point(x) result(text)
      real(c_double), intent(in) :: x(3)
      character(80) :: text
      text = trim(number(x(1)))//", "//trim(number(x(2)))//", "//trim(number(x(3)))
    end function point

  end subroutine AimDirectBridge_reportRefusal

  subroutine AimDirectBridge_autoRunFromEnv()
    implicit none
    character(512) :: directVal, exportDir, basePrefix, jsonPath
    integer :: valLen, dirLen, rc
    type(AimExportState) :: state

    if (.not. AimDirectBridge_isEnabled()) return
    call get_environment_variable("OPENLOWDIN_AIM_DIRECT", directVal, length=valLen)
    if (valLen <= 0) return
    if (trim(adjustl(directVal)) /= "1" .and. trim(adjustl(directVal)) /= "ON" .and. &
        trim(adjustl(directVal)) /= "true") return

    call get_environment_variable("OPENLOWDIN_AIM_EXPORT_DIR", exportDir, length=dirLen)
    call AimStateBuilder_getExportPrefix(basePrefix)
    if (dirLen > 0) then
      call execute_command_line("mkdir -p '"//trim(adjustl(exportDir))//"'")
      jsonPath = trim(adjustl(exportDir))//"/"//trim(basePrefix)//".direct.aim.json"
    else
      jsonPath = trim(basePrefix)//".direct.aim.json"
    end if

    call AimStateBuilder_build(state)
    if (state%refused) then
      if (dirLen > 0) then
        call AimStateBuilder_reportRefusal(state, trim(adjustl(exportDir)), trim(basePrefix))
      else
        call AimStateBuilder_reportRefusal(state, ".", trim(basePrefix))
      end if
      call AimStateBuilder_destroy(state)
      return
    end if
    call AimDirectBridge_run(state, trim(jsonPath), rc)
    call AimStateBuilder_destroy(state)
  end subroutine AimDirectBridge_autoRunFromEnv

end module AimDirectBridge_
