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
!! @brief Standalone AIM-WFX-3.0 + <Non-BO Quantum Species> exporter.
!!
!! Exports unrolled electronic Cartesian GTO primitives, native shell archives, MOs/NOs, and
!! <Non-BO Quantum Species> blocks for every non-electronic APMO quantum
!! species (mass in m_e, charge, spin, statistics FERMION/BOSON, Cartesian GTO
!! centers, Keith types 1..84, exponents, natural orbitals, and correlated
!! electron-nucleus pair 2-RDMs when available).
!!
module AimWfxExporter_
  use CONTROL_
  use Exception_
  use AimStateBuilder_
  use MolecularSystem_
  use String_
  implicit none

  public :: &
    AimWfxExporter_writeFile, &
    AimWfxExporter_exportDefault, &
    AimWfxExporter_autoExportFromEnv

  private

  !! symbols of the elements, for <Nuclear Names>
  character(2), parameter, private :: AIM_ELEMENT_SYMBOLS(118) = [character(2) :: &
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", &
    "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", &
    "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", &
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", &
    "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", &
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", &
    "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", &
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", &
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", &
    "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"]

contains

  subroutine AimWfxExporter_writeFile(state, path)
    implicit none
    type(AimExportState), intent(in) :: state
    character(*), intent(in) :: path

    integer :: unitNo, i, im, ip, s
    integer(8) :: pairIndex, totalEA
    character(512) :: tmpPath

    if (state%refused) return
    tmpPath = trim(path)//".tmp"
    open (newunit=unitNo, file=trim(tmpPath), status="replace", action="write")

    write (unitNo, "(A)") "<Title>"
    write (unitNo, "(1X,A)") trim(state%title)
    write (unitNo, "(A)") "</Title>"
    write (unitNo, "(A)") "<Keywords>"
    write (unitNo, "(A)") " GTO"
    write (unitNo, "(A)") "</Keywords>"
    write (unitNo, "(A)") "<Model>"
    write (unitNo, "(1X,A)") trim(state%model)
    write (unitNo, "(A)") "</Model>"
    write (unitNo, "(A)") "<Number of Nuclei>"
    write (unitNo, "(1X,I0)") state%nAtoms
    write (unitNo, "(A)") "</Number of Nuclei>"

    if (state%hasElectrons .and. state%nEPrims > 0 .and. state%nEMO > 0) then
      write (unitNo, "(A)") "<Number of Primitives>"
      write (unitNo, "(1X,I0)") state%nEPrims
      write (unitNo, "(A)") "</Number of Primitives>"
      write (unitNo, "(A)") "<Number of Occupied Molecular Orbitals>"
      write (unitNo, "(1X,I0)") state%nEMO
      write (unitNo, "(A)") "</Number of Occupied Molecular Orbitals>"
      write (unitNo, "(A)") "<Number of Perturbations>"
      write (unitNo, "(A)") " 0"
      write (unitNo, "(A)") "</Number of Perturbations>"
      write (unitNo, "(A)") "<Net Charge>"
      write (unitNo, "(1X,ES23.15E3)") state%netCharge
      write (unitNo, "(A)") "</Net Charge>"
      write (unitNo, "(A)") "<Number of Electrons>"
      if (abs(state%nElectrons - nint(state%nElectrons)) <= 1.0D-6) then
        write (unitNo, "(1X,I0)") nint(state%nElectrons)
      else
        write (unitNo, "(1X,F18.12)") state%nElectrons
      end if
      write (unitNo, "(A)") "</Number of Electrons>"
      write (unitNo, "(A)") "<Number of Alpha Electrons>"
      write (unitNo, "(1X,I0)") state%nAlpha
      write (unitNo, "(A)") "</Number of Alpha Electrons>"
      write (unitNo, "(A)") "<Number of Beta Electrons>"
      write (unitNo, "(1X,I0)") state%nBeta
      write (unitNo, "(A)") "</Number of Beta Electrons>"
      !! WFX's standard multiplicity field is a positive total-spin value. A
      !! zero internal value means unresolved, so omit the optional field.
      if (state%multiplicity > 0) then
        write (unitNo, "(A)") "<Electronic Spin Multiplicity>"
        write (unitNo, "(1X,I0)") state%multiplicity
        write (unitNo, "(A)") "</Electronic Spin Multiplicity>"
      end if

      write (unitNo, "(A)") "<Molecular Orbital Spin Types>"
      do im = 1, state%nEMO
        if (state%eMOSpin(im) == 1) then
          write (unitNo, "(A)") " Alpha"
        else if (state%eMOSpin(im) == 2) then
          write (unitNo, "(A)") " Beta"
        else
          write (unitNo, "(A)") " Alpha and Beta"
        end if
      end do
      write (unitNo, "(A)") "</Molecular Orbital Spin Types>"

      !! critic2 and Multiwfn require the names; a centre that is no element (a quantum nucleus, a ghost) has none
      if (all(nint(state%atomicZ(1:state%nAtoms)) >= 1) .and. all(nint(state%atomicZ(1:state%nAtoms)) <= 118)) then
        write (unitNo, "(A)") "<Nuclear Names>"
        do i = 1, state%nAtoms
          write (unitNo, "(1X,A,I0)") trim(AIM_ELEMENT_SYMBOLS(nint(state%atomicZ(i)))), i
        end do
        write (unitNo, "(A)") "</Nuclear Names>"
      end if
      write (unitNo, "(A)") "<Atomic Numbers>"
      do i = 1, state%nAtoms
        write (unitNo, "(1X,I0)") max(0, nint(state%atomicZ(i)))
      end do
      write (unitNo, "(A)") "</Atomic Numbers>"
      write (unitNo, "(A)") "<Nuclear Charges>"
      do i = 1, state%nAtoms
        write (unitNo, "(1X,ES23.15E3)") state%atomicZ(i)
      end do
      write (unitNo, "(A)") "</Nuclear Charges>"
      write (unitNo, "(A)") "<Nuclear Cartesian Coordinates>"
      do i = 1, state%nAtoms
        write (unitNo, "(3(1X,ES23.15E3))") state%atomXYZ(1, i), state%atomXYZ(2, i), state%atomXYZ(3, i)
      end do
      write (unitNo, "(A)") "</Nuclear Cartesian Coordinates>"

      call wfx_write_int_block(unitNo, "Primitive Centers", state%nEPrims, state%ePrimCtr)
      call wfx_write_int_block(unitNo, "Primitive Types", state%nEPrims, state%ePrimType)
      call wfx_write_real_block(unitNo, "Primitive Exponents", state%nEPrims, state%ePrimExp)

      write (unitNo, "(A)") "<Molecular Orbital Occupation Numbers>"
      do im = 1, state%nEMO
        write (unitNo, "(1X,ES23.15E3)") state%eMOOcc(im)
      end do
      write (unitNo, "(A)") "</Molecular Orbital Occupation Numbers>"

      write (unitNo, "(A)") "<Molecular Orbital Energies>"
      do im = 1, state%nEMO
        write (unitNo, "(1X,ES23.15E3)") state%eMOEnergy(im)
      end do
      write (unitNo, "(A)") "</Molecular Orbital Energies>"

      write (unitNo, "(A)") "<Molecular Orbital Primitive Coefficients>"
      do im = 1, state%nEMO
        write (unitNo, "(A)") "<MO Number>"
        write (unitNo, "(1X,I0)") im
        write (unitNo, "(A)") "</MO Number>"
        do ip = 1, state%nEPrims
          write (unitNo, "(1X,ES23.15E3)", advance="no") state%eMOPrimC(ip, im)
          if (mod(ip, 5) == 0 .or. ip == state%nEPrims) write (unitNo, *)
        end do
      end do
      write (unitNo, "(A)") "</Molecular Orbital Primitive Coefficients>"

      write (unitNo, "(A)") "<Energy = T + Vne + Vee + Vnn>"
      write (unitNo, "(1X,ES23.15E3)") state%totalEnergy
      write (unitNo, "(A)") "</Energy = T + Vne + Vee + Vnn>"
      write (unitNo, "(A)") "<Virial Ratio (-V/T)>"
      write (unitNo, "(1X,ES23.15E3)") state%virialRatio
      write (unitNo, "(A)") "</Virial Ratio (-V/T)>"

      write (unitNo, "(A)") "<AIM Extended WFX Version>"
      write (unitNo, "(A)") " AIM-WFX-3.0  openLOWDIN"
      write (unitNo, "(A)") "</AIM Extended WFX Version>"
      write (unitNo, "(A)") "<AIM XC Tier>"
      write (unitNo, "(1X,I0)") state%xcTier
      write (unitNo, "(A)") "</AIM XC Tier>"
      write (unitNo, "(A)") "<Primitive Exponents Lx Ly Lz>"
      do i = 1, state%nEPrims
        write (unitNo, "(3(1X,I0))") state%ePrimLXYZ(1, i), state%ePrimLXYZ(2, i), state%ePrimLXYZ(3, i)
      end do
      write (unitNo, "(A)") "</Primitive Exponents Lx Ly Lz>"
      if (state%hasSeparateElectronBasisShells) then
        call wfx_write_basis_shell_archive(unitNo, "AIM Alpha Basis Shell", state%eBasisShells)
        call wfx_write_basis_shell_archive(unitNo, "AIM Beta Basis Shell", state%eBetaBasisShells)
      else
        call wfx_write_basis_shell_archive(unitNo, "AIM Basis Shell", state%eBasisShells)
      end if

      if (state%pairDensityUnavailable) then
        write (unitNo, "(A)") "<AIM Pair Density Unavailable>"
        write (unitNo, "(A)") " 1"
        write (unitNo, "(A)") "</AIM Pair Density Unavailable>"
      end if
      if (state%noExchange) then
        write (unitNo, "(A)") "<AIM No Exchange>"
        write (unitNo, "(A)") " 1"
        write (unitNo, "(A)") "</AIM No Exchange>"
      end if

      if (state%hasActiveERDM .and. state%nEActive > 0 .and. state%nEActive == state%nEMO .and. &
          allocated(state%eActiveRDM1) .and. allocated(state%eActiveRDM2)) then
        write (unitNo, "(A)") "<Extended MO Count>"
        write (unitNo, "(1X,I0)") state%nEActive
        write (unitNo, "(A)") "</Extended MO Count>"
        write (unitNo, "(A)") "<Extended MO Primitive Coefficients>"
        do im = 1, state%nEActive
          write (unitNo, "(A)") "<MO Number>"
          write (unitNo, "(1X,I0)") im
          write (unitNo, "(A)") "</MO Number>"
          do ip = 1, state%nEPrims
            write (unitNo, "(1X,ES23.15E3)", advance="no") state%eMOPrimC(ip, im)
            if (mod(ip, 5) == 0 .or. ip == state%nEPrims) write (unitNo, *)
          end do
        end do
        write (unitNo, "(A)") "</Extended MO Primitive Coefficients>"

        write (unitNo, "(A)") "<State Specific 1-RDMs>"
        write (unitNo, "(A)") "<RDM Block>"
        write (unitNo, "(A)") " 1 CI_UNRELAXED"
        do i = 1, size(state%eActiveRDM1)
          write (unitNo, "(1X,ES23.15E3)", advance="no") state%eActiveRDM1(i)
          if (mod(i, 5) == 0 .or. i == size(state%eActiveRDM1)) write (unitNo, *)
        end do
        write (unitNo, "(A)") "</RDM Block>"
        write (unitNo, "(A)") "</State Specific 1-RDMs>"

        write (unitNo, "(A)") "<Active 2-RDMs>"
        write (unitNo, "(1X,I0)") state%nEActive
        do im = 1, state%nEActive
          write (unitNo, "(1X,I0)", advance="no") im
        end do
        write (unitNo, *)
        write (unitNo, "(A)") "<2RDM Block>"
        write (unitNo, "(A)") " 1"
        do i = 1, size(state%eActiveRDM2)
          write (unitNo, "(1X,ES23.15E3)", advance="no") state%eActiveRDM2(i)
          if (mod(i, 5) == 0 .or. i == size(state%eActiveRDM2)) write (unitNo, *)
        end do
        write (unitNo, "(A)") "</2RDM Block>"
        write (unitNo, "(A)") "</Active 2-RDMs>"
      end if
    end if

    if (state%nQSpecies > 0) then
      write (unitNo, "(A)") "<Non-BO Quantum Species>"
      write (unitNo, "(A)") "<Number of Quantum Species>"
      write (unitNo, "(1X,I0)") state%nQSpecies
      write (unitNo, "(A)") "</Number of Quantum Species>"
      write (unitNo, "(A)") "<Coordinate Frame>"
      write (unitNo, "(A)") " body_frame"
      write (unitNo, "(A)") "</Coordinate Frame>"
      write (unitNo, "(A)") "<RDM Normalization>"
      write (unitNo, "(A)") " PARTICLE_COUNTING"
      write (unitNo, "(A)") "</RDM Normalization>"

      do s = 1, state%nQSpecies
        associate (qs => state%qSpecies(s))
          write (unitNo, "(A)") "<Quantum Species>"
          write (unitNo, "(A)") "<Species Symbol>"
          write (unitNo, "(1X,A)") trim(qs%symbol)
          write (unitNo, "(A)") "</Species Symbol>"
          write (unitNo, "(A)") "<Species Mass Me>"
          write (unitNo, "(1X,ES23.15E3)") qs%massMe
          write (unitNo, "(A)") "</Species Mass Me>"
          write (unitNo, "(A)") "<Species Charge>"
          write (unitNo, "(1X,ES23.15E3)") qs%charge
          write (unitNo, "(A)") "</Species Charge>"
          write (unitNo, "(A)") "<Species Spin>"
          write (unitNo, "(1X,ES23.15E3)") qs%spin
          write (unitNo, "(A)") "</Species Spin>"
          write (unitNo, "(A)") "<Species Statistics>"
          write (unitNo, "(1X,A)") trim(qs%statistics)
          write (unitNo, "(A)") "</Species Statistics>"
          write (unitNo, "(A)") "<Species Particle Count>"
          write (unitNo, "(1X,ES23.15E3)") qs%nParticles
          write (unitNo, "(A)") "</Species Particle Count>"
          write (unitNo, "(A)") "<Species Number of Primitives>"
          write (unitNo, "(1X,I0)") qs%nPrims
          write (unitNo, "(A)") "</Species Number of Primitives>"

          write (unitNo, "(A)") "<Species Primitive Centers>"
          do ip = 1, qs%nPrims
            write (unitNo, "(3(1X,ES23.15E3))") qs%primCenterXYZ(1, ip), qs%primCenterXYZ(2, ip), qs%primCenterXYZ(3, ip)
          end do
          write (unitNo, "(A)") "</Species Primitive Centers>"

          call wfx_write_int_block(unitNo, "Species Primitive Types", qs%nPrims, qs%primType)
          call wfx_write_real_block(unitNo, "Species Primitive Exponents", qs%nPrims, qs%primExp)

          write (unitNo, "(A)") "<Species Primitive Exponents Lx Ly Lz>"
          do ip = 1, qs%nPrims
            write (unitNo, "(3(1X,I0))") qs%primLXYZ(1, ip), qs%primLXYZ(2, ip), qs%primLXYZ(3, ip)
          end do
          write (unitNo, "(A)") "</Species Primitive Exponents Lx Ly Lz>"
          call wfx_write_basis_shell_archive(unitNo, "AIM Species Basis Shell", qs%basisShells)

          write (unitNo, "(A)") "<Species Natural Orbitals Count>"
          write (unitNo, "(1X,I0)") qs%nOrb
          write (unitNo, "(A)") "</Species Natural Orbitals Count>"
          call wfx_write_real_block(unitNo, "Species Natural Orbital Occupations", qs%nOrb, qs%moOcc)

          write (unitNo, "(A)") "<Species Natural Orbital Coefficients>"
          do im = 1, qs%nOrb
            do ip = 1, qs%nPrims
              write (unitNo, "(1X,ES23.15E3)", advance="no") qs%moPrimC(ip, im)
              if (mod(ip, 5) == 0 .or. ip == qs%nPrims) write (unitNo, *)
            end do
          end do
          write (unitNo, "(A)") "</Species Natural Orbital Coefficients>"

          if (qs%hasEA2RDM .and. allocated(qs%gammaEA)) then
            totalEA = size(qs%gammaEA, kind=8)
            write (unitNo, "(A)") "<Species Electron-Nucleus Pair 2-RDM>"
            write (unitNo, "(2(1X,I0))") qs%eaNEOrb, qs%eaNSpOrb
            do pairIndex = 1, totalEA
              write (unitNo, "(1X,ES23.15E3)", advance="no") qs%gammaEA(pairIndex)
              if (mod(pairIndex, 5_8) == 0 .or. pairIndex == totalEA) write (unitNo, *)
            end do
            write (unitNo, "(A)") "</Species Electron-Nucleus Pair 2-RDM>"
          end if

          write (unitNo, "(A)") "</Quantum Species>"
        end associate
      end do

      write (unitNo, "(A)") "</Non-BO Quantum Species>"
    end if

    call wfx_write_quantum_reference_centers(unitNo, state)
    call wfx_write_operator_record(unitNo, state)
    call wfx_write_energy_terms(unitNo, state)
    call wfx_write_rdm_archive(unitNo, state)

    write (unitNo, "(A)") "<End of WFX File>"
    close (unitNo)
    call execute_command_line("mv -f '"//trim(tmpPath)//"' '"//trim(path)//"'")
  end subroutine AimWfxExporter_writeFile

  subroutine wfx_write_int_block(unitNo, tag, n, arr)
    implicit none
    integer, intent(in) :: unitNo, n, arr(n)
    character(*), intent(in) :: tag
    integer :: i
    write (unitNo, "(A)") "<"//trim(tag)//">"
    do i = 1, n
      write (unitNo, "(1X,I0)", advance="no") arr(i)
      if (mod(i, 5) == 0 .or. i == n) write (unitNo, *)
    end do
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_int_block

  subroutine wfx_write_real_block(unitNo, tag, n, arr)
    implicit none
    integer, intent(in) :: unitNo, n
    real(8), intent(in) :: arr(n)
    character(*), intent(in) :: tag
    integer :: i
    write (unitNo, "(A)") "<"//trim(tag)//">"
    do i = 1, n
      write (unitNo, "(1X,ES23.15E3)", advance="no") arr(i)
      if (mod(i, 5) == 0 .or. i == n) write (unitNo, *)
    end do
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_real_block

  subroutine wfx_write_basis_shell_archive(unitNo, prefix, archive)
    implicit none
    integer, intent(in) :: unitNo
    character(*), intent(in) :: prefix
    type(AimBasisShellArchive), intent(in) :: archive
    integer :: i, p0, p1

    if (archive%nRecords <= 0 .or. archive%nPrimitives <= 0) return
    write (unitNo, "(A)") "<"//trim(prefix)//" Record Count>"
    write (unitNo, "(1X,I0)") archive%nRecords
    write (unitNo, "(A)") "</"//trim(prefix)//" Record Count>"
    write (unitNo, "(A)") "<"//trim(prefix)//" Records>"
    do i = 1, archive%nRecords
      p0 = archive%primitiveOffsets(i)
      p1 = archive%primitiveOffsets(i + 1)
      write (unitNo, "(6(1X,I0))") archive%center(i), archive%angularMomentum(i), archive%isCartesian(i), &
          archive%groupIndex(i), archive%coefficientsAreNormalized(i), p1 - p0
    end do
    write (unitNo, "(A)") "</"//trim(prefix)//" Records>"
    call wfx_write_int_block(unitNo, trim(prefix)//" Primitive Offsets", archive%nRecords + 1, archive%primitiveOffsets)
    call wfx_write_real_block(unitNo, trim(prefix)//" Primitive Exponents", archive%nPrimitives, archive%exponents)
    call wfx_write_real_block(unitNo, trim(prefix)//" Contraction Coefficients", archive%nPrimitives, &
                              archive%contractionCoefficients)
  end subroutine wfx_write_basis_shell_archive

  subroutine wfx_write_rdm_archive(unitNo, state)
    implicit none
    integer, intent(in) :: unitNo
    type(AimExportState), intent(in) :: state
    integer :: i, j, axis, maxRank, rankOrdinal
    integer, allocatable :: rankOrdinals(:)
    real(8) :: traces(2)

    if (state%rdmStateCount <= 0) return
    maxRank = 1
    if (state%rdmRecordCount > 0) maxRank = max(maxRank, maxval(state%rdmRecords%rank))
    allocate (rankOrdinals(maxRank))
    write (unitNo, "(A)") "<AIM RDM State Catalog>"
    do i = 1, state%rdmStateCount
      rankOrdinals = 0
      associate (root => state%rdmStates(i))
        write (unitNo, "(A)") "<AIM State Identity Record>"
        call wfx_write_i64_tag(unitNo, "AIM State ID", root%stateID)
        call wfx_write_identity_text_tag(unitNo, "AIM Producer", root%producer)
        call wfx_write_identity_text_tag(unitNo, "AIM Method", root%method)
        call wfx_write_int_tag(unitNo, "AIM Has Native Root", root%hasNativeRoot)
        if (root%hasNativeRoot /= 0) then
          call wfx_write_i64_tag(unitNo, "AIM Native Root", root%nativeRoot)
          call wfx_write_int_tag(unitNo, "AIM Native Root Index Base", root%rootIndexBase)
          call wfx_write_int_tag(unitNo, "AIM Native Root Resolved", root%rootResolved)
        end if
        call wfx_write_identity_text_tag(unitNo, "AIM State Symmetry", root%symmetry)
        call wfx_write_identity_text_tag(unitNo, "AIM State Spin Sector", root%spinSector)
        call wfx_write_int_tag(unitNo, "AIM Has State Multiplicity", root%hasMultiplicity)
        if (root%hasMultiplicity /= 0) call wfx_write_int_tag(unitNo, "AIM State Multiplicity", root%multiplicity)
        call wfx_write_int_tag(unitNo, "AIM Has State Spin Projection", root%hasSpinProjection)
        if (root%hasSpinProjection /= 0) &
          call wfx_write_real_tag(unitNo, "AIM State Spin Projection", root%spinProjection)
        call wfx_write_identity_text_tag(unitNo, "AIM State Label", root%label)
        call wfx_write_int_tag(unitNo, "AIM Has State Energy", root%hasEnergy)
        if (root%hasEnergy /= 0) call wfx_write_real_tag(unitNo, "AIM State Energy Hartree", root%energy)
        call wfx_write_int_tag(unitNo, "AIM Has Ensemble ID", root%hasEnsembleID)
        if (root%hasEnsembleID /= 0) call wfx_write_i64_tag(unitNo, "AIM Ensemble ID", root%ensembleID)
        call wfx_write_identity_text_tag(unitNo, "AIM Ensemble Label", root%ensembleLabel)
        call wfx_write_int_tag(unitNo, "AIM Has Ensemble Member", root%hasEnsembleMember)
        if (root%hasEnsembleMember /= 0) call wfx_write_int_tag(unitNo, "AIM Ensemble Member", root%ensembleMember)
        call wfx_write_int_tag(unitNo, "AIM Has Ensemble Weight", root%hasEnsembleWeight)
        if (root%hasEnsembleWeight /= 0) call wfx_write_real_tag(unitNo, "AIM Ensemble Weight", root%ensembleWeight)
        call wfx_write_int_tag(unitNo, "AIM State Solved", root%solved)
        call wfx_write_int_tag(unitNo, "AIM State Converged", root%converged)
        call wfx_write_int_tag(unitNo, "AIM State Selected", root%selected)
        call wfx_write_identity_text_tag(unitNo, "AIM State Data Status", root%dataStatus)
        if (root%selected /= 0) then
          call wfx_write_rdm_block_link(unitNo, -1_8, 1_8, 1, "PRIMARY_ORBITALS", "PRIMARY_ORBITALS")
        end if
        do j = 1, state%rdmRecordCount
          if (state%rdmRecords(j)%braStateID /= root%stateID .and. &
              state%rdmRecords(j)%ketStateID /= root%stateID) cycle
          rankOrdinal = state%rdmRecords(j)%rank
          if (rankOrdinal < 1 .or. rankOrdinal > maxRank) then
            call Exception_stopError("Invalid rank on GASSCF RDM state link", "wfx_write_rdm_archive")
          end if
          rankOrdinals(rankOrdinal) = rankOrdinals(rankOrdinal) + 1
          call wfx_write_rdm_block_link(unitNo, state%rdmRecords(j)%recordID, &
               int(state%rdmRecords(j)%rank, 8), rankOrdinals(rankOrdinal), &
               state%rdmRecords(j)%densityKind, "RDM_BLOCK")
        end do
        write (unitNo, "(A)") "</AIM State Identity Record>"
      end associate
    end do
    write (unitNo, "(A)") "</AIM RDM State Catalog>"

    if (state%rdmBasisRootCount > 0) then
      write (unitNo, "(A)") "<AIM RDM Basis Maps>"
      do i = 1, state%rdmBasisRootCount
        write (unitNo, "(A)") "<AIM RDM Basis Root>"
        call wfx_write_text_tag(unitNo, "AIM RDM Basis ID", state%rdmBasisRoots(i)%basisID)
        call wfx_write_i64_tag(unitNo, "AIM RDM Basis Function Count", state%rdmBasisRoots(i)%nFunctions)
        write (unitNo, "(A)") "</AIM RDM Basis Root>"
      end do
      write (unitNo, "(A)") "</AIM RDM Basis Maps>"
    end if

    if (state%rdmRecordCount > 0) then
      write (unitNo, "(A)") "<AIM RDM Tensor Blocks>"
      do i = 1, state%rdmRecordCount
        associate (record => state%rdmRecords(i))
          write (unitNo, "(A)") "<AIM RDM Tensor Block>"
          call wfx_write_i64_tag(unitNo, "AIM RDM Record ID", record%recordID)
          call wfx_write_i64_tag(unitNo, "AIM Bra State ID", record%braStateID)
          call wfx_write_i64_tag(unitNo, "AIM Ket State ID", record%ketStateID)
          call wfx_write_int_tag(unitNo, "AIM RDM Rank", record%rank)
          do axis = 1, record%nAxes
            call wfx_write_text_tag(unitNo, "AIM RDM Species Axis", record%speciesAxis(axis))
            call wfx_write_text_tag(unitNo, "AIM RDM Basis Axis", record%basisAxis(axis))
            call wfx_write_text_tag(unitNo, "AIM RDM Spin Component Axis", record%spinAxis(axis))
            call wfx_write_i64_tag(unitNo, "AIM RDM Axis Dimension", record%dimensions(axis))
          end do
          call wfx_write_text_tag(unitNo, "AIM RDM Density Kind", record%densityKind)
          call wfx_write_text_tag(unitNo, "AIM RDM Normalization", record%normalization)
          call wfx_write_text_tag(unitNo, "AIM RDM Basis Scope", record%basisScope)
          call wfx_write_text_tag(unitNo, "AIM RDM Representation", record%representation)
          call wfx_write_text_tag(unitNo, "AIM RDM Index Convention", record%indexConvention)
          if (len_trim(record%sourceIndexConvention) > 0) then
            call wfx_write_text_tag(unitNo, "AIM RDM Source Index Convention", record%sourceIndexConvention)
            write (unitNo, "(A)") "<AIM RDM Source Axis Permutation>"
            write (unitNo, "(4(1X,I0))") record%sourceAxisPermutation(1:record%nAxes)
            write (unitNo, "(A)") "</AIM RDM Source Axis Permutation>"
          end if
          call wfx_write_text_tag(unitNo, "AIM RDM Metric Convention", record%metricConvention)
          call wfx_write_text_tag(unitNo, "AIM RDM Label", record%label)
          call wfx_write_int_tag(unitNo, "AIM RDM Has Trace", record%hasTrace)
          if (record%hasTrace /= 0) then
            traces = [record%traceReal, record%traceImag]
            call wfx_write_real_values_tag(unitNo, "AIM RDM Trace", 2, traces)
          end if
          call wfx_write_int_tag(unitNo, "AIM RDM Has Expected Trace", record%hasExpectedTrace)
          if (record%hasExpectedTrace /= 0) then
            traces = [record%expectedTraceReal, record%expectedTraceImag]
            call wfx_write_real_values_tag(unitNo, "AIM RDM Expected Trace", 2, traces)
          end if
          call wfx_write_real_tag(unitNo, "AIM RDM Trace Tolerance", record%traceTolerance)
          call wfx_write_int_tag(unitNo, "AIM RDM Trace Verified", record%traceVerified)
          call wfx_write_real_values_tag(unitNo, "AIM RDM Real Values", size(record%realValues), record%realValues)
          write (unitNo, "(A)") "</AIM RDM Tensor Block>"
        end associate
      end do
      write (unitNo, "(A)") "</AIM RDM Tensor Blocks>"
    end if

    if (state%rdmCoverageCount > 0) then
      write (unitNo, "(A)") "<AIM RDM Coverage>"
      do i = 1, state%rdmCoverageCount
        associate (coverage => state%rdmCoverage(i))
          write (unitNo, "(A)") "<AIM RDM Coverage Record>"
          call wfx_write_i64_tag(unitNo, "AIM State ID", coverage%stateID)
          call wfx_write_int_tag(unitNo, "AIM RDM Rank", coverage%rank)
          do axis = 1, coverage%speciesCount
            call wfx_write_text_tag(unitNo, "AIM RDM Species Leg", coverage%speciesLeg(axis))
          end do
          call wfx_write_text_tag(unitNo, "AIM Density Kind", coverage%densityKind)
          call wfx_write_text_tag(unitNo, "AIM RDM Coverage Status", coverage%status)
          call wfx_write_text_tag(unitNo, "AIM RDM Coverage Reason", coverage%reason)
          write (unitNo, "(A)") "</AIM RDM Coverage Record>"
        end associate
      end do
      write (unitNo, "(A)") "</AIM RDM Coverage>"
    end if
    deallocate (rankOrdinals)
  end subroutine wfx_write_rdm_archive

  subroutine wfx_write_rdm_block_link(unitNo, recordID, rank, ordinal, densityKind, storage)
    implicit none
    integer, intent(in) :: unitNo, ordinal
    integer(8), intent(in) :: recordID, rank
    character(*), intent(in) :: densityKind, storage

    if (ordinal < 1) call Exception_stopError("Invalid WFX RDM block ordinal", "wfx_write_rdm_block_link")
    write (unitNo, "(A)") "<AIM RDM Block Link>"
    call wfx_write_i64_tag(unitNo, "AIM RDM Record ID", recordID)
    call wfx_write_i64_tag(unitNo, "AIM RDM Rank", rank)
    call wfx_write_text_tag(unitNo, "AIM Density Kind", densityKind)
    call wfx_write_int_tag(unitNo, "AIM WFX State Ordinal", ordinal)
    call wfx_write_text_tag(unitNo, "AIM RDM Storage", storage)
    write (unitNo, "(A)") "</AIM RDM Block Link>"
  end subroutine wfx_write_rdm_block_link

  !> Text of a state identity record: AIM exposes it through a 128-byte field, so a longer value is a
  !! programming error, not data to truncate.
  subroutine wfx_write_identity_text_tag(unitNo, tag, value)
    implicit none
    integer, intent(in) :: unitNo
    character(*), intent(in) :: tag, value
    if (len_trim(value) > 127) then
      call Exception_stopError("State identity text longer than 127 bytes: "//trim(tag), "wfx_write_identity_text_tag")
    end if
    call wfx_write_text_tag(unitNo, tag, value)
  end subroutine wfx_write_identity_text_tag

  !> <AIM Quantum Reference Centers>: standard-array centres that stand for quantum nuclei (charge 0).
  subroutine wfx_write_quantum_reference_centers(unitNo, state)
    implicit none
    integer, intent(in) :: unitNo
    type(AimExportState), intent(in) :: state
    integer :: k
    if (state%nRefCentres <= 0) return
    write (unitNo, "(A)") "<AIM Quantum Reference Centers>"
    write (unitNo, "(A)") " centre_index species_index particle_index"
    do k = 1, state%nRefCentres
      write (unitNo, "(3(1X,I0))") state%refCentre(k), state%refSpecies(k), state%refParticle(k)
    end do
    write (unitNo, "(A)") "</AIM Quantum Reference Centers>"
  end subroutine wfx_write_quantum_reference_centers

  !> <AIM Multicomponent Operator> (proposed layout AIM-MC-EXPORT-1).
  subroutine wfx_write_operator_record(unitNo, state)
    implicit none
    integer, intent(in) :: unitNo
    type(AimExportState), intent(in) :: state
    integer :: k, j

    write (unitNo, "(A)") "<AIM Multicomponent Operator>"
    call wfx_write_text_tag(unitNo, "AIM Operator Layout Version", "AIM-MC-EXPORT-1 openLOWDIN proposed")
    call wfx_write_text_tag(unitNo, "AIM Operator Class", "NONRELATIVISTIC_COULOMB")
    call wfx_write_text_tag(unitNo, "AIM Operator Nuclear Treatment", state%nuclearTreatment)
    call wfx_write_text_tag(unitNo, "AIM Operator Method", state%operatorMethod)
    call wfx_write_text_tag(unitNo, "AIM Operator Model Label", state%model)
    call wfx_write_int_tag(unitNo, "AIM Operator Quantum Nuclei Are Point Charges", 0)
    call wfx_write_text_tag(unitNo, "AIM Operator Exchange Fraction", state%exchangeFractionNote)
    call wfx_write_text_tag(unitNo, "AIM Operator Density Functional", state%densityFunctional)
    call wfx_write_text_tag(unitNo, "AIM Operator Interspecies Correlation", state%interspeciesCorrelation)
    call wfx_write_text_tag(unitNo, "AIM Operator Solvent", state%solvent)
    call wfx_write_text_tag(unitNo, "AIM Operator External Terms", state%externalTerms)
    call wfx_write_text_tag(unitNo, "AIM Operator Kinetic Modifiers", state%kineticModifiers)
    call wfx_write_int_tag(unitNo, "AIM Operator Fixed Charge Count", state%nFixedCharges)
    call wfx_write_text_tag(unitNo, "AIM Operator Energy Terms Status", state%ledger%status)
    if (state%hasElectrons) then
      call wfx_write_text_tag(unitNo, "AIM Operator Electron Orbital Set", state%orbitalSetKind)
      write (unitNo, "(A)") "<AIM Operator Electron Orbital Set Check>"
      write (unitNo, "(1X,A,1X,ES23.15E3)") "gram_deviation", state%orbitalGramDeviation
      write (unitNo, "(1X,A,1X,ES23.15E3)") "projection_residual", state%orbitalProjectionResidual
      write (unitNo, "(1X,A,1X,I0)") "alpha_orbitals", state%nAlphaOrbitals
      write (unitNo, "(1X,A,1X,I0)") "beta_orbitals", state%nBetaOrbitals
      write (unitNo, "(1X,A,1X,I0)") "exported_orbitals", state%nEMO
      write (unitNo, "(A)") "</AIM Operator Electron Orbital Set Check>"
    end if
    call wfx_write_int_tag(unitNo, "AIM Operator Species Count", state%nOpSpecies)
    do k = 1, state%nOpSpecies
      associate (op => state%opSpecies(k))
        write (unitNo, "(A)") "<AIM Operator Species>"
        call wfx_write_int_tag(unitNo, "AIM Species Index", op%index)
        call wfx_write_text_tag(unitNo, "AIM Species Symbol", op%symbol)
        call wfx_write_text_tag(unitNo, "AIM Species Kind", op%kind)
        call wfx_write_real_tag(unitNo, "AIM Species Mass Me", op%massMe)
        call wfx_write_real_tag(unitNo, "AIM Species Charge", op%charge)
        call wfx_write_real_tag(unitNo, "AIM Species Spin", op%spin)
        call wfx_write_text_tag(unitNo, "AIM Species Statistics", op%statistics)
        call wfx_write_real_tag(unitNo, "AIM Species Particle Count", op%nParticles)
        call wfx_write_text_tag(unitNo, "AIM Species Spin Sector", op%spinSector)
        if (trim(op%kind) == "ELECTRON") then
          write (unitNo, "(A)") "<AIM Species Spin Counts>"
          write (unitNo, "(2(1X,I0))") op%nAlpha, op%nBeta
          write (unitNo, "(A)") "</AIM Species Spin Counts>"
        end if
        if (op%nRefCenters > 0) then
          write (unitNo, "(A)") "<AIM Species Reference Centers>"
          write (unitNo, "(*(1X,I0))") (op%refCenters(j), j=1, op%nRefCenters)
          write (unitNo, "(A)") "</AIM Species Reference Centers>"
        end if
        write (unitNo, "(A)") "</AIM Operator Species>"
      end associate
    end do
    write (unitNo, "(A)") "</AIM Multicomponent Operator>"
  end subroutine wfx_write_operator_record

  !> <AIM Native Energy Terms> (DIRAC contract) and <AIM Multicomponent Energy Components>.
  subroutine wfx_write_energy_terms(unitNo, state)
    implicit none
    integer, intent(in) :: unitNo
    type(AimExportState), intent(in) :: state
    integer :: k
    character(32) :: tokenA, tokenB

    if (.not. state%ledger%present) return
    write (unitNo, "(A)") "<AIM Native Energy Terms>"
    write (unitNo, "(A)") " STATE "//trim(state%ledger%stateTag)
    write (unitNo, "(A)") " IDENTITY "//trim(state%ledger%identity)
    do k = 1, state%ledger%nTerms
      write (unitNo, "(1X,A,1X,ES24.16E3)") trim(state%ledger%terms(k)%name), state%ledger%terms(k)%value
    end do
    write (unitNo, "(A)") "</AIM Native Energy Terms>"

    write (unitNo, "(A)") "<AIM Multicomponent Energy Components>"
    write (unitNo, "(A)") " STATE "//trim(state%ledger%stateTag)
    write (unitNo, "(A)") " IDENTITY total = sum of the lines below; species are symbols of the operator table, - when unused"
    do k = 1, state%ledger%nComponents
      associate (c => state%ledger%components(k))
        tokenA = "-"
        tokenB = "-"
        if (c%speciesA > 0) tokenA = state%opSpecies(c%speciesA)%symbol
        if (c%speciesB > 0) tokenB = state%opSpecies(c%speciesB)%symbol
        write (unitNo, "(1X,A,1X,A,1X,A,1X,ES24.16E3)") trim(c%class), trim(tokenA), trim(tokenB), c%value
      end associate
    end do
    write (unitNo, "(A)") "</AIM Multicomponent Energy Components>"
  end subroutine wfx_write_energy_terms

  subroutine wfx_write_text_tag(unitNo, tag, value)
    implicit none
    integer, intent(in) :: unitNo
    character(*), intent(in) :: tag, value
    write (unitNo, "(A)") "<"//trim(tag)//">"
    write (unitNo, "(1X,A)") trim(value)
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_text_tag

  subroutine wfx_write_int_tag(unitNo, tag, value)
    implicit none
    integer, intent(in) :: unitNo, value
    character(*), intent(in) :: tag
    write (unitNo, "(A)") "<"//trim(tag)//">"
    write (unitNo, "(1X,I0)") value
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_int_tag

  subroutine wfx_write_i64_tag(unitNo, tag, value)
    implicit none
    integer, intent(in) :: unitNo
    integer(8), intent(in) :: value
    character(*), intent(in) :: tag
    write (unitNo, "(A)") "<"//trim(tag)//">"
    write (unitNo, "(1X,I0)") value
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_i64_tag

  subroutine wfx_write_real_tag(unitNo, tag, value)
    implicit none
    integer, intent(in) :: unitNo
    real(8), intent(in) :: value
    character(*), intent(in) :: tag
    write (unitNo, "(A)") "<"//trim(tag)//">"
    write (unitNo, "(1X,ES23.15E3)") value
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_real_tag

  subroutine wfx_write_real_values_tag(unitNo, tag, n, values)
    implicit none
    integer, intent(in) :: unitNo, n
    integer :: i
    real(8), intent(in) :: values(n)
    character(*), intent(in) :: tag
    write (unitNo, "(A)") "<"//trim(tag)//">"
    do i = 1, n
      write (unitNo, "(1X,ES23.15E3)", advance="no") values(i)
      if (mod(i, 5) == 0 .or. i == n) write (unitNo, *)
    end do
    write (unitNo, "(A)") "</"//trim(tag)//">"
  end subroutine wfx_write_real_values_tag

  subroutine AimWfxExporter_exportDefault(outPath)
    implicit none
    character(*), intent(out) :: outPath
    type(AimExportState) :: state
    character(256) :: basePrefix

    call AimStateBuilder_getExportPrefix(basePrefix)
    outPath = trim(basePrefix)//".aim.wfx"
    call AimStateBuilder_build(state)
    if (state%refused) then
      call AimStateBuilder_reportRefusal(state, ".", trim(basePrefix))
      outPath = ""
    else
      call AimWfxExporter_writeFile(state, trim(outPath))
    end if
    call AimStateBuilder_destroy(state)
  end subroutine AimWfxExporter_exportDefault

  subroutine AimWfxExporter_autoExportFromEnv()
    implicit none
    character(512) :: exportDir, basePrefix, wfxPath
    integer :: dirLen
    type(AimExportState) :: state

    call get_environment_variable("OPENLOWDIN_AIM_EXPORT_DIR", exportDir, length=dirLen)
    if (dirLen <= 0) return

    call execute_command_line("mkdir -p '"//trim(adjustl(exportDir))//"'")
    call AimStateBuilder_getExportPrefix(basePrefix)
    wfxPath = trim(adjustl(exportDir))//"/"//trim(basePrefix)//".in.wfx"

    call AimStateBuilder_build(state)
    if (state%refused) then
      call AimStateBuilder_reportRefusal(state, trim(adjustl(exportDir)), trim(basePrefix))
      call AimStateBuilder_destroy(state)
      return
    end if
    call AimWfxExporter_writeFile(state, trim(wfxPath))
    call AimStateBuilder_destroy(state)
    write (*, "(A,A)") " [AIM-WFX-3.0] Exported: ", trim(wfxPath)
  end subroutine AimWfxExporter_autoExportFromEnv

end module AimWfxExporter_
