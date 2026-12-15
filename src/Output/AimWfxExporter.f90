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
!! Exports unrolled electronic Cartesian GTO primitives, MOs/NOs, and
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

contains

  subroutine AimWfxExporter_writeFile(state, path)
    implicit none
    type(AimExportState), intent(in) :: state
    character(*), intent(in) :: path

    integer :: unitNo, i, im, ip, s
    integer(8) :: pairIndex, totalEA
    character(512) :: tmpPath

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
      write (unitNo, "(1X,ES23.15E3)") sum(state%atomicZ(1:state%nAtoms)) - state%nElectrons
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
      write (unitNo, "(A)") "<Electronic Spin Multiplicity>"
      write (unitNo, "(1X,I0)") state%multiplicity
      write (unitNo, "(A)") "</Electronic Spin Multiplicity>"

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

      if (state%hasActiveERDM .and. state%nEActive > 0 .and. &
          allocated(state%eActiveRDM1) .and. allocated(state%eActiveRDM2)) then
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

  subroutine AimWfxExporter_exportDefault(outPath)
    implicit none
    character(*), intent(out) :: outPath
    type(AimExportState) :: state
    character(256) :: basePrefix

    call AimStateBuilder_getExportPrefix(basePrefix)
    outPath = trim(basePrefix)//".aim.wfx"
    call AimStateBuilder_build(state)
    call AimWfxExporter_writeFile(state, trim(outPath))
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
    call AimWfxExporter_writeFile(state, trim(wfxPath))
    call AimStateBuilder_destroy(state)
    write (*, "(A,A)") " [AIM-WFX-3.0] Exported: ", trim(wfxPath)
  end subroutine AimWfxExporter_autoExportFromEnv

end module AimWfxExporter_
