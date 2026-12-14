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
!! @brief Input parser and per-species GAS descriptor for APMO-SA-GASSCF
!!        (N_GAS = 1..8 subspaces per quantum species).
!!
module InputGAS_
  use Exception_
  use CONTROL_
  use MolecularSystem_
  use InputCI_
  use String_
  implicit none

  integer, parameter, public :: GASSCF_MAX_SPACES = 8

  type, public :: InputGAS
    character(50) :: species
    integer :: ngas
    integer :: frozenCore
    integer :: gasOrb(GASSCF_MAX_SPACES)
    integer :: minOcc(GASSCF_MAX_SPACES)
    integer :: maxOcc(GASSCF_MAX_SPACES)
    logical :: isExplicit
  end type InputGAS

  character(50) :: InputGAS_species
  integer :: InputGAS_ngas
  integer :: InputGAS_frozenCore
  integer :: InputGAS_gasOrb(GASSCF_MAX_SPACES)
  integer :: InputGAS_minOcc(GASSCF_MAX_SPACES)
  integer :: InputGAS_maxOcc(GASSCF_MAX_SPACES)

  NAMELIST /InputGASNamelist/ &
    InputGAS_species, &
    InputGAS_ngas, &
    InputGAS_frozenCore, &
    InputGAS_gasOrb, &
    InputGAS_minOcc, &
    InputGAS_maxOcc

  type(InputGAS), allocatable, public :: InputGAS_Instance(:)

  public :: &
    InputGAS_constructor, &
    InputGAS_destructor, &
    InputGAS_load

contains

  subroutine InputGAS_constructor()
    implicit none
    integer :: ssize

    ssize = MolecularSystem_getNumberOfQuantumSpecies()
    if (allocated(InputGAS_Instance)) deallocate (InputGAS_Instance)
    allocate (InputGAS_Instance(ssize))

    InputGAS_Instance(:)%species = ""
    InputGAS_Instance(:)%ngas = 0
    InputGAS_Instance(:)%frozenCore = 0
    InputGAS_Instance(:)%isExplicit = .false.
    do ssize = 1, size(InputGAS_Instance)
      InputGAS_Instance(ssize)%gasOrb = 0
      InputGAS_Instance(ssize)%minOcc = 0
      InputGAS_Instance(ssize)%maxOcc = 0
    end do
  end subroutine InputGAS_constructor

  subroutine InputGAS_destructor()
    implicit none
    if (allocated(InputGAS_Instance)) deallocate (InputGAS_Instance)
  end subroutine InputGAS_destructor

  subroutine InputGAS_load(numberOfSpeciesInGAS)
    implicit none
    integer, intent(in) :: numberOfSpeciesInGAS

    integer :: i, newID, stat, nspecies
    integer :: nCore, nTot, nPart, nActPart, remOrb, nOccAct, nVirAct
    character(100) :: auxFile

    nspecies = MolecularSystem_getNumberOfQuantumSpecies()
    if (.not. allocated(InputGAS_Instance)) call InputGAS_constructor()

    if (numberOfSpeciesInGAS > 0) then
      auxFile = trim(CONTROL_instance%INPUT_FILE)//"aux"
      open (unit=4, file=trim(auxFile), status="old")
      rewind (4)

      do i = 1, numberOfSpeciesInGAS
        InputGAS_species = ""
        InputGAS_ngas = 1
        InputGAS_frozenCore = 0
        InputGAS_gasOrb = 0
        InputGAS_minOcc = 0
        InputGAS_maxOcc = 0

        read (4, NML=InputGASNamelist, iostat=stat)
        if (stat > 0) then
          close (4)
          call Exception_stopError("Error reading INPUT_GAS namelist", "InputGAS_load")
        else if (stat < 0) then
          exit
        end if

        if (trim(InputGAS_species) /= "") then
          newID = MolecularSystem_getSpeciesIDFromSymbol(trim(String_getUppercase(InputGAS_species)))
          if (newID <= 0) then
            newID = MolecularSystem_getSpeciesID(trim(String_getUppercase(InputGAS_species)))
          end if
          if (newID <= 0 .or. newID > nspecies) then
            close (4)
            call Exception_stopError("Unknown species in INPUT_GAS: "//trim(InputGAS_species), "InputGAS_load")
          end if
          if (InputGAS_ngas < 1 .or. InputGAS_ngas > GASSCF_MAX_SPACES) then
            close (4)
            call Exception_stopError("ngas must be in 1..8 for species "//trim(InputGAS_species), "InputGAS_load")
          end if

          InputGAS_Instance(newID)%species = MolecularSystem_getNameOfSpecies(newID)
          InputGAS_Instance(newID)%ngas = InputGAS_ngas
          InputGAS_Instance(newID)%frozenCore = max(0, InputGAS_frozenCore)
          InputGAS_Instance(newID)%gasOrb = InputGAS_gasOrb
          InputGAS_Instance(newID)%minOcc = InputGAS_minOcc
          InputGAS_Instance(newID)%maxOcc = InputGAS_maxOcc
          InputGAS_Instance(newID)%isExplicit = .true.
        end if
      end do
      close (4)
    end if

    !! Populate automatic GAS defaults for any species not explicitly listed
    do i = 1, nspecies
      if (InputGAS_Instance(i)%isExplicit) cycle

      InputGAS_Instance(i)%species = MolecularSystem_getNameOfSpecies(i)
      nTot = MolecularSystem_getTotalNumberOfContractions(i)
      nPart = int(MolecularSystem_getOcupationNumber(i))

      nCore = 0
      if (allocated(InputCI_Instance)) then
        if (i <= size(InputCI_Instance)) nCore = max(0, InputCI_Instance(i)%coreOrbitals)
      end if
      nActPart = max(0, nPart - nCore)
      remOrb = max(0, nTot - nCore)

      if (remOrb == 0 .or. nActPart == 0) then
        InputGAS_Instance(i)%ngas = 1
        InputGAS_Instance(i)%frozenCore = nCore
        InputGAS_Instance(i)%gasOrb(1) = remOrb
        InputGAS_Instance(i)%minOcc(1) = nActPart
        InputGAS_Instance(i)%maxOcc(1) = nActPart
      else if (nActPart == remOrb) then
        InputGAS_Instance(i)%ngas = 1
        InputGAS_Instance(i)%frozenCore = nCore
        InputGAS_Instance(i)%gasOrb(1) = remOrb
        InputGAS_Instance(i)%minOcc(1) = nActPart
        InputGAS_Instance(i)%maxOcc(1) = nActPart
      else if (remOrb <= 8) then
        !! Full 2-GAS active space covering occupied (GAS1) and virtual (GAS2) orbitals
        nOccAct = nActPart
        nVirAct = remOrb - nOccAct
        InputGAS_Instance(i)%ngas = 2
        InputGAS_Instance(i)%frozenCore = nCore
        InputGAS_Instance(i)%gasOrb(1) = nOccAct
        InputGAS_Instance(i)%minOcc(1) = max(0, nActPart - min(2, nOccAct))
        InputGAS_Instance(i)%maxOcc(1) = nActPart
        InputGAS_Instance(i)%gasOrb(2) = nVirAct
        InputGAS_Instance(i)%minOcc(2) = nActPart
        InputGAS_Instance(i)%maxOcc(2) = nActPart
      else
        !! Compact active window around Fermi level with 2-GAS partition
        nOccAct = min(2, nActPart)
        nCore = nPart - nOccAct
        nVirAct = min(4, nTot - nPart)
        InputGAS_Instance(i)%ngas = 2
        InputGAS_Instance(i)%frozenCore = nCore
        InputGAS_Instance(i)%gasOrb(1) = nOccAct
        InputGAS_Instance(i)%minOcc(1) = max(0, nOccAct - min(2, nOccAct))
        InputGAS_Instance(i)%maxOcc(1) = nOccAct
        InputGAS_Instance(i)%gasOrb(2) = nVirAct
        InputGAS_Instance(i)%minOcc(2) = nOccAct
        InputGAS_Instance(i)%maxOcc(2) = nOccAct
      end if
    end do

  end subroutine InputGAS_load

end module InputGAS_
