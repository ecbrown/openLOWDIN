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
!! @brief Shared multicomponent AIM state extraction from MolecularSystem,
!!        lowdin.wfn, Matrices.ci, and lowdin.gasscf into unrolled Cartesian
!!        GTO primitives (Keith types 1..84), MOs/NOs, and pair 2-RDMs.
!!
module AimStateBuilder_
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use CONTROL_
  use Exception_
  use Matrix_
  use Vector_
  use String_
  use MolecularSystem_
  use ContractedGaussian_
  implicit none

  !! Distinguish the native-MO 1-RDM archive from the selected legacy WFX
  !! primitive-orbital 1-RDM, whose compatibility token remains CI_UNRELAXED.
  character(*), parameter :: GASSCF_RDM_1_DENSITY_KIND = "GASSCF_NATIVE_CI_UNRELAXED"
  character(*), parameter :: GASSCF_RDM_DENSITY_KIND = "CI_UNRELAXED"

  type, public :: AimBasisShellArchive
    integer :: nRecords = 0
    integer :: nPrimitives = 0
    integer, allocatable :: center(:)                  !! 1-based WFX index; species-local for quantum species
    integer, allocatable :: angularMomentum(:)
    integer, allocatable :: isCartesian(:)
    integer, allocatable :: groupIndex(:)              !! zero-based native shell group
    integer, allocatable :: coefficientsAreNormalized(:)
    integer, allocatable :: primitiveOffsets(:)        !! zero-based
    real(8), allocatable :: exponents(:)
    real(8), allocatable :: contractionCoefficients(:) !! raw input coefficients
  end type AimBasisShellArchive

  type, public :: AimRDMStateExport
    integer(8) :: stateID = -1_8
    integer(8) :: nativeRoot = -1_8
    integer(8) :: ensembleID = -1_8
    integer :: rootIndexBase = 1
    integer :: rootResolved = 1
    integer :: hasEnsembleID = 1
    integer :: ensembleMember = 0
    integer :: hasEnsembleMember = 1
    integer :: hasMultiplicity = 0
    integer :: multiplicity = 0
    integer :: hasSpinProjection = 0
    real(8) :: spinProjection = 0.0_8
    integer :: hasEnergy = 1
    real(8) :: energy = 0.0_8
    integer :: hasEnsembleWeight = 1
    real(8) :: ensembleWeight = 0.0_8
    integer :: solved = 1
    integer :: converged = 0
    integer :: selected = 0
    character(64) :: producer = "openLOWDIN"
    character(64) :: method = "APMO-SA-GASSCF"
    character(64) :: symmetry = "UNRESOLVED"
    character(64) :: spinSector = "UNRESOLVED"
    character(128) :: label = ""
    character(128) :: ensembleLabel = "SA-GASSCF state-average ensemble"
    character(256) :: dataStatus = &
      "Point-group symmetry and total-spin multiplicity unresolved; active-space 2-RDM coverage is explicit."
  end type AimRDMStateExport

  type, public :: AimRDMBasisRootExport
    character(128) :: basisID = ""
    integer(8) :: nFunctions = 0_8
  end type AimRDMBasisRootExport

  type, public :: AimRDMRecordExport
    integer(8) :: recordID = -1_8
    integer(8) :: braStateID = -1_8
    integer(8) :: ketStateID = -1_8
    integer :: rank = 0
    integer :: nAxes = 0
    character(64) :: speciesAxis(4) = ""
    character(128) :: basisAxis(4) = ""
    character(32) :: spinAxis(4) = ""
    integer(8) :: dimensions(4) = 0_8
    integer(8) :: valueCount = 0_8
    character(64) :: densityKind = "CI_UNRELAXED"
    character(32) :: normalization = "PARTICLE_COUNTING"
    character(32) :: basisScope = ""
    character(32) :: representation = "dense_real_row_major"
    character(48) :: indexConvention = "aim.rdm.normal_ordered.v1"
    character(64) :: sourceIndexConvention = ""
    integer(8) :: sourceAxisPermutation(4) = 0_8
    character(32) :: metricConvention = "orthonormal_delta"
    character(128) :: label = ""
    integer :: hasTrace = 1
    real(8) :: traceReal = 0.0_8
    real(8) :: traceImag = 0.0_8
    integer :: hasExpectedTrace = 1
    real(8) :: expectedTraceReal = 0.0_8
    real(8) :: expectedTraceImag = 0.0_8
    real(8) :: traceTolerance = 1.0D-8
    integer :: traceVerified = 1
    real(8), allocatable :: realValues(:)
  end type AimRDMRecordExport

  type, public :: AimRDMCoverageExport
    integer(8) :: stateID = -1_8
    integer :: rank = 0
    integer :: speciesCount = 0
    character(64) :: speciesLeg(2) = ""
    character(64) :: densityKind = "CI_UNRELAXED"
    character(32) :: status = ""
    character(192) :: reason = ""
  end type AimRDMCoverageExport

  type, public :: AimSpeciesExport
    character(32) :: symbol = ""
    character(32) :: name = ""
    character(16) :: statistics = "FERMION"
    integer :: speciesID = 0
    integer :: statsCode = 1    !! 1=FERMION, 2=BOSON
    real(8) :: massMe = 1.0_8
    real(8) :: charge = 0.0_8
    real(8) :: spin = 0.5_8
    real(8) :: nParticles = 0.0_8
    integer :: nPrims = 0
    real(8), allocatable :: primCenterXYZ(:, :) !! (3, nPrims) Bohr
    integer, allocatable :: primType(:)         !! (nPrims) Keith 1..84
    integer, allocatable :: primLXYZ(:, :)      !! (3, nPrims)
    real(8), allocatable :: primExp(:)          !! (nPrims)
    type(AimBasisShellArchive) :: basisShells
    integer :: nOrb = 0
    real(8), allocatable :: moOcc(:)            !! (nOrb)
    real(8), allocatable :: moPrimC(:, :)       !! (nPrims, nOrb)
    logical :: hasEA2RDM = .false.
    integer :: eaNEOrb = 0
    integer :: eaNSpOrb = 0
    real(8), allocatable :: gammaEA(:)          !! row-major [e_orb*sp_orb, e_orb*sp_orb]
  end type AimSpeciesExport

  type, public :: AimExportState
    character(256) :: title = "openLOWDIN APMO Wavefunction"
    character(128) :: model = "APMO-HF"
    integer :: nAtoms = 0
    real(8), allocatable :: atomicZ(:)          !! (nAtoms)
    real(8), allocatable :: atomXYZ(:, :)       !! (3, nAtoms) Bohr
    real(8) :: totalEnergy = 0.0_8
    real(8) :: virialRatio = 2.0_8
    real(8) :: nElectrons = 0.0_8
    integer :: nAlpha = 0
    integer :: nBeta = 0
    integer :: multiplicity = 1
    integer :: xcTier = 4                       !! 1=EXACT_2RDM, 3=KS_DFT, 4=HF_EXCHANGE, 5=UNAVAILABLE
    logical :: pairDensityUnavailable = .false.
    logical :: noExchange = .false.
    logical :: hasElectrons = .false.
    integer :: nEPrims = 0
    integer, allocatable :: ePrimCtr(:)         !! (nEPrims) 1-based
    integer, allocatable :: ePrimType(:)        !! (nEPrims) Keith 1..84
    integer, allocatable :: ePrimLXYZ(:, :)     !! (3, nEPrims)
    real(8), allocatable :: ePrimExp(:)         !! (nEPrims)
    logical :: hasSeparateElectronBasisShells = .false.
    type(AimBasisShellArchive) :: eBasisShells
    type(AimBasisShellArchive) :: eBetaBasisShells
    integer :: nEMO = 0
    real(8), allocatable :: eMOOcc(:)           !! (nEMO)
    real(8), allocatable :: eMOEnergy(:)        !! (nEMO)
    integer, allocatable :: eMOSpin(:)          !! (nEMO) 0=both, 1=alpha, 2=beta
    real(8), allocatable :: eMOPrimC(:, :)      !! (nEPrims, nEMO)
    logical :: hasActiveERDM = .false.
    integer :: nEActive = 0
    real(8), allocatable :: eActiveRDM1(:)       !! row-major [nEActive^2]
    real(8), allocatable :: eActiveRDM2(:)       !! row-major [nEActive^4]
    integer :: rdmStateCount = 0
    type(AimRDMStateExport), allocatable :: rdmStates(:)
    integer :: rdmBasisRootCount = 0
    type(AimRDMBasisRootExport), allocatable :: rdmBasisRoots(:)
    integer :: rdmRecordCount = 0
    type(AimRDMRecordExport), allocatable :: rdmRecords(:)
    integer :: rdmCoverageCount = 0
    type(AimRDMCoverageExport), allocatable :: rdmCoverage(:)
    integer :: nQSpecies = 0                    !! non-electronic quantum species count
    type(AimSpeciesExport), allocatable :: qSpecies(:)
  end type AimExportState

  type, private :: InterRDMBox
    real(8), allocatable :: r1(:, :, :, :)
  end type InterRDMBox

  type, private :: RDM4Box
    real(8), allocatable :: p(:, :, :, :)
  end type RDM4Box

  type, private :: InterRDM5Box
    real(8), allocatable :: p(:, :, :, :, :)
  end type InterRDM5Box

  type, private :: RDM5Box
    real(8), allocatable :: p(:, :, :, :, :)
  end type RDM5Box

  public :: &
    AimStateBuilder_build, &
    AimStateBuilder_destroy, &
    AimStateBuilder_lxyzToKeith, &
    AimStateBuilder_getExportPrefix

  private

contains

  integer pure function AimStateBuilder_lxyzToKeith(lx, ly, lz) result(kt)
    implicit none
    integer, intent(in) :: lx, ly, lz
    integer :: ltot, t
    integer, parameter :: tab35(3, 35) = reshape([ &
      0,0,0, &
      1,0,0, 0,1,0, 0,0,1, &
      2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1, &
      3,0,0, 0,3,0, 0,0,3, 2,1,0, 2,0,1, 0,2,1, 1,2,0, 1,0,2, 0,1,2, 1,1,1, &
      4,0,0, 0,4,0, 0,0,4, 3,1,0, 3,0,1, 1,3,0, 0,3,1, 1,0,3, 0,1,3, &
      2,2,0, 2,0,2, 0,2,2, 2,1,1, 1,2,1, 1,1,2 ], [3, 35])

    kt = 1
    if (lx < 0 .or. ly < 0 .or. lz < 0) return
    ltot = lx + ly + lz
    if (ltot <= 4) then
      do t = 1, 35
        if (tab35(1, t) == lx .and. tab35(2, t) == ly .and. tab35(3, t) == lz) then
          kt = t
          return
        end if
      end do
    else if (ltot == 5) then
      kt = 36 + (lx*(13 - lx))/2 + ly
    else if (ltot == 6) then
      kt = 57 + (lx*(15 - lx))/2 + ly
    else
      kt = 1 + (ltot*(ltot + 1)*(ltot + 2))/6 + (lx*(2*ltot + 3 - lx))/2 + ly
    end if
  end function AimStateBuilder_lxyzToKeith

  subroutine AimStateBuilder_getExportPrefix(basePrefix)
    implicit none
    character(*), intent(out) :: basePrefix
    character(256) :: envBase, rawIn
    integer :: envLen, slashPos

    call get_environment_variable("OPENLOWDIN_AIM_EXPORT_BASENAME", envBase, length=envLen)
    if (envLen > 0) then
      basePrefix = trim(adjustl(envBase))
      return
    end if

    rawIn = trim(CONTROL_instance%INPUT_FILE)
    if (len_trim(rawIn) > 0) then
      if (rawIn(len_trim(rawIn):len_trim(rawIn)) == ".") then
        rawIn = rawIn(1:len_trim(rawIn) - 1)
      end if
      slashPos = index(rawIn, "/", back=.true.)
      if (slashPos > 0) then
        basePrefix = trim(rawIn(slashPos + 1:))
      else
        basePrefix = trim(rawIn)
      end if
    else
      basePrefix = "lowdin"
    end if
  end subroutine AimStateBuilder_getExportPrefix

  logical pure function aim_is_electronic_name(spName)
    implicit none
    character(*), intent(in) :: spName
    character(30) :: u
    u = trim(adjustl(spName))
    aim_is_electronic_name = (u == "E-" .or. u == "E-ALPHA" .or. u == "E-BETA")
  end function aim_is_electronic_name

  subroutine aim_append_center(xyz, zVal, nAtoms, atomXYZ, atomicZ, idxOut)
    implicit none
    real(8), intent(in) :: xyz(3), zVal
    integer, intent(inout) :: nAtoms
    real(8), allocatable, intent(inout) :: atomXYZ(:, :), atomicZ(:)
    integer, intent(out) :: idxOut

    integer :: a
    real(8) :: d2
    real(8), allocatable :: tmpXYZ(:, :), tmpZ(:)

    do a = 1, nAtoms
      d2 = sum((atomXYZ(:, a) - xyz)**2)
      if (d2 <= 1.0D-12) then
        idxOut = a
        return
      end if
    end do

    allocate (tmpXYZ(3, nAtoms + 1), tmpZ(nAtoms + 1))
    if (nAtoms > 0) then
      tmpXYZ(:, 1:nAtoms) = atomXYZ(:, 1:nAtoms)
      tmpZ(1:nAtoms) = atomicZ(1:nAtoms)
    end if
    nAtoms = nAtoms + 1
    tmpXYZ(:, nAtoms) = xyz
    tmpZ(nAtoms) = zVal
    call move_alloc(tmpXYZ, atomXYZ)
    call move_alloc(tmpZ, atomicZ)
    idxOut = nAtoms
  end subroutine aim_append_center

  subroutine aim_unfold_species_basis(speciesID, nMO, moC_AO, nPrims, primXYZ, primType, primLXYZ, primExp, moPrimC)
    implicit none
    integer, intent(in) :: speciesID, nMO
    real(8), intent(in) :: moC_AO(:, :)
    integer, intent(out) :: nPrims
    real(8), allocatable, intent(out) :: primXYZ(:, :), primExp(:), moPrimC(:, :)
    integer, allocatable, intent(out) :: primType(:), primLXYZ(:, :)

    integer :: g, c, h, m, aoIdx, rawCount, cap, r, found
    integer :: nx, ny, nz, iAng, jAng, kt
    real(8) :: xyz(3), ex, wt, d2
    integer, allocatable :: angIdx(:, :), tmpType(:), tmpLXYZ(:, :)
    real(8), allocatable :: tmpXYZ(:, :), tmpExp(:), tmpC(:, :)

    cap = 64
    allocate (tmpXYZ(3, cap), tmpType(cap), tmpLXYZ(3, cap), tmpExp(cap), tmpC(cap, nMO))
    rawCount = 0
    aoIdx = 0

    do g = 1, size(MolecularSystem_instance%species(speciesID)%particles)
      do c = 1, size(MolecularSystem_instance%species(speciesID)%particles(g)%basis%contraction)
        associate (cg => MolecularSystem_instance%species(speciesID)%particles(g)%basis%contraction(c))
          if (allocated(angIdx)) deallocate (angIdx)
          allocate (angIdx(3, cg%numCartesianOrbital))
          call ContractedGaussian_getAllAngularMomentIndex(angIdx, cg)

          xyz = cg%origin
          do m = 1, cg%numCartesianOrbital
            aoIdx = aoIdx + 1
            nx = angIdx(1, m); ny = angIdx(2, m); nz = angIdx(3, m)
            kt = AimStateBuilder_lxyzToKeith(nx, ny, nz)

            do h = 1, cg%length
              ex = cg%orbitalExponents(h)
              wt = cg%contNormalization(m)*cg%primNormalization(h, m)*cg%contractionCoefficients(h)

              found = 0
              do r = 1, rawCount
                if (tmpLXYZ(1, r) == nx .and. tmpLXYZ(2, r) == ny .and. tmpLXYZ(3, r) == nz .and. &
                    abs(tmpExp(r) - ex) <= 1.0D-12*(1.0_8 + ex)) then
                  d2 = sum((tmpXYZ(:, r) - xyz)**2)
                  if (d2 <= 1.0D-18) then
                    found = r
                    exit
                  end if
                end if
              end do

              if (found == 0) then
                rawCount = rawCount + 1
                if (rawCount > cap) then
                  call aim_grow_unfold(cap, tmpXYZ, tmpType, tmpLXYZ, tmpExp, tmpC, nMO)
                end if
                found = rawCount
                tmpXYZ(:, found) = xyz
                tmpType(found) = kt
                tmpLXYZ(1, found) = nx
                tmpLXYZ(2, found) = ny
                tmpLXYZ(3, found) = nz
                tmpExp(found) = ex
                tmpC(found, :) = 0.0_8
              end if

              if (aoIdx <= size(moC_AO, 1)) then
                tmpC(found, 1:nMO) = tmpC(found, 1:nMO) + moC_AO(aoIdx, 1:nMO)*wt
              end if
            end do
          end do
        end associate
      end do
    end do
    if (allocated(angIdx)) deallocate (angIdx)

    nPrims = rawCount
    allocate (primXYZ(3, nPrims), primType(nPrims), primLXYZ(3, nPrims), primExp(nPrims), moPrimC(nPrims, nMO))
    if (nPrims > 0) then
      primXYZ = tmpXYZ(:, 1:nPrims)
      primType = tmpType(1:nPrims)
      primLXYZ = tmpLXYZ(:, 1:nPrims)
      primExp = tmpExp(1:nPrims)
      moPrimC = tmpC(1:nPrims, 1:nMO)
    end if
    deallocate (tmpXYZ, tmpType, tmpLXYZ, tmpExp, tmpC)
  end subroutine aim_unfold_species_basis

  subroutine aim_grow_unfold(cap, xyz, typ, lxyz, ex, C, nMO)
    implicit none
    integer, intent(inout) :: cap
    integer, intent(in) :: nMO
    real(8), allocatable, intent(inout) :: xyz(:, :), ex(:), C(:, :)
    integer, allocatable, intent(inout) :: typ(:), lxyz(:, :)
    integer :: newCap
    real(8), allocatable :: nXYZ(:, :), nEx(:), nC(:, :)
    integer, allocatable :: nTyp(:), nLXYZ(:, :)

    newCap = cap*2
    allocate (nXYZ(3, newCap), nTyp(newCap), nLXYZ(3, newCap), nEx(newCap), nC(newCap, nMO))
    nXYZ(:, 1:cap) = xyz
    nTyp(1:cap) = typ
    nLXYZ(:, 1:cap) = lxyz
    nEx(1:cap) = ex
    nC(1:cap, :) = C
    call move_alloc(nXYZ, xyz)
    call move_alloc(nTyp, typ)
    call move_alloc(nLXYZ, lxyz)
    call move_alloc(nEx, ex)
    call move_alloc(nC, C)
    cap = newCap
  end subroutine aim_grow_unfold

  subroutine aim_collect_basis_shells(speciesID, nAtoms, atomXYZ, atomicZ, archive, speciesLocal)
    implicit none
    integer, intent(in) :: speciesID
    integer, intent(inout) :: nAtoms
    real(8), allocatable, intent(inout) :: atomXYZ(:, :), atomicZ(:)
    type(AimBasisShellArchive), intent(out) :: archive
    logical, intent(in), optional :: speciesLocal

    integer :: g, c, i, j, nRecords, nPrimitives, groupCount, centerIndex, sourceID
    integer, allocatable :: sourceShellID(:), sourceParticle(:)
    logical :: useSpeciesLocalCenters
    useSpeciesLocalCenters = .false.
    if (present(speciesLocal)) useSpeciesLocalCenters = speciesLocal
    nRecords = 0
    nPrimitives = 0
    do g = 1, size(MolecularSystem_instance%species(speciesID)%particles)
      do c = 1, size(MolecularSystem_instance%species(speciesID)%particles(g)%basis%contraction)
        associate (cg => MolecularSystem_instance%species(speciesID)%particles(g)%basis%contraction(c))
          if (cg%length > 0) then
            nRecords = nRecords + 1
            nPrimitives = nPrimitives + cg%length
          end if
        end associate
      end do
    end do

    archive%nRecords = nRecords
    archive%nPrimitives = nPrimitives
    if (nRecords <= 0 .or. nPrimitives <= 0) return

    allocate (archive%center(nRecords), archive%angularMomentum(nRecords), archive%isCartesian(nRecords))
    allocate (archive%groupIndex(nRecords), archive%coefficientsAreNormalized(nRecords))
    allocate (archive%primitiveOffsets(nRecords + 1), archive%exponents(nPrimitives))
    allocate (archive%contractionCoefficients(nPrimitives), sourceShellID(nRecords), sourceParticle(nRecords))

    i = 0
    j = 0
    groupCount = 0
    archive%primitiveOffsets(1) = 0
    do g = 1, size(MolecularSystem_instance%species(speciesID)%particles)
      do c = 1, size(MolecularSystem_instance%species(speciesID)%particles(g)%basis%contraction)
        associate (cg => MolecularSystem_instance%species(speciesID)%particles(g)%basis%contraction(c))
          if (cg%length <= 0) cycle
          i = i + 1
          if (useSpeciesLocalCenters) then
            !! Each particle owns its basis; primitive indices are not center indices.
            centerIndex = g
          else
            call aim_append_center(cg%origin, 0.0_8, nAtoms, atomXYZ, atomicZ, centerIndex)
          end if
          if (centerIndex <= 0) then
            call Exception_stopError("Cannot map a native basis shell center", "aim_collect_basis_shells")
          end if

          archive%center(i) = centerIndex
          archive%angularMomentum(i) = cg%angularMoment
          archive%isCartesian(i) = 1
          archive%coefficientsAreNormalized(i) = 0

          sourceID = cg%id
          archive%groupIndex(i) = groupCount
          if (sourceID > 0) then
            do j = 1, i - 1
              if (sourceParticle(j) /= g .or. sourceShellID(j) /= sourceID) cycle
              if (archive%center(j) /= centerIndex .or. &
                  archive%angularMomentum(j) /= cg%angularMoment .or. &
                  archive%isCartesian(j) /= 1 .or. &
                  archive%primitiveOffsets(j + 1) - archive%primitiveOffsets(j) /= cg%length) cycle
              if (any(archive%exponents(archive%primitiveOffsets(j) + 1:archive%primitiveOffsets(j + 1)) /= &
                      cg%orbitalExponents(1:cg%length))) cycle
              archive%groupIndex(i) = archive%groupIndex(j)
              exit
            end do
          end if
          if (archive%groupIndex(i) == groupCount) groupCount = groupCount + 1

          sourceShellID(i) = sourceID
          sourceParticle(i) = g
          archive%exponents(archive%primitiveOffsets(i) + 1:archive%primitiveOffsets(i) + cg%length) = &
              cg%orbitalExponents(1:cg%length)
          archive%contractionCoefficients(archive%primitiveOffsets(i) + 1:archive%primitiveOffsets(i) + cg%length) = &
              cg%contractionCoefficients(1:cg%length)
          archive%primitiveOffsets(i + 1) = archive%primitiveOffsets(i) + cg%length
        end associate
      end do
    end do
    deallocate (sourceShellID, sourceParticle)
  end subroutine aim_collect_basis_shells

  logical function aim_electron_basis_shells_equal(speciesA, speciesB, archiveA, archiveB) result(equal)
    implicit none
    integer, intent(in) :: speciesA, speciesB
    type(AimBasisShellArchive), intent(in) :: archiveA, archiveB
    integer :: g, c

    equal = .false.
    if (archiveA%nRecords /= archiveB%nRecords .or. archiveA%nPrimitives /= archiveB%nPrimitives) return
    if (archiveA%nRecords <= 0) then
      equal = .true.
      return
    end if
    if (any(archiveA%center /= archiveB%center) .or. &
        any(archiveA%angularMomentum /= archiveB%angularMomentum) .or. &
        any(archiveA%isCartesian /= archiveB%isCartesian) .or. &
        any(archiveA%groupIndex /= archiveB%groupIndex) .or. &
        any(archiveA%coefficientsAreNormalized /= archiveB%coefficientsAreNormalized) .or. &
        any(archiveA%primitiveOffsets /= archiveB%primitiveOffsets) .or. &
        any(archiveA%exponents /= archiveB%exponents) .or. &
        any(archiveA%contractionCoefficients /= archiveB%contractionCoefficients)) return

    if (size(MolecularSystem_instance%species(speciesA)%particles) /= &
        size(MolecularSystem_instance%species(speciesB)%particles)) return
    do g = 1, size(MolecularSystem_instance%species(speciesA)%particles)
      if (size(MolecularSystem_instance%species(speciesA)%particles(g)%basis%contraction) /= &
          size(MolecularSystem_instance%species(speciesB)%particles(g)%basis%contraction)) return
      do c = 1, size(MolecularSystem_instance%species(speciesA)%particles(g)%basis%contraction)
        associate (shellA => MolecularSystem_instance%species(speciesA)%particles(g)%basis%contraction(c), &
                   shellB => MolecularSystem_instance%species(speciesB)%particles(g)%basis%contraction(c))
          if (shellA%angularMoment /= shellB%angularMoment .or. shellA%length /= shellB%length) return
          if (any(shellA%origin /= shellB%origin) .or. &
              any(shellA%orbitalExponents /= shellB%orbitalExponents) .or. &
              any(shellA%contractionCoefficients /= shellB%contractionCoefficients)) return
        end associate
      end do
    end do
    equal = .true.
  end function aim_electron_basis_shells_equal

  subroutine AimStateBuilder_build(state)
    implicit none
    type(AimExportState), intent(out) :: state

    integer :: nSp, s, t, i, j, a, p, q, r, u, idE, idA, idB
    integer :: wfnUnit, ciUnit, gasUnit, nCtr, nOcc, nKeep, idxCtr
    integer :: nRootsGas, targetGas, iterGas, gSpID, nOg, nCoreG, nActG, nVirtG, nGASG
    integer :: gasVersion, gasIO
    logical :: hasWfn, hasCI, hasGasscf, convGas
    character(100) :: ciFile
    character(64) :: rootLabel
    character(8) :: gasMagic
    character(50) :: arguments(2), spName, auxStr
    type(Matrix) :: coeffMat, noMat
    type(Vector) :: evalVec, occVec
    real(8) :: totalE, virial, eSAGas, virGas, kineticGas
    real(8), allocatable :: occTmp(:), eneTmp(:), cTmp(:, :), primXYZ(:, :)
    real(8), allocatable :: cA_prim(:, :), cB_prim(:, :), occA(:), occB(:), eneA(:), eneB(:)
    integer, allocatable :: typA(:), lxyzA(:, :), spMap(:)
    real(8), allocatable :: xyzA(:, :), expA(:)
    integer :: nPrimA, nKeepA, nKeepB, qIdx

    !! Optional GASSCF checkpoint storage
    integer, allocatable :: gNOrb(:), gNCore(:), gNAct(:), gNVirt(:), gNGAS(:), gSpIDs(:)
    real(8), allocatable :: gC(:, :, :), gRdm1(:, :, :), gRdm1Root(:, :, :, :), gNoRot(:, :, :), gOcc(:, :)
    logical, allocatable :: gHasAct(:)
    type(InterRDMBox), allocatable :: gInter(:, :)
    type(InterRDM5Box), allocatable :: gInterRoot(:, :)
    type(RDM4Box), allocatable :: gRdm2(:)
    type(RDM5Box), allocatable :: gRdm2Root(:)
    real(8), allocatable :: wtsGas(:), evalsGas(:)
    integer, allocatable :: gasTmp1(:), gasTmp2(:), gasTmp3(:)
    real(8), allocatable :: rdm2stSA(:, :, :, :), eig(:), vec(:, :), work(:)
    integer :: info, maxNOrb

    nSp = MolecularSystem_getNumberOfQuantumSpecies()
    state%title = trim(MolecularSystem_instance%description)
    if (len_trim(state%title) == 0) state%title = "openLOWDIN APMO Wavefunction"

    inquire (file="lowdin.wfn", exist=hasWfn)
    if (.not. hasWfn) then
      call Exception_stopError("lowdin.wfn not found for AIM export", "AimStateBuilder_build")
    end if

    ciFile = trim(CONTROL_instance%INPUT_FILE)//"Matrices.ci"
    inquire (file=trim(ciFile), exist=hasCI)
    inquire (file="lowdin.gasscf", exist=hasGasscf)

    if (hasGasscf) then
      state%model = "APMO-SA-GASSCF"
      ! The checkpoint stores species-pair RDMs; AimStateBuilder reconstructs
      ! the selected root's electronic 2-RDM when its exported space is bounded.
      state%xcTier = 5
      state%pairDensityUnavailable = .true.
      state%noExchange = .true.
    else if (hasCI) then
      state%model = "APMO-"//trim(CONTROL_instance%CONFIGURATION_INTERACTION_LEVEL)
      state%xcTier = 5
      state%pairDensityUnavailable = .true.
      state%noExchange = .true.
    else if (trim(CONTROL_instance%METHOD) == "RKS" .or. trim(CONTROL_instance%METHOD) == "UKS") then
      state%model = "APMO-"//trim(CONTROL_instance%METHOD)
      state%xcTier = 3
      state%pairDensityUnavailable = .true.
      state%noExchange = .true.
    else
      state%model = "APMO-"//trim(CONTROL_instance%METHOD)
      state%xcTier = 4
      state%pairDensityUnavailable = .false.
      state%noExchange = .false.
    end if

    !! 1. Nuclear centers from pointCharges + heavy quantum nuclei
    state%nAtoms = 0
    allocate (state%atomXYZ(3, 0), state%atomicZ(0))
    do i = 1, size(MolecularSystem_instance%pointCharges)
      if (.not. MolecularSystem_instance%pointCharges(i)%isDummy) then
        call aim_append_center(MolecularSystem_instance%pointCharges(i)%origin, &
                               MolecularSystem_instance%pointCharges(i)%charge, &
                               state%nAtoms, state%atomXYZ, state%atomicZ, idxCtr)
      end if
    end do
    do s = 1, nSp
      if (aim_is_electronic_name(MolecularSystem_instance%species(s)%name)) cycle
      if (MolecularSystem_instance%species(s)%mass > 100.0_8 .and. &
          MolecularSystem_instance%species(s)%charge > 0.0_8) then
        do i = 1, size(MolecularSystem_instance%species(s)%particles)
          call aim_append_center(MolecularSystem_instance%species(s)%particles(i)%origin, &
                                 MolecularSystem_instance%species(s)%particles(i)%charge, &
                                 state%nAtoms, state%atomXYZ, state%atomicZ, idxCtr)
        end do
      end if
    end do

    wfnUnit = 20
    open (unit=wfnUnit, file="lowdin.wfn", status="old", form="unformatted")
    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=totalE, arguments=["TOTALENERGY"])
    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=virial, arguments=["VIRIAL"])
    state%totalEnergy = totalE
    state%virialRatio = virial

    !! Optional GASSCF binary checkpoint load
    if (hasGasscf) then
      gasUnit = 31
      open (unit=gasUnit, file="lowdin.gasscf", status="old", form="unformatted")
      read (gasUnit) i, nRootsGas, targetGas, iterGas, convGas
      write (rootLabel, '(" [GASSCF root ",I0,", ",A,"]")') targetGas, &
        trim(merge("converged    ", "unconverged  ", convGas))
      state%title = trim(state%title(:len(state%title) - len_trim(rootLabel)))//trim(rootLabel)
      read (gasUnit) eSAGas, virGas
      allocate (wtsGas(nRootsGas), evalsGas(nRootsGas))
      read (gasUnit) wtsGas
      read (gasUnit) evalsGas
      state%totalEnergy = evalsGas(targetGas)
      kineticGas = 0.0_8

      maxNOrb = 1
      do s = 1, nSp
        maxNOrb = max(maxNOrb, MolecularSystem_getTotalNumberOfContractions(s))
      end do
      allocate (gNOrb(nSp), gNCore(nSp), gNAct(nSp), gNVirt(nSp), gNGAS(nSp), gSpIDs(nSp), gHasAct(nSp))
      allocate (gC(maxNOrb, maxNOrb, nSp), gRdm1(maxNOrb, maxNOrb, nSp), gNoRot(maxNOrb, maxNOrb, nSp))
      allocate (gInter(nSp, nSp), gRdm2(nSp), gOcc(maxNOrb, nSp))
      gC = 0.0_8; gRdm1 = 0.0_8; gNoRot = 0.0_8; gHasAct = .false.

      do s = 1, nSp
        read (gasUnit) gSpID, nOg, nCoreG, nActG, nVirtG, nGASG
        gSpIDs(s) = gSpID
        gNOrb(s) = nOg; gNCore(s) = nCoreG; gNAct(s) = nActG; gNVirt(s) = nVirtG; gNGAS(s) = nGASG
        allocate (gasTmp1(nGASG), gasTmp2(nGASG), gasTmp3(nGASG))
        read (gasUnit) gasTmp1, gasTmp2, gasTmp3
        deallocate (gasTmp1, gasTmp2, gasTmp3)
        read (gasUnit) gC(1:nOg, 1:nOg, s)
        read (gasUnit) gRdm1(1:nOg, 1:nOg, s)  !! SA 1-RDM
        read (gasUnit) gRdm1(1:nOg, 1:nOg, s)  !! targetRoot 1-RDM
        if (nActG > 0) then
          gHasAct(s) = .true.
          allocate (gRdm2(s)%p(nActG, nActG, nActG, nActG))
          read (gasUnit) gRdm2(s)%p
        end if

        allocate (eig(nOg), vec(nOg, nOg), work(max(1, 3*nOg - 1)))
        vec = gRdm1(1:nOg, 1:nOg, s)
        call dsyev("V", "U", nOg, vec, nOg, eig, work, size(work), info)
        if (info /= 0) call Exception_stopError("Cannot diagonalize the target-state density", "AimStateBuilder_build")
        gOcc(1:nOg, s) = eig(nOg:1:-1)
        arguments(1) = "KINETIC"
        arguments(2) = MolecularSystem_getNameOfSpecies(s)
        coeffMat = Matrix_getFromFile(unit=wfnUnit, rows=int(nOg, 8), columns=int(nOg, 8), binary=.true., arguments=arguments)
        kineticGas = kineticGas + sum(coeffMat%values * matmul(gC(1:nOg, 1:nOg, s), &
          matmul(gRdm1(1:nOg, 1:nOg, s), transpose(gC(1:nOg, 1:nOg, s)))))
        call Matrix_destructor(coeffMat)
        do j = 1, nOg
          gNoRot(1:nOg, j, s) = vec(1:nOg, nOg - j + 1)
        end do
        deallocate (eig, vec, work)
      end do

      do s = 1, nSp
        do t = s + 1, nSp
          if (gNAct(s) > 0 .and. gNAct(t) > 0) then
            allocate (rdm2stSA(gNAct(s), gNAct(s), gNAct(t), gNAct(t)))
            allocate (gInter(s, t)%r1(gNAct(s), gNAct(s), gNAct(t), gNAct(t)))
            read (gasUnit) rdm2stSA
            read (gasUnit) gInter(s, t)%r1
            deallocate (rdm2stSA)
          end if
        end do
      end do

      !! Versioned appendix retains each solved root without changing the
      !! historical sequential records above. Older checkpoints end here.
      read (gasUnit, iostat=gasIO) gasMagic
      if (gasIO == 0 .and. gasMagic == "AIMRDM01") then
        read (gasUnit, iostat=gasIO) gasVersion
        if (gasIO /= 0 .or. gasVersion /= 1) then
          call Exception_stopError("Unsupported root-resolved GASSCF RDM checkpoint", "AimStateBuilder_build")
        end if
        allocate (gRdm1Root(maxNOrb, maxNOrb, nRootsGas, nSp), gRdm2Root(nSp), gInterRoot(nSp, nSp))
        gRdm1Root = 0.0_8
        do s = 1, nSp
          read (gasUnit, iostat=gasIO) gRdm1Root(1:gNOrb(s), 1:gNOrb(s), 1:nRootsGas, s)
          if (gasIO /= 0) call Exception_stopError("Truncated root 1-RDM GASSCF checkpoint", "AimStateBuilder_build")
        end do
        do s = 1, nSp
          if (gNAct(s) > 0) then
            allocate (gRdm2Root(s)%p(gNAct(s), gNAct(s), gNAct(s), gNAct(s), nRootsGas))
            read (gasUnit, iostat=gasIO) gRdm2Root(s)%p
            if (gasIO /= 0) call Exception_stopError("Truncated same-species root 2-RDM GASSCF checkpoint", &
                                                     "AimStateBuilder_build")
          end if
        end do
        do s = 1, nSp
          do t = s + 1, nSp
            if (gNAct(s) > 0 .and. gNAct(t) > 0) then
              allocate (gInterRoot(s, t)%p(gNAct(s), gNAct(s), gNAct(t), gNAct(t), nRootsGas))
              read (gasUnit, iostat=gasIO) gInterRoot(s, t)%p
              if (gasIO /= 0) call Exception_stopError("Truncated mixed-species root 2-RDM GASSCF checkpoint", &
                                                       "AimStateBuilder_build")
            end if
          end do
        end do
        call aim_build_gasscf_rdm_archive(state, nSp, nRootsGas, targetGas, convGas, wtsGas, evalsGas, &
             gSpIDs, gNOrb, gNCore, gNAct, gRdm1Root, gRdm2Root, gInterRoot)
      end if
      if (kineticGas <= 0.0_8) call Exception_stopError("Nonpositive target kinetic energy", "AimStateBuilder_build")
      state%virialRatio = 1.0_8 - state%totalEnergy/kineticGas
      close (gasUnit)
      deallocate (wtsGas, evalsGas)
    end if

    if (hasCI) then
      ciUnit = 29
      open (unit=ciUnit, file=trim(ciFile), status="old", form="formatted")
      if (.not. hasGasscf) then
        call Vector_getFromFile(unit=ciUnit, arguments=["CITOTALENERGY1"], value=state%totalEnergy)
        block
          real(8) :: kinetic
          call Vector_getFromFile(unit=ciUnit, arguments=["CIKINETICENERGY1"], value=kinetic)
          if (.not. (kinetic > 0.0_8)) then
            call Exception_stopError("Nonpositive CI kinetic energy for AIM export", "AimStateBuilder_build")
          end if
          state%virialRatio = 1.0_8 - state%totalEnergy/kinetic
        end block
      end if
    else if (.not. hasGasscf .and. trim(CONTROL_instance%CONFIGURATION_INTERACTION_LEVEL) /= "NONE") then
      call Exception_stopError("CI density checkpoint missing for AIM export", "AimStateBuilder_build")
    end if

    !! 2. Electronic species identification and unrolling
    idE = MolecularSystem_getSpeciesID("E-")
    idA = MolecularSystem_getSpeciesID("E-ALPHA")
    idB = MolecularSystem_getSpeciesID("E-BETA")

    if (idE > 0) then
      state%hasElectrons = .true.
      nCtr = MolecularSystem_getTotalNumberOfContractions(idE)
      nOcc = MolecularSystem_getOcupationNumber(idE)
      allocate (cTmp(nCtr, nCtr), occTmp(nCtr), eneTmp(nCtr))
      call load_export_mos(idE, nCtr, nOcc, 2.0_8, cTmp, occTmp, eneTmp)

      nKeep = 0
      do j = 1, nCtr
        if (occTmp(j) > 1.0D-12) nKeep = nKeep + 1
      end do
      if (nKeep == 0) nKeep = max(1, min(nOcc, nCtr))

      call aim_unfold_species_basis(idE, nKeep, cTmp(:, 1:nKeep), state%nEPrims, primXYZ, &
                                    state%ePrimType, state%ePrimLXYZ, state%ePrimExp, state%eMOPrimC)
      state%nEMO = nKeep
      allocate (state%eMOOcc(nKeep), state%eMOEnergy(nKeep), state%eMOSpin(nKeep), state%ePrimCtr(state%nEPrims))
      state%eMOOcc = occTmp(1:nKeep)
      state%eMOEnergy = eneTmp(1:nKeep)
      state%eMOSpin = 0
      state%nElectrons = sum(state%eMOOcc)
      state%nAlpha = nint(0.5_8*state%nElectrons)
      state%nBeta = nint(0.5_8*state%nElectrons)
      state%multiplicity = 1
      do i = 1, state%nEPrims
        call aim_append_center(primXYZ(:, i), 0.0_8, state%nAtoms, state%atomXYZ, state%atomicZ, state%ePrimCtr(i))
      end do
      call aim_collect_basis_shells(idE, state%nAtoms, state%atomXYZ, state%atomicZ, state%eBasisShells)
      deallocate (cTmp, occTmp, eneTmp, primXYZ)

    else if (idA > 0 .or. idB > 0) then
      state%hasElectrons = .true.
      if (idA > 0) then
        nCtr = MolecularSystem_getTotalNumberOfContractions(idA)
        nOcc = MolecularSystem_getOcupationNumber(idA)
        allocate (cTmp(nCtr, nCtr), occA(nCtr), eneA(nCtr))
        call load_export_mos(idA, nCtr, nOcc, 1.0_8, cTmp, occA, eneA)
        nKeepA = count(occA > 1.0D-12)
        if (nKeepA == 0 .and. nOcc > 0) nKeepA = min(nOcc, nCtr)
        call aim_unfold_species_basis(idA, max(1, nKeepA), cTmp(:, 1:max(1, nKeepA)), nPrimA, &
                                      xyzA, typA, lxyzA, expA, cA_prim)
        deallocate (cTmp)
      else
        nKeepA = 0; nPrimA = 0
      end if

      if (idB > 0) then
        nCtr = MolecularSystem_getTotalNumberOfContractions(idB)
        nOcc = MolecularSystem_getOcupationNumber(idB)
        allocate (cTmp(nCtr, nCtr), occB(nCtr), eneB(nCtr))
        call load_export_mos(idB, nCtr, nOcc, 1.0_8, cTmp, occB, eneB)
        nKeepB = count(occB > 1.0D-12)
        if (nKeepB == 0 .and. nOcc > 0) nKeepB = min(nOcc, nCtr)
        if (nPrimA == 0) then
          call aim_unfold_species_basis(idB, max(1, nKeepB), cTmp(:, 1:max(1, nKeepB)), nPrimA, &
                                        xyzA, typA, lxyzA, expA, cB_prim)
        else
          call aim_unfold_species_basis(idB, max(1, nKeepB), cTmp(:, 1:max(1, nKeepB)), i, &
                                        primXYZ, state%ePrimType, state%ePrimLXYZ, state%ePrimExp, cB_prim)
          deallocate (primXYZ, state%ePrimType, state%ePrimLXYZ, state%ePrimExp)
        end if
        deallocate (cTmp)
      else
        nKeepB = 0
      end if

      state%nEPrims = nPrimA
      state%nEMO = nKeepA + nKeepB
      allocate (state%ePrimCtr(nPrimA), state%ePrimType(nPrimA), state%ePrimLXYZ(3, nPrimA), state%ePrimExp(nPrimA))
      allocate (state%eMOOcc(state%nEMO), state%eMOEnergy(state%nEMO), state%eMOSpin(state%nEMO))
      allocate (state%eMOPrimC(nPrimA, state%nEMO))

      state%ePrimType = typA
      state%ePrimLXYZ = lxyzA
      state%ePrimExp = expA
      do i = 1, nPrimA
        call aim_append_center(xyzA(:, i), 0.0_8, state%nAtoms, state%atomXYZ, state%atomicZ, state%ePrimCtr(i))
      end do
      if (idA > 0) then
        call aim_collect_basis_shells(idA, state%nAtoms, state%atomXYZ, state%atomicZ, state%eBasisShells)
      end if
      if (idB > 0) then
        if (idA <= 0) then
          call aim_collect_basis_shells(idB, state%nAtoms, state%atomXYZ, state%atomicZ, state%eBasisShells)
        else
          call aim_collect_basis_shells(idB, state%nAtoms, state%atomXYZ, state%atomicZ, &
                                        state%eBetaBasisShells)
          state%hasSeparateElectronBasisShells = &
              .not. aim_electron_basis_shells_equal(idA, idB, state%eBasisShells, state%eBetaBasisShells)
          if (.not. state%hasSeparateElectronBasisShells) then
            call aim_destroy_basis_shell_archive(state%eBetaBasisShells)
          end if
        end if
      end if
      if (nKeepA > 0) then
        state%eMOOcc(1:nKeepA) = occA(1:nKeepA)
        state%eMOEnergy(1:nKeepA) = eneA(1:nKeepA)
        state%eMOSpin(1:nKeepA) = 1
        state%eMOPrimC(:, 1:nKeepA) = cA_prim(:, 1:nKeepA)
      end if
      if (nKeepB > 0) then
        state%eMOOcc(nKeepA + 1:state%nEMO) = occB(1:nKeepB)
        state%eMOEnergy(nKeepA + 1:state%nEMO) = eneB(1:nKeepB)
        state%eMOSpin(nKeepA + 1:state%nEMO) = 2
        state%eMOPrimC(:, nKeepA + 1:state%nEMO) = cB_prim(:, 1:nKeepB)
      end if
      state%nAlpha = 0
      state%nBeta = 0
      if (idA > 0) state%nAlpha = MolecularSystem_getOcupationNumber(idA)
      if (idB > 0) state%nBeta = MolecularSystem_getOcupationNumber(idB)
      state%nElectrons = real(state%nAlpha + state%nBeta, 8)
      if (hasGasscf) then
        !! The GASSCF determinant basis fixes M_s but is not spin adapted; do
        !! not present 2|M_s|+1 as the total-spin multiplicity.
        state%multiplicity = 0
      else
        state%multiplicity = abs(state%nAlpha - state%nBeta) + 1
      end if

      if (allocated(occA)) deallocate (occA)
      if (allocated(occB)) deallocate (occB)
      if (allocated(eneA)) deallocate (eneA)
      if (allocated(eneB)) deallocate (eneB)
      if (allocated(cA_prim)) deallocate (cA_prim)
      if (allocated(cB_prim)) deallocate (cB_prim)
      if (allocated(xyzA)) deallocate (xyzA)
      if (allocated(typA)) deallocate (typA)
      if (allocated(lxyzA)) deallocate (lxyzA)
      if (allocated(expA)) deallocate (expA)
    end if

    if (hasGasscf .and. state%hasElectrons .and. (idA > 0 .or. idB > 0)) then
      call aim_build_electronic_active_2rdm(state, idA, idB, nKeepA, nKeepB, &
                                            gNOrb, gNCore, gNAct, gRdm1, gNoRot, gRdm2, gInter)
    else if (state%hasElectrons .and. state%xcTier == 4) then
      call aim_build_determinant_electronic_2rdm(state)
    end if

    if (state%nAtoms == 0) then
      call aim_append_center([0.0_8, 0.0_8, 0.0_8], 0.0_8, state%nAtoms, state%atomXYZ, state%atomicZ, idxCtr)
    end if

    !! 3. Non-electronic quantum species
    state%nQSpecies = 0
    allocate (spMap(nSp))
    spMap = 0
    do s = 1, nSp
      if (aim_is_electronic_name(MolecularSystem_instance%species(s)%name)) cycle
      if (MolecularSystem_getTotalNumberOfContractions(s) <= 0) cycle
      state%nQSpecies = state%nQSpecies + 1
      spMap(state%nQSpecies) = s
    end do

    allocate (state%qSpecies(state%nQSpecies))
    do qIdx = 1, state%nQSpecies
      s = spMap(qIdx)
      associate (qs => state%qSpecies(qIdx))
        qs%speciesID = s
        qs%name = trim(MolecularSystem_getNameOfSpecies(s))
        qs%symbol = trim(MolecularSystem_getSymbolOfSpecies(s))
        qs%statistics = trim(String_getUppercase(MolecularSystem_instance%species(s)%statistics))
        if (qs%statistics == "BOSON") then
          qs%statsCode = 2
        else
          qs%statistics = "FERMION"
          qs%statsCode = 1
        end if
        qs%massMe = MolecularSystem_getMass(s)
        qs%charge = MolecularSystem_getCharge(s)
        qs%spin = MolecularSystem_instance%species(s)%spin
        qs%nParticles = real(MolecularSystem_getOcupationNumber(s), 8)

        nCtr = MolecularSystem_getTotalNumberOfContractions(s)
        nOcc = MolecularSystem_getOcupationNumber(s)
        allocate (cTmp(nCtr, nCtr), occTmp(nCtr), eneTmp(nCtr))
        call load_export_mos(s, nCtr, nOcc, &
                                  real(MolecularSystem_getLambda(s), 8), cTmp, occTmp, eneTmp)

        nKeep = count(occTmp > 1.0D-12)
        if (nKeep == 0) nKeep = max(1, min(nOcc, nCtr))
        qs%nOrb = nKeep
        allocate (qs%moOcc(nKeep))
        qs%moOcc = occTmp(1:nKeep)

        call aim_unfold_species_basis(s, nKeep, cTmp(:, 1:nKeep), qs%nPrims, qs%primCenterXYZ, &
                                      qs%primType, qs%primLXYZ, qs%primExp, qs%moPrimC)
        call aim_collect_basis_shells(s, state%nAtoms, state%atomXYZ, state%atomicZ, qs%basisShells, &
                                     speciesLocal=.true.)
        deallocate (cTmp, occTmp, eneTmp)

        !! Attach exact electron-species pair 2-RDM from APMO-SA-GASSCF when available
        if (hasGasscf .and. state%hasElectrons .and. (idA > 0 .or. idB > 0)) then
          call aim_build_ea_2rdm_no(s, qs, idA, idB, state%nEMO, nKeepA, nKeepB, &
                                    gNOrb, gNCore, gNAct, gRdm1, gNoRot, gInter)
        end if
      end associate
    end do

    deallocate (spMap)
    if (hasCI) close (ciUnit)
    close (wfnUnit)
    if (hasGasscf) then
      deallocate (gNOrb, gNCore, gNAct, gNVirt, gNGAS, gHasAct, gC, gRdm1, gNoRot, gOcc)
      do s = 1, nSp
        do t = s + 1, nSp
          if (allocated(gInter(s, t)%r1)) deallocate (gInter(s, t)%r1)
        end do
      end do
      deallocate (gInter)
      deallocate (gRdm2)
    end if
  contains

    subroutine load_export_mos(id, n, occupied, particlesPerOrb, coeff, occ, ene)
      integer, intent(in) :: id, n, occupied
      real(8), intent(in) :: particlesPerOrb
      real(8), intent(out) :: coeff(n, n), occ(n), ene(n)
      if (hasGasscf) then
        if (gNOrb(id) /= n) call Exception_stopError("Inconsistent GASSCF orbital count", "AimStateBuilder_build")
        coeff = matmul(gC(1:n, 1:n, id), gNoRot(1:n, 1:n, id))
        occ = gOcc(1:n, id)
        ene = 0.0_8
      else
        call aim_load_species_mos(id, wfnUnit, hasCI, ciUnit, n, occupied, particlesPerOrb, coeff, occ, ene)
      end if
    end subroutine load_export_mos

  end subroutine AimStateBuilder_build

  subroutine aim_build_electronic_active_2rdm(state, idA, idB, nKeepA, nKeepB, &
                                               gNOrb, gNCore, gNAct, gRdm1, gNoRot, gRdm2, gInter)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: idA, idB, nKeepA, nKeepB
    integer, intent(in) :: gNOrb(:), gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :), gNoRot(:, :, :)
    type(RDM4Box), intent(in) :: gRdm2(:)
    type(InterRDMBox), intent(in) :: gInter(:, :)

    integer, parameter :: maxExportActive = 64
    integer :: nA, nB, nTot, nSrcA, nSrcB, p, q, r, s, i, k
    integer :: idxSpeciesA, idxSpeciesB
    integer(8) :: n2, n4, idx, trIdx
    real(8) :: value
    real(8), allocatable :: uA(:, :), uB(:, :), srcAA(:, :, :, :), srcBB(:, :, :, :)
    real(8), allocatable :: srcAB(:, :, :, :), aa(:, :, :, :), bb(:, :, :, :), ab(:, :, :, :)

    state%hasActiveERDM = .false.
    if (allocated(state%eActiveRDM1)) deallocate (state%eActiveRDM1)
    if (allocated(state%eActiveRDM2)) deallocate (state%eActiveRDM2)
    nA = max(0, nKeepA)
    nB = max(0, nKeepB)
    nTot = nA + nB
    if (nTot <= 0 .or. nTot > maxExportActive) return

    idxSpeciesA = idA
    idxSpeciesB = idB
    nSrcA = 0
    nSrcB = 0
    if (idxSpeciesA > 0) nSrcA = gNCore(idxSpeciesA) + gNAct(idxSpeciesA)
    if (idxSpeciesB > 0) nSrcB = gNCore(idxSpeciesB) + gNAct(idxSpeciesB)
    if (nSrcA > maxExportActive .or. nSrcB > maxExportActive) return
    if (idxSpeciesA > 0) then
      if (nSrcA > gNOrb(idxSpeciesA) .or. nA > nSrcA) return
    end if
    if (idxSpeciesB > 0) then
      if (nSrcB > gNOrb(idxSpeciesB) .or. nB > nSrcB) return
    end if

    if (nA > 0) then
      allocate (uA(nSrcA, nA), srcAA(nSrcA, nSrcA, nSrcA, nSrcA))
      uA = gNoRot(1:nSrcA, 1:nA, idxSpeciesA)
      do p = 1, nSrcA
        do q = 1, nSrcA
          do r = 1, nSrcA
            do s = 1, nSrcA
              srcAA(p, q, r, s) = aim_gasscf_full_rdm2_ss(p, q, r, s, idxSpeciesA, &
                  gNCore, gNAct, gRdm1, gRdm2)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(srcAA, uA, uA, uA, uA, aa)
    end if

    if (nB > 0) then
      allocate (uB(nSrcB, nB), srcBB(nSrcB, nSrcB, nSrcB, nSrcB))
      uB = gNoRot(1:nSrcB, 1:nB, idxSpeciesB)
      do p = 1, nSrcB
        do q = 1, nSrcB
          do r = 1, nSrcB
            do s = 1, nSrcB
              srcBB(p, q, r, s) = aim_gasscf_full_rdm2_ss(p, q, r, s, idxSpeciesB, &
                  gNCore, gNAct, gRdm1, gRdm2)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(srcBB, uB, uB, uB, uB, bb)
    end if

    if (nA > 0 .and. nB > 0) then
      allocate (srcAB(nSrcA, nSrcA, nSrcB, nSrcB))
      do p = 1, nSrcA
        do q = 1, nSrcA
          do r = 1, nSrcB
            do s = 1, nSrcB
              srcAB(p, q, r, s) = aim_gasscf_full_rdm2_st(p, q, r, s, idxSpeciesA, idxSpeciesB, &
                  gNCore, gNAct, gRdm1, gInter)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(srcAB, uA, uA, uB, uB, ab)
    end if

    n2 = int(nTot, 8) * int(nTot, 8)
    n4 = n2 * n2
    state%nEActive = nTot
    allocate (state%eActiveRDM1(n2), state%eActiveRDM2(n4))
    state%eActiveRDM1 = 0.0_8
    state%eActiveRDM2 = 0.0_8
    do i = 1, nTot
      state%eActiveRDM1((i - 1) * nTot + i) = state%eMOOcc(i)
    end do

    do p = 1, nTot
      do q = 1, nTot
        do r = 1, nTot
          do s = 1, nTot
            value = 0.0_8
            if (p <= nA .and. q <= nA .and. r <= nA .and. s <= nA) then
              value = aa(p, q, r, s)
            else if (p > nA .and. q > nA .and. r > nA .and. s > nA) then
              value = bb(p - nA, q - nA, r - nA, s - nA)
            else if (p <= nA .and. q <= nA .and. r > nA .and. s > nA) then
              value = ab(p, q, r - nA, s - nA)
            else if (p > nA .and. q > nA .and. r <= nA .and. s <= nA) then
              value = ab(r, s, p - nA, q - nA)
            end if
            idx = (((int(p - 1, 8) * nTot + (q - 1)) * nTot + (r - 1)) * nTot) + s
            state%eActiveRDM2(idx) = value
          end do
        end do
      end do
    end do

    if (.not. aim_electronic_2rdm_is_consistent(state)) then
      deallocate (state%eActiveRDM1, state%eActiveRDM2)
      state%nEActive = 0
      return
    end if

    state%hasActiveERDM = .true.
    state%xcTier = 1
    state%pairDensityUnavailable = .false.
    state%noExchange = .false.
  end subroutine aim_build_electronic_active_2rdm

  subroutine aim_build_determinant_electronic_2rdm(state)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, parameter :: maxExportActive = 64
    integer :: n, p, q, r, s
    integer(8) :: n2, n4, idx
    real(8) :: occP, occR, value
    logical :: restricted

    state%hasActiveERDM = .false.
    if (allocated(state%eActiveRDM1)) deallocate (state%eActiveRDM1)
    if (allocated(state%eActiveRDM2)) deallocate (state%eActiveRDM2)
    n = state%nEMO
    if (n <= 0 .or. n > maxExportActive .or. .not. allocated(state%eMOOcc) .or. &
        .not. allocated(state%eMOSpin)) return
    if (size(state%eMOOcc) /= n .or. size(state%eMOSpin) /= n) return
    if (.not. all(ieee_is_finite(state%eMOOcc))) return

    restricted = all(state%eMOSpin(1:n) == 0)
    if (restricted) then
      do p = 1, n
        if (abs(state%eMOOcc(p)) > 1.0D-6 .and. abs(state%eMOOcc(p) - 2.0_8) > 1.0D-6) return
      end do
    else
      do p = 1, n
        if ((state%eMOSpin(p) /= 1 .and. state%eMOSpin(p) /= 2) .or. &
            (abs(state%eMOOcc(p)) > 1.0D-6 .and. abs(state%eMOOcc(p) - 1.0_8) > 1.0D-6)) return
      end do
    end if

    n2 = int(n, 8) * int(n, 8)
    n4 = n2 * n2
    state%nEActive = n
    allocate (state%eActiveRDM1(n2), state%eActiveRDM2(n4))
    state%eActiveRDM1 = 0.0_8
    state%eActiveRDM2 = 0.0_8
    do p = 1, n
      state%eActiveRDM1((p - 1) * n + p) = state%eMOOcc(p)
    end do

    do p = 1, n
      occP = state%eMOOcc(p)
      do q = 1, n
        do r = 1, n
          occR = state%eMOOcc(r)
          do s = 1, n
            value = 0.0_8
            if (p == q .and. r == s) value = occP * occR
            if (p == s .and. q == r) then
              if (restricted) then
                value = value - 0.5_8 * occP * occR
              else if (state%eMOSpin(p) == state%eMOSpin(r)) then
                value = value - occP * occR
              end if
            end if
            idx = (((int(p - 1, 8) * n + (q - 1)) * n + (r - 1)) * n) + s
            state%eActiveRDM2(idx) = value
          end do
        end do
      end do
    end do

    if (.not. aim_electronic_2rdm_is_consistent(state)) then
      deallocate (state%eActiveRDM1, state%eActiveRDM2)
      state%nEActive = 0
      return
    end if
    state%hasActiveERDM = .true.
    state%xcTier = 1
    state%pairDensityUnavailable = .false.
    state%noExchange = .false.
  end subroutine aim_build_determinant_electronic_2rdm

  logical function aim_electronic_2rdm_is_consistent(state) result(ok)
    implicit none
    type(AimExportState), intent(in) :: state
    integer :: n, p, q, r
    integer(8) :: p2idx, gammaidx, traceidx
    real(8) :: tr1, tr2, targetTrace, contraction, gamma, target
    real(8) :: tolerance

    ok = .false.
    n = state%nEActive
    if (n <= 0 .or. n > 64) return
    if (.not. ieee_is_finite(state%nElectrons)) return
    if (.not. allocated(state%eActiveRDM1) .or. .not. allocated(state%eActiveRDM2)) return
    if (size(state%eActiveRDM1, kind=8) /= int(n, 8)**2 .or. &
        size(state%eActiveRDM2, kind=8) /= int(n, 8)**4) return
    if (.not. all(ieee_is_finite(state%eActiveRDM1)) .or. &
        .not. all(ieee_is_finite(state%eActiveRDM2))) return

    tr1 = 0.0_8
    tr2 = 0.0_8
    do p = 1, n
      tr1 = tr1 + state%eActiveRDM1((p - 1) * n + p)
      do r = 1, n
        traceidx = (((int(p - 1, 8) * n + (p - 1)) * n + (r - 1)) * n) + r
        tr2 = tr2 + state%eActiveRDM2(traceidx)
      end do
    end do
    targetTrace = state%nElectrons * (state%nElectrons - 1.0_8)
    if (abs(tr1 - state%nElectrons) > 1.0D-6 * max(1.0_8, abs(state%nElectrons))) return
    if (abs(tr2 - targetTrace) > 1.0D-6 * max(1.0_8, abs(targetTrace))) return

    do p = 1, n
      do q = 1, n
        gammaidx = int(p - 1, 8) * n + q
        gamma = state%eActiveRDM1(gammaidx)
        contraction = 0.0_8
        do r = 1, n
          p2idx = (((int(p - 1, 8) * n + (q - 1)) * n + (r - 1)) * n) + r
          contraction = contraction + state%eActiveRDM2(p2idx)
        end do
        target = (state%nElectrons - 1.0_8) * gamma
        tolerance = 1.0D-6 * max(1.0_8, abs(target))
        if (abs(contraction - target) > tolerance) return
      end do
    end do
    ok = .true.
  end function aim_electronic_2rdm_is_consistent

  subroutine aim_load_species_mos(s, wfnUnit, hasCI, ciUnit, nCtr, nOcc, occPerOrb, C_AO, occ, ene)
    implicit none
    integer, intent(in) :: s, wfnUnit, ciUnit, nCtr, nOcc
    logical, intent(in) :: hasCI
    real(8), intent(in) :: occPerOrb
    real(8), intent(out) :: C_AO(nCtr, nCtr), occ(nCtr), ene(nCtr)

    character(50) :: arguments(2)
    type(Matrix) :: coeffMat, rdm
    type(Vector) :: vecTmp
    real(8), allocatable :: work(:)
    integer :: j, info

    arguments(2) = MolecularSystem_getNameOfSpecies(s)
    arguments(1) = "COEFFICIENTS"
    coeffMat = Matrix_getFromFile(unit=wfnUnit, rows=int(nCtr, 8), columns=int(nCtr, 8), &
                                  binary=.true., arguments=arguments)
    if (hasCI) then
      arguments(1) = "CIMORDM1"
      rdm = Matrix_getFromFile(unit=ciUnit, rows=int(nCtr, 8), columns=int(nCtr, 8), binary=.false., arguments=arguments)
      allocate (work(max(1, 3*nCtr - 1)))
      call dsyev("V", "U", nCtr, rdm%values, nCtr, occ, work, size(work), info)
      if (info /= 0) call Exception_stopError("CI natural orbital diagonalization failed", "aim_load_species_mos")
      C_AO = matmul(coeffMat%values, rdm%values(:, nCtr:1:-1))
      occ = occ(nCtr:1:-1)
      ene = 0.0_8
      call Matrix_destructor(rdm)
    else
      C_AO = coeffMat%values

      arguments(1) = "ORBITALS"
      call Vector_getFromFile(elementsNum=int(nCtr, 8), unit=wfnUnit, binary=.true., &
                              arguments=arguments, output=vecTmp)
      ene = vecTmp%values
      call Vector_destructor(vecTmp)

      occ = 0.0_8
      do j = 1, min(nOcc, nCtr)
        occ(j) = occPerOrb
      end do
    end if
    call Matrix_destructor(coeffMat)
  end subroutine aim_load_species_mos

  real(8) function aim_gasscf_full_rdm2_ss(p, q, r, s, spID, gNCore, gNAct, gRdm1, gRdm2) result(value)
    implicit none
    integer, intent(in) :: p, q, r, s, spID
    integer, intent(in) :: gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :)
    type(RDM4Box), intent(in) :: gRdm2(:)
    integer :: nc, na

    value = 0.0_8
    nc = gNCore(spID)
    na = gNAct(spID)
    if (p > nc + na .or. q > nc + na .or. r > nc + na .or. s > nc + na) return
    if (p <= nc .and. q <= nc .and. r <= nc .and. s <= nc) then
      if (p == q .and. p == r .and. p == s) return
      if (p == q .and. r == s) value = value + 1.0_8
      if (p == s .and. r == q) value = value - 1.0_8
    else if (p <= nc .and. q <= nc .and. r > nc .and. s > nc) then
      if (p == q) value = gRdm1(r, s, spID)
    else if (r <= nc .and. s <= nc .and. p > nc .and. q > nc) then
      if (r == s) value = gRdm1(p, q, spID)
    else if (p <= nc .and. s <= nc .and. q > nc .and. r > nc) then
      if (p == s) value = -gRdm1(q, r, spID)
    else if (q <= nc .and. r <= nc .and. p > nc .and. s > nc) then
      if (q == r) value = -gRdm1(p, s, spID)
    else if (p > nc .and. q > nc .and. r > nc .and. s > nc) then
      if (allocated(gRdm2(spID)%p)) value = gRdm2(spID)%p(p - nc, q - nc, r - nc, s - nc)
    end if
  end function aim_gasscf_full_rdm2_ss

  real(8) function aim_gasscf_full_rdm2_st(p, q, r, s, idFirst, idSecond, &
                                            gNCore, gNAct, gRdm1, gInter) result(value)
    implicit none
    integer, intent(in) :: p, q, r, s, idFirst, idSecond
    integer, intent(in) :: gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :)
    type(InterRDMBox), intent(in) :: gInter(:, :)
    integer :: nc1, nc2, na1, na2

    value = 0.0_8
    nc1 = gNCore(idFirst); nc2 = gNCore(idSecond)
    na1 = gNAct(idFirst); na2 = gNAct(idSecond)
    if (p > nc1 + na1 .or. q > nc1 + na1 .or. r > nc2 + na2 .or. s > nc2 + na2) return
    if (p <= nc1 .and. q <= nc1 .and. r <= nc2 .and. s <= nc2) then
      if (p == q .and. r == s) value = 1.0_8
    else if (p <= nc1 .and. q <= nc1 .and. r > nc2 .and. s > nc2) then
      if (p == q) value = gRdm1(r, s, idSecond)
    else if (p > nc1 .and. q > nc1 .and. r <= nc2 .and. s <= nc2) then
      if (r == s) value = gRdm1(p, q, idFirst)
    else if (p > nc1 .and. q > nc1 .and. r > nc2 .and. s > nc2) then
      if (idFirst < idSecond) then
        if (allocated(gInter(idFirst, idSecond)%r1)) then
          value = gInter(idFirst, idSecond)%r1(p - nc1, q - nc1, r - nc2, s - nc2)
        end if
      else
        if (allocated(gInter(idSecond, idFirst)%r1)) then
          value = gInter(idSecond, idFirst)%r1(r - nc2, s - nc2, p - nc1, q - nc1)
        end if
      end if
    end if
  end function aim_gasscf_full_rdm2_st

  subroutine aim_transform_rdm4(src, u1, u2, u3, u4, out)
    implicit none
    real(8), intent(in) :: src(:, :, :, :), u1(:, :), u2(:, :), u3(:, :), u4(:, :)
    real(8), allocatable, intent(out) :: out(:, :, :, :)
    real(8), allocatable :: t1(:, :, :, :), t2(:, :, :, :), t3(:, :, :, :)
    integer :: a, b, c, d, i, j, k, l
    real(8) :: acc

    allocate (t1(size(u1, 2), size(src, 2), size(src, 3), size(src, 4)))
    do d = 1, size(src, 4)
      do c = 1, size(src, 3)
        do b = 1, size(src, 2)
          do i = 1, size(u1, 2)
            acc = 0.0_8
            do a = 1, size(src, 1)
              acc = acc + u1(a, i) * src(a, b, c, d)
            end do
            t1(i, b, c, d) = acc
          end do
        end do
      end do
    end do

    allocate (t2(size(u1, 2), size(u2, 2), size(src, 3), size(src, 4)))
    do d = 1, size(src, 4)
      do c = 1, size(src, 3)
        do j = 1, size(u2, 2)
          do i = 1, size(u1, 2)
            acc = 0.0_8
            do b = 1, size(src, 2)
              acc = acc + u2(b, j) * t1(i, b, c, d)
            end do
            t2(i, j, c, d) = acc
          end do
        end do
      end do
    end do

    allocate (t3(size(u1, 2), size(u2, 2), size(u3, 2), size(src, 4)))
    do d = 1, size(src, 4)
      do k = 1, size(u3, 2)
        do j = 1, size(u2, 2)
          do i = 1, size(u1, 2)
            acc = 0.0_8
            do c = 1, size(src, 3)
              acc = acc + u3(c, k) * t2(i, j, c, d)
            end do
            t3(i, j, k, d) = acc
          end do
        end do
      end do
    end do

    allocate (out(size(u1, 2), size(u2, 2), size(u3, 2), size(u4, 2)))
    do l = 1, size(u4, 2)
      do k = 1, size(u3, 2)
        do j = 1, size(u2, 2)
          do i = 1, size(u1, 2)
            acc = 0.0_8
            do d = 1, size(src, 4)
              acc = acc + u4(d, l) * t3(i, j, k, d)
            end do
            out(i, j, k, l) = acc
          end do
        end do
      end do
    end do
  end subroutine aim_transform_rdm4

  subroutine aim_build_ea_2rdm_no(sIdx, qs, idA, idB, nEMO, nKeepA, nKeepB, &
                                  gNOrb, gNCore, gNAct, gRdm1, gNoRot, gInter)
    implicit none
    integer, intent(in) :: sIdx, idA, idB, nEMO, nKeepA, nKeepB
    type(AimSpeciesExport), intent(inout) :: qs
    integer, intent(in) :: gNOrb(:), gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :), gNoRot(:, :, :)
    type(InterRDMBox), intent(in) :: gInter(:, :)

    integer :: nSpOrb, ePass, eID, eOff, nKeepE
    integer(8) :: pairDim, totLen, idx
    integer :: nOe, nOs, nce, ncs, nae, nas, p, q, r, u, i, j, a, b
    real(8), allocatable :: gMO(:, :, :, :), tmp(:, :, :, :), gNO(:, :, :, :)
    real(8), allocatable :: Ve(:, :), Vs(:, :), M(:, :), N(:, :)

    nSpOrb = qs%nOrb
    if (nEMO <= 0 .or. nSpOrb <= 0) return

    pairDim = int(nEMO,8)*int(nSpOrb,8)
    if (pairDim > (huge(totLen)/8_8)/pairDim) &
      call Exception_stopError("Electron-nuclear pair density exceeds addressable storage", "aim_build_ea_2rdm_no")
    totLen = pairDim*pairDim
    allocate (qs%gammaEA(totLen))
    qs%gammaEA = 0.0_8
    qs%hasEA2RDM = .true.
    qs%eaNEOrb = nEMO
    qs%eaNSpOrb = nSpOrb

    nOs = gNOrb(sIdx); ncs = gNCore(sIdx); nas = gNAct(sIdx)
    allocate (Vs(nOs, nSpOrb))
    Vs = gNoRot(1:nOs, 1:nSpOrb, sIdx)

    do ePass = 1, 2
      if (ePass == 1) then
        eID = idA; eOff = 0; nKeepE = nKeepA
      else
        eID = idB; eOff = nKeepA; nKeepE = nKeepB
      end if
      if (eID <= 0 .or. nKeepE <= 0) cycle

      nOe = gNOrb(eID); nce = gNCore(eID); nae = gNAct(eID)
      allocate (Ve(nOe, nKeepE), gMO(nOe, nOe, nOs, nOs), tmp(nKeepE, nKeepE, nOs, nOs), gNO(nKeepE, nKeepE, nSpOrb, nSpOrb))
      Ve = gNoRot(1:nOe, 1:nKeepE, eID)
      gMO = 0.0_8

      do p = 1, nce + nae
        do q = 1, nce + nae
          do r = 1, ncs + nas
            do u = 1, ncs + nas
              if (p <= nce .and. q <= nce .and. r <= ncs .and. u <= ncs) then
                if (p == q .and. r == u) gMO(p, q, r, u) = 1.0_8
              else if (p <= nce .and. q <= nce .and. r > ncs .and. u > ncs) then
                if (p == q) gMO(p, q, r, u) = gRdm1(r, u, sIdx)
              else if (r <= ncs .and. u <= ncs .and. p > nce .and. q > nce) then
                if (r == u) gMO(p, q, r, u) = gRdm1(p, q, eID)
              else if (p > nce .and. q > nce .and. r > ncs .and. u > ncs) then
                if (eID < sIdx .and. allocated(gInter(eID, sIdx)%r1)) then
                  gMO(p, q, r, u) = gInter(eID, sIdx)%r1(p - nce, q - nce, r - ncs, u - ncs)
                else if (sIdx < eID .and. allocated(gInter(sIdx, eID)%r1)) then
                  gMO(p, q, r, u) = gInter(sIdx, eID)%r1(r - ncs, u - ncs, p - nce, q - nce)
                end if
              end if
            end do
          end do
        end do
      end do

      allocate (M(nOe, nOe))
      do u = 1, nOs
        do r = 1, nOs
          M = gMO(:, :, r, u)
          tmp(:, :, r, u) = matmul(transpose(Ve), matmul(M, Ve))
        end do
      end do
      deallocate (M)

      allocate (N(nOs, nOs))
      do j = 1, nKeepE
        do i = 1, nKeepE
          N = tmp(i, j, :, :)
          gNO(i, j, :, :) = matmul(transpose(Vs), matmul(N, Vs))
        end do
      end do
      deallocate (N)

      do i = 1, nKeepE
        do a = 1, nSpOrb
          do j = 1, nKeepE
            do b = 1, nSpOrb
              idx = ((int(eOff + i - 1,8)*nSpOrb + (a - 1))*pairDim) + (int(eOff + j - 1,8)*nSpOrb + (b - 1)) + 1
              qs%gammaEA(idx) = gNO(i, j, a, b)
            end do
          end do
        end do
      end do

      deallocate (Ve, gMO, tmp, gNO)
    end do

    deallocate (Vs)
  end subroutine aim_build_ea_2rdm_no

  integer(8) function aim_checked_rdm_value_count(dimensions, context) result(valueCount)
    implicit none
    integer(8), intent(in) :: dimensions(:)
    character(*), intent(in) :: context
    integer :: axis

    valueCount = 1_8
    do axis = 1, size(dimensions)
      if (dimensions(axis) <= 0_8 .or. valueCount > huge(valueCount)/dimensions(axis)) then
        call Exception_stopError("RDM tensor extent product exceeds signed 64-bit range", context)
      end if
      valueCount = valueCount*dimensions(axis)
    end do
    !! This producer allocates and indexes tensor buffers with default INTEGER
    !! Fortran extents. Refuse larger tensors before any narrowing conversion.
    if (valueCount > int(huge(0), 8)) then
      call Exception_stopError("RDM tensor exceeds the supported default-INTEGER element count", context)
    end if
  end function aim_checked_rdm_value_count

  subroutine aim_copy_gasscf_rdm2_canonical(source, record, context)
    implicit none
    real(8), intent(in) :: source(:, :, :, :)
    type(AimRDMRecordExport), intent(inout) :: record
    character(*), intent(in) :: context

    integer :: p, u, q, v, idx
    integer(8) :: dimensions(4), nValues

    dimensions = [int(size(source, 1), 8), int(size(source, 3), 8), &
                  int(size(source, 2), 8), int(size(source, 4), 8)]
    if (any(record%dimensions(1:4) /= dimensions)) then
      call Exception_stopError("GASSCF 2-RDM shape does not match its axis metadata", context)
    end if
    record%sourceIndexConvention = "openlowdin.gasscf.active_rdm2.c1a1c2a2.v1"
    record%sourceAxisPermutation = [0_8, 2_8, 1_8, 3_8]
    nValues = aim_checked_rdm_value_count(dimensions, context)
    record%valueCount = nValues
    allocate (record%realValues(int(nValues, kind=kind(0))))

    !! GASSCF stores G(p,q,u,v) in operator-pair order
    !! <a^+_p a^+_u a_v a_q>: [creation-1, annihilation-1,
    !! creation-2, annihilation-2]. Canonical AIM row-major axes are
    !! [p,u,q,v], so canonical-axis -> source-axis is [0,2,1,3].
    idx = 0
    record%traceReal = 0.0_8
    do p = 1, size(source, 1)
      do u = 1, size(source, 3)
        do q = 1, size(source, 2)
          do v = 1, size(source, 4)
            idx = idx + 1
            record%realValues(idx) = source(p, q, u, v)
            if (p == q .and. u == v) record%traceReal = record%traceReal + record%realValues(idx)
          end do
        end do
      end do
    end do
    !! The loop's diagonal predicate contracts canonical axes (0,2),(1,3).
  end subroutine aim_copy_gasscf_rdm2_canonical

  subroutine aim_verify_gasscf_rdm2_contractions(record, oneBodyLeft, oneBodyRight, &
                                                  nLeftParticles, nRightParticles, sameSpecies, context)
    implicit none
    type(AimRDMRecordExport), intent(in) :: record
    real(8), intent(in) :: oneBodyLeft(:, :), oneBodyRight(:, :)
    integer, intent(in) :: nLeftParticles, nRightParticles
    logical, intent(in) :: sameSpecies
    character(*), intent(in) :: context

    integer :: nLeft, nRight, p, q, u, v
    integer(8) :: offset
    real(8) :: contracted, expected

    nLeft = size(oneBodyLeft, 1)
    nRight = size(oneBodyRight, 1)
    if (record%rank /= 2 .or. any(record%sourceAxisPermutation /= [0_8, 2_8, 1_8, 3_8]) .or. &
        record%dimensions(1) /= int(nLeft, 8) .or. record%dimensions(2) /= int(nRight, 8) .or. &
        record%dimensions(3) /= int(nLeft, 8) .or. record%dimensions(4) /= int(nRight, 8)) then
      call Exception_stopError("GASSCF canonical 2-RDM axis metadata is inconsistent", context)
    end if

    !! For canonical Gamma[p,u,q,v], tracing leg 2 is
    !! sum_u Gamma[p,u,q,u] = (N_2 - delta_same) gamma_1[p,q].
    do p = 1, nLeft
      do q = 1, nLeft
        contracted = 0.0_8
        do u = 1, nRight
          offset = (((int(p - 1, 8)*nRight + (u - 1))*nLeft + (q - 1))*nRight + u)
          contracted = contracted + record%realValues(offset)
        end do
        expected = real(nRightParticles - merge(1, 0, sameSpecies), 8)*oneBodyLeft(p, q)
        if (abs(contracted - expected) > record%traceTolerance*max(1.0_8, abs(expected))) then
          call Exception_stopError("GASSCF canonical 2-RDM contraction onto its first 1-RDM failed", context)
        end if
      end do
    end do

    if (sameSpecies) return
    !! The other contraction checks the ordered mixed-species legs separately.
    do u = 1, nRight
      do v = 1, nRight
        contracted = 0.0_8
        do p = 1, nLeft
          offset = (((int(p - 1, 8)*nRight + (u - 1))*nLeft + (p - 1))*nRight + v)
          contracted = contracted + record%realValues(offset)
        end do
        expected = real(nLeftParticles, 8)*oneBodyRight(u, v)
        if (abs(contracted - expected) > record%traceTolerance*max(1.0_8, abs(expected))) then
          call Exception_stopError("GASSCF canonical 2-RDM contraction onto its second 1-RDM failed", context)
        end if
      end do
    end do
  end subroutine aim_verify_gasscf_rdm2_contractions

  subroutine aim_build_gasscf_rdm_archive(state, nSpecies, nRoots, targetRoot, converged, weights, energies, &
                                           speciesIDs, nOrb, nCore, nAct, rdm1Roots, rdm2Roots, interRoots)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: nSpecies, nRoots, targetRoot, speciesIDs(nSpecies)
    integer, intent(in) :: nOrb(nSpecies), nCore(nSpecies), nAct(nSpecies)
    logical, intent(in) :: converged
    real(8), intent(in) :: weights(nRoots), energies(nRoots), rdm1Roots(:, :, :, :)
    type(RDM5Box), intent(in) :: rdm2Roots(nSpecies)
    type(InterRDM5Box), intent(in) :: interRoots(nSpecies, nSpecies)

    integer :: nSame, nMixed, nBasis, nCoverage, root, s, t, p, q, u, v, idx, rdmIndex, coverageIndex
    integer :: nParticles(nSpecies), nActiveParticles(nSpecies), nAlpha, nBeta
    integer :: alphaSpecies, betaSpecies
    logical :: hasExplicitSpinProjection
    integer(8) :: nValues, activeExpected
    character(64) :: speciesNames(nSpecies)
    character(128) :: basisID, activeBasisID

    nSame = count(nAct > 0)
    nMixed = 0
    do s = 1, nSpecies
      do t = s + 1, nSpecies
        if (nAct(s) > 0 .and. nAct(t) > 0) nMixed = nMixed + 1
      end do
    end do
    nBasis = count(nOrb > 0) + count(nAct > 0)
    nCoverage = nRoots * (2*nSpecies + nSpecies*(nSpecies - 1)/2)
    state%rdmStateCount = nRoots
    state%rdmBasisRootCount = nBasis
    state%rdmRecordCount = nRoots * (count(nOrb > 0) + nSame + nMixed)
    state%rdmCoverageCount = nCoverage
    allocate (state%rdmStates(nRoots), state%rdmBasisRoots(nBasis))
    allocate (state%rdmRecords(state%rdmRecordCount), state%rdmCoverage(nCoverage))

    do s = 1, nSpecies
      speciesNames(s) = trim(MolecularSystem_getNameOfSpecies(speciesIDs(s)))
      nParticles(s) = MolecularSystem_getOcupationNumber(speciesIDs(s))
      nActiveParticles(s) = nParticles(s) - nCore(s)
    end do
    alphaSpecies = 0
    betaSpecies = 0
    nAlpha = 0
    nBeta = 0
    do s = 1, nSpecies
      if (trim(speciesNames(s)) == "E-ALPHA") then
        alphaSpecies = s
        nAlpha = nParticles(s)
      else if (trim(speciesNames(s)) == "E-BETA") then
        betaSpecies = s
        nBeta = nParticles(s)
      end if
    end do
    hasExplicitSpinProjection = alphaSpecies > 0 .and. betaSpecies > 0

    idx = 0
    do s = 1, nSpecies
      if (nOrb(s) > 0) then
        idx = idx + 1
        write (state%rdmBasisRoots(idx)%basisID, '("openLOWDIN:species:",I0,":molecular_orbitals")') speciesIDs(s)
        state%rdmBasisRoots(idx)%nFunctions = int(nOrb(s), 8)
      end if
    end do
    do s = 1, nSpecies
      if (nAct(s) > 0) then
        idx = idx + 1
        write (state%rdmBasisRoots(idx)%basisID, '("openLOWDIN:species:",I0,":active_orbitals")') speciesIDs(s)
        state%rdmBasisRoots(idx)%nFunctions = int(nAct(s), 8)
      end if
    end do

    rdmIndex = 0
    coverageIndex = 0
    do root = 1, nRoots
      state%rdmStates(root)%stateID = int(root - 1, 8)
      state%rdmStates(root)%nativeRoot = int(root, 8)
      state%rdmStates(root)%ensembleID = 0_8
      !! Every solved root participates in the requested state-average ensemble;
      !! its raw weight is independent and may be exactly zero.
      state%rdmStates(root)%ensembleMember = 1
      state%rdmStates(root)%ensembleWeight = weights(root)
      state%rdmStates(root)%energy = energies(root)
      state%rdmStates(root)%solved = 1
      state%rdmStates(root)%converged = merge(1, 0, converged)
      state%rdmStates(root)%selected = merge(1, 0, root == targetRoot)
      if (hasExplicitSpinProjection) then
        !! The product species fixes M_s, but this determinant basis is not
        !! spin-adapted, so it does not establish total-spin multiplicity.
        state%rdmStates(root)%hasSpinProjection = 1
        state%rdmStates(root)%spinProjection = 0.5_8*real(nAlpha - nBeta, 8)
        state%rdmStates(root)%spinSector = "FIXED_M_S_ALPHA_BETA"
      end if
      write (state%rdmStates(root)%label, '("GASSCF native root ",I0)') root

      do s = 1, nSpecies
        coverageIndex = coverageIndex + 1
        state%rdmCoverage(coverageIndex)%stateID = int(root - 1, 8)
        state%rdmCoverage(coverageIndex)%rank = 1
        state%rdmCoverage(coverageIndex)%speciesCount = 1
        state%rdmCoverage(coverageIndex)%speciesLeg(1) = speciesNames(s)
        state%rdmCoverage(coverageIndex)%densityKind = GASSCF_RDM_1_DENSITY_KIND
        if (nOrb(s) <= 0) then
          state%rdmCoverage(coverageIndex)%status = "NOT_APPLICABLE"
          state%rdmCoverage(coverageIndex)%reason = "No orbital basis is present for this species."
          cycle
        end if

        rdmIndex = rdmIndex + 1
        associate (record => state%rdmRecords(rdmIndex))
          record%recordID = int(rdmIndex - 1, 8)
          record%braStateID = int(root - 1, 8)
          record%ketStateID = int(root - 1, 8)
          record%rank = 1
          record%nAxes = 2
          record%densityKind = GASSCF_RDM_1_DENSITY_KIND
          record%speciesAxis(1:2) = speciesNames(s)
          write (basisID, '("openLOWDIN:species:",I0,":molecular_orbitals")') speciesIDs(s)
          record%basisAxis(1:2) = basisID
          record%dimensions(1:2) = int(nOrb(s), 8)
          record%valueCount = aim_checked_rdm_value_count(record%dimensions(1:record%nAxes), &
                                                           "aim_build_gasscf_rdm_archive")
          nValues = record%valueCount
          allocate (record%realValues(int(nValues, kind=kind(0))))
          idx = 0
          record%traceReal = 0.0_8
          do p = 1, nOrb(s)
            do q = 1, nOrb(s)
              idx = idx + 1
              record%realValues(idx) = rdm1Roots(p, q, root, s)
              if (p == q) record%traceReal = record%traceReal + record%realValues(idx)
            end do
          end do
          record%expectedTraceReal = real(nParticles(s), 8)
          if (abs(record%traceReal - record%expectedTraceReal) > &
              record%traceTolerance*max(1.0_8, abs(record%expectedTraceReal))) then
            call Exception_stopError("GASSCF root 1-RDM particle trace mismatch", "aim_build_gasscf_rdm_archive")
          end if
          record%basisScope = "full_basis"
          write (record%label, '("GASSCF root ",I0," rank-1 ",A)') root, trim(speciesNames(s))
        end associate
        state%rdmCoverage(coverageIndex)%status = "AVAILABLE"
        state%rdmCoverage(coverageIndex)%reason = "Exact state-specific full-basis CI 1-RDM."
      end do

      do s = 1, nSpecies
        coverageIndex = coverageIndex + 1
        state%rdmCoverage(coverageIndex)%stateID = int(root - 1, 8)
        state%rdmCoverage(coverageIndex)%rank = 2
        state%rdmCoverage(coverageIndex)%speciesCount = 2
        state%rdmCoverage(coverageIndex)%speciesLeg(1:2) = speciesNames(s)
        state%rdmCoverage(coverageIndex)%densityKind = GASSCF_RDM_DENSITY_KIND
        if (nAct(s) <= 0) then
          if (nParticles(s) < 2) then
            state%rdmCoverage(coverageIndex)%status = "NOT_APPLICABLE"
            state%rdmCoverage(coverageIndex)%reason = "This species has fewer than two particles."
          else
            state%rdmCoverage(coverageIndex)%status = "NOT_EXPORTED"
            state%rdmCoverage(coverageIndex)%reason = "GASSCF has no active orbital basis for this species."
          end if
          cycle
        end if

        rdmIndex = rdmIndex + 1
        associate (record => state%rdmRecords(rdmIndex))
          record%recordID = int(rdmIndex - 1, 8)
          record%braStateID = int(root - 1, 8)
          record%ketStateID = int(root - 1, 8)
          record%rank = 2
          record%nAxes = 4
          record%densityKind = GASSCF_RDM_DENSITY_KIND
          record%speciesAxis(1:4) = speciesNames(s)
          write (activeBasisID, '("openLOWDIN:species:",I0,":active_orbitals")') speciesIDs(s)
          record%basisAxis(1:4) = activeBasisID
          record%dimensions(1:4) = [int(nAct(s), 8), int(nAct(s), 8), int(nAct(s), 8), int(nAct(s), 8)]
          call aim_copy_gasscf_rdm2_canonical(rdm2Roots(s)%p(:, :, :, :, root), record, &
                                               "aim_build_gasscf_rdm_archive")
          activeExpected = int(nActiveParticles(s), 8) * int(nActiveParticles(s) - 1, 8)
          record%expectedTraceReal = real(activeExpected, 8)
          if (abs(record%traceReal - record%expectedTraceReal) > &
              record%traceTolerance*max(1.0_8, abs(record%expectedTraceReal))) then
            call Exception_stopError("GASSCF root same-species active 2-RDM trace mismatch", &
                                     "aim_build_gasscf_rdm_archive")
          end if
          call aim_verify_gasscf_rdm2_contractions(record, &
               rdm1Roots(nCore(s) + 1:nCore(s) + nAct(s), nCore(s) + 1:nCore(s) + nAct(s), root, s), &
               rdm1Roots(nCore(s) + 1:nCore(s) + nAct(s), nCore(s) + 1:nCore(s) + nAct(s), root, s), &
               nActiveParticles(s), nActiveParticles(s), .true., "aim_build_gasscf_rdm_archive")
          record%basisScope = "active_space"
          write (record%label, '("GASSCF root ",I0," active rank-2 ",A)') root, trim(speciesNames(s))
        end associate
        state%rdmCoverage(coverageIndex)%status = "ACTIVE_SPACE_ONLY"
        state%rdmCoverage(coverageIndex)%reason = &
          "Exact state-specific tensor is restricted to the GASSCF active orbitals."
      end do

      do s = 1, nSpecies
        do t = s + 1, nSpecies
          coverageIndex = coverageIndex + 1
          state%rdmCoverage(coverageIndex)%stateID = int(root - 1, 8)
          state%rdmCoverage(coverageIndex)%rank = 2
          state%rdmCoverage(coverageIndex)%speciesCount = 2
          state%rdmCoverage(coverageIndex)%speciesLeg(1) = speciesNames(s)
          state%rdmCoverage(coverageIndex)%speciesLeg(2) = speciesNames(t)
          state%rdmCoverage(coverageIndex)%densityKind = GASSCF_RDM_DENSITY_KIND
          if (nAct(s) <= 0 .or. nAct(t) <= 0) then
            if (nParticles(s) <= 0 .or. nParticles(t) <= 0) then
              state%rdmCoverage(coverageIndex)%status = "NOT_APPLICABLE"
              state%rdmCoverage(coverageIndex)%reason = "At least one species has no particles."
            else
              state%rdmCoverage(coverageIndex)%status = "NOT_EXPORTED"
              state%rdmCoverage(coverageIndex)%reason = &
                "GASSCF active pair tensor is unavailable for one species."
            end if
            cycle
          end if

          rdmIndex = rdmIndex + 1
          associate (record => state%rdmRecords(rdmIndex))
            record%recordID = int(rdmIndex - 1, 8)
            record%braStateID = int(root - 1, 8)
            record%ketStateID = int(root - 1, 8)
            record%rank = 2
            record%nAxes = 4
            record%densityKind = GASSCF_RDM_DENSITY_KIND
            record%speciesAxis = [speciesNames(s), speciesNames(t), speciesNames(s), speciesNames(t)]
            write (basisID, '("openLOWDIN:species:",I0,":active_orbitals")') speciesIDs(s)
            write (activeBasisID, '("openLOWDIN:species:",I0,":active_orbitals")') speciesIDs(t)
            record%basisAxis = [basisID, activeBasisID, basisID, activeBasisID]
            record%dimensions = [int(nAct(s), 8), int(nAct(t), 8), int(nAct(s), 8), int(nAct(t), 8)]
            call aim_copy_gasscf_rdm2_canonical(interRoots(s, t)%p(:, :, :, :, root), record, &
                                                 "aim_build_gasscf_rdm_archive")
            activeExpected = int(nActiveParticles(s), 8) * int(nActiveParticles(t), 8)
            record%expectedTraceReal = real(activeExpected, 8)
            if (abs(record%traceReal - record%expectedTraceReal) > &
                record%traceTolerance*max(1.0_8, abs(record%expectedTraceReal))) then
              call Exception_stopError("GASSCF root mixed-species active 2-RDM trace mismatch", &
                                       "aim_build_gasscf_rdm_archive")
            end if
            call aim_verify_gasscf_rdm2_contractions(record, &
                 rdm1Roots(nCore(s) + 1:nCore(s) + nAct(s), nCore(s) + 1:nCore(s) + nAct(s), root, s), &
                 rdm1Roots(nCore(t) + 1:nCore(t) + nAct(t), nCore(t) + 1:nCore(t) + nAct(t), root, t), &
                 nActiveParticles(s), nActiveParticles(t), .false., "aim_build_gasscf_rdm_archive")
            record%basisScope = "active_space"
            write (record%label, '("GASSCF root ",I0," active rank-2 ",A,";",A)') &
              root, trim(speciesNames(s)), trim(speciesNames(t))
          end associate
          state%rdmCoverage(coverageIndex)%status = "ACTIVE_SPACE_ONLY"
          state%rdmCoverage(coverageIndex)%reason = &
            "Exact state-specific tensor is restricted to the GASSCF active orbitals."
        end do
      end do
    end do
  end subroutine aim_build_gasscf_rdm_archive

  subroutine AimStateBuilder_destroy(state)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer :: i
    if (allocated(state%atomicZ)) deallocate (state%atomicZ)
    if (allocated(state%atomXYZ)) deallocate (state%atomXYZ)
    if (allocated(state%ePrimCtr)) deallocate (state%ePrimCtr)
    if (allocated(state%ePrimType)) deallocate (state%ePrimType)
    if (allocated(state%ePrimLXYZ)) deallocate (state%ePrimLXYZ)
    if (allocated(state%ePrimExp)) deallocate (state%ePrimExp)
    call aim_destroy_basis_shell_archive(state%eBasisShells)
    call aim_destroy_basis_shell_archive(state%eBetaBasisShells)
    if (allocated(state%eMOOcc)) deallocate (state%eMOOcc)
    if (allocated(state%eMOEnergy)) deallocate (state%eMOEnergy)
    if (allocated(state%eMOSpin)) deallocate (state%eMOSpin)
    if (allocated(state%eMOPrimC)) deallocate (state%eMOPrimC)
    if (allocated(state%eActiveRDM1)) deallocate (state%eActiveRDM1)
    if (allocated(state%eActiveRDM2)) deallocate (state%eActiveRDM2)
    if (allocated(state%qSpecies)) then
      do i = 1, size(state%qSpecies)
        if (allocated(state%qSpecies(i)%primCenterXYZ)) deallocate (state%qSpecies(i)%primCenterXYZ)
        if (allocated(state%qSpecies(i)%primType)) deallocate (state%qSpecies(i)%primType)
        if (allocated(state%qSpecies(i)%primLXYZ)) deallocate (state%qSpecies(i)%primLXYZ)
        if (allocated(state%qSpecies(i)%primExp)) deallocate (state%qSpecies(i)%primExp)
        call aim_destroy_basis_shell_archive(state%qSpecies(i)%basisShells)
        if (allocated(state%qSpecies(i)%moOcc)) deallocate (state%qSpecies(i)%moOcc)
        if (allocated(state%qSpecies(i)%moPrimC)) deallocate (state%qSpecies(i)%moPrimC)
        if (allocated(state%qSpecies(i)%gammaEA)) deallocate (state%qSpecies(i)%gammaEA)
      end do
      deallocate (state%qSpecies)
    end if
  end subroutine AimStateBuilder_destroy

  subroutine aim_destroy_basis_shell_archive(archive)
    implicit none
    type(AimBasisShellArchive), intent(inout) :: archive
    if (allocated(archive%center)) deallocate (archive%center)
    if (allocated(archive%angularMomentum)) deallocate (archive%angularMomentum)
    if (allocated(archive%isCartesian)) deallocate (archive%isCartesian)
    if (allocated(archive%groupIndex)) deallocate (archive%groupIndex)
    if (allocated(archive%coefficientsAreNormalized)) deallocate (archive%coefficientsAreNormalized)
    if (allocated(archive%primitiveOffsets)) deallocate (archive%primitiveOffsets)
    if (allocated(archive%exponents)) deallocate (archive%exponents)
    if (allocated(archive%contractionCoefficients)) deallocate (archive%contractionCoefficients)
    archive%nRecords = 0
    archive%nPrimitives = 0
  end subroutine aim_destroy_basis_shell_archive

end module AimStateBuilder_
