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
  use AimEnergyTerms_
  implicit none

  !! The refusal of one run is reported once even though several exporters ask for it.
  logical, save, private :: aim_refusalReported = .false.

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
    integer :: hasNativeRoot = 1                !! 0 for a state that is not a solver root (an SCF determinant)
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
    character(64) :: speciesLeg(3) = ""
    character(64) :: densityKind = "CI_UNRELAXED"
    character(32) :: status = ""
    character(192) :: reason = ""
  end type AimRDMCoverageExport

  !! Row of the operator species table of the proposed layout AIM-MC-EXPORT-1.
  !! Species 1 is the aggregated electron species when the system has electrons.
  type, public :: AimOperatorSpecies
    integer :: index = 0
    character(32) :: symbol = ""
    character(24) :: kind = "OTHER_QUANTUM_PARTICLE"
    real(8) :: massMe = 1.0_8
    real(8) :: charge = 0.0_8
    real(8) :: spin = 0.5_8
    character(16) :: statistics = "FERMION"
    real(8) :: nParticles = 0.0_8
    character(32) :: spinSector = "NOT_APPLICABLE"
    integer :: nAlpha = 0
    integer :: nBeta = 0
    integer :: nRefCenters = 0
    integer, allocatable :: refCenters(:)    !! standard-array indices (1-based)
  end type AimOperatorSpecies

  !> Pair tensor between two quantum species in their natural orbitals, canonical axes [a,c,b,d].
  type, public :: AimPairTensorExport
    integer :: speciesA = 0                     !! index in AimExportState%qSpecies
    integer :: speciesB = 0
    integer(8) :: dimA = 0_8
    integer(8) :: dimB = 0_8
    real(8), allocatable :: values(:)
  end type AimPairTensorExport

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
    logical :: hasRdm2Same = .false.            !! same-species 2-RDM of the GASSCF root, canonical [a,c,b,d]
    real(8), allocatable :: rdm2Same(:)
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
    logical :: hasDeterminantERDM = .false.     !! the electronic pair density is that of a single determinant (HF model state)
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
    integer :: nQQPairs = 0
    type(AimPairTensorExport), allocatable :: qqPairs(:)

    !! Proposed layout AIM-MC-EXPORT-1: operator record, reference centres, energy ledger
    real(8) :: netCharge = 0.0_8                !! fixed charges + quantum species charges - electrons
    integer :: nFixedCharges = 0                !! leading entries of the standard arrays that are classical charges
    integer :: nOpSpecies = 0
    type(AimOperatorSpecies), allocatable :: opSpecies(:)
    integer :: nRefCentres = 0
    integer, allocatable :: refCentre(:)        !! standard-array index of each quantum reference centre (1-based)
    integer, allocatable :: refSpecies(:)       !! operator species index
    integer, allocatable :: refParticle(:)      !! particle index within its species (1-based)
    character(64) :: operatorMethod = ""
    character(32) :: nuclearTreatment = "CLAMPED"
    character(128) :: densityFunctional = "NONE"
    character(128) :: interspeciesCorrelation = "NONE"
    character(40) :: exchangeFractionNote = "1.0"
    character(64) :: solvent = "NONE"
    character(200) :: externalTerms = "NONE"
    character(200) :: kineticModifiers = "NONE"
    logical :: hasKineticModifier = .false.
    character(96) :: referenceNote = ""         !! "SCF reference of a <method> run" when exporting a reference
    logical :: scfConvergenceKnown = .false.
    logical :: scfConverged = .false.
    type(AimEnergyLedger) :: ledger
    logical :: refused = .false.                !! the export cannot describe this run; nothing is written
    character(512) :: refusalReason = ""
    character(160) :: pairReason = ""           !! why the electronic pair density is not exported
    character(40) :: orbitalSetKind = "RESTRICTED_NATURAL_ORBITALS"
    real(8) :: orbitalGramDeviation = 0.0_8     !! max |U^T S U - 1| of the exported electronic orbital set
    real(8) :: orbitalProjectionResidual = 0.0_8
    integer :: nAlphaOrbitals = 0
    integer :: nBetaOrbitals = 0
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
    AimStateBuilder_getExportPrefix, &
    AimStateBuilder_reportRefusal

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

  !> Append a centre of the standard arrays, or reuse the centre already at xyz.
  !! A classical charge falling on a centre that already carries a charge adds to it,
  !! and forceNew always appends (quantum reference centres stay distinct).
  subroutine aim_append_center(xyz, zVal, nAtoms, atomXYZ, atomicZ, idxOut, forceNew)
    implicit none
    real(8), intent(in) :: xyz(3), zVal
    integer, intent(inout) :: nAtoms
    real(8), allocatable, intent(inout) :: atomXYZ(:, :), atomicZ(:)
    integer, intent(out) :: idxOut
    logical, intent(in), optional :: forceNew

    integer :: a
    real(8) :: d2
    real(8), allocatable :: tmpXYZ(:, :), tmpZ(:)
    logical :: distinct

    distinct = .false.
    if (present(forceNew)) distinct = forceNew
    do a = 1, nAtoms
      if (distinct) exit
      d2 = sum((atomXYZ(:, a) - xyz)**2)
      if (d2 <= 1.0D-12) then
        idxOut = a
        if (zVal /= 0.0_8 .and. atomicZ(a) /= 0.0_8) atomicZ(a) = atomicZ(a) + zVal
        if (zVal /= 0.0_8 .and. atomicZ(a) == 0.0_8) atomicZ(a) = zVal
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
    integer :: nCtrA, nCtrB, nCommon, idOverlap, idUnfold, nRef, kRef
    real(8), parameter :: aim_keep_occupation = 1.0D-14
    real(8) :: fixedChargeSum
    real(8), allocatable :: cAOA(:, :), cAOB(:, :), ovAO(:, :), uCommon(:, :), occCommon(:), TA(:, :), TB(:, :)
    logical :: commonOK, detOK, scfKnown, scfConv
    real(8) :: scfValue
    character(160) :: commonReason
    real(8), allocatable :: detDa(:, :), detDb(:, :)

    !! Optional GASSCF checkpoint storage
    integer, allocatable :: gNOrb(:), gNCore(:), gNAct(:), gNVirt(:), gNGAS(:), gSpIDs(:)
    real(8), allocatable :: gC(:, :, :), gRdm1(:, :, :), gRdm1Root(:, :, :, :), gNoRot(:, :, :), gOcc(:, :)
    logical, allocatable :: gHasAct(:)
    type(InterRDMBox), allocatable :: gInter(:, :)
    type(InterRDM5Box), allocatable :: gInterRoot(:, :)
    type(RDM4Box), allocatable :: gRdm2(:)
    type(RDM5Box), allocatable :: gRdm2Root(:)
    real(8), allocatable :: wtsGas(:), evalsGas(:)
    real(8), allocatable :: gTermOne(:, :, :), gTermPair(:, :, :), gTermRes(:)
    real(8), allocatable :: ciOne(:, :)
    real(8) :: gVnn
    logical :: gHaveTerms
    integer, allocatable :: gasTmp1(:), gasTmp2(:), gasTmp3(:)
    real(8), allocatable :: rdm2stSA(:, :, :, :), eig(:), vec(:, :), work(:)
    integer :: info, maxNOrb

    nSp = MolecularSystem_getNumberOfQuantumSpecies()
    targetGas = 1
    gHaveTerms = .false.
    gVnn = 0.0_8
    allocate (ciOne(nSp, 3))
    ciOne = 0.0_8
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

    call aim_inspect_configuration(state, hasCI, hasGasscf)
    if (state%refused) return
    if (len_trim(state%referenceNote) > 0) state%model = trim(state%model)//" ["//trim(state%referenceNote)//"]"

    !! 1. The standard arrays hold the classical fixed charges first, then one reference centre
    !!    (charge 0) per particle of every quantum nuclear species. A quantum nucleus is a quantum
    !!    species of the operator, never a point charge: the reference centre carries no charge.
    state%nAtoms = 0
    state%nRefCentres = 0
    fixedChargeSum = 0.0_8
    allocate (state%atomXYZ(3, 0), state%atomicZ(0))
    do i = 1, size(MolecularSystem_instance%pointCharges)
      if (.not. MolecularSystem_instance%pointCharges(i)%isDummy) then
        call aim_append_center(MolecularSystem_instance%pointCharges(i)%origin, &
                               MolecularSystem_instance%pointCharges(i)%charge, &
                               state%nAtoms, state%atomXYZ, state%atomicZ, idxCtr)
        fixedChargeSum = fixedChargeSum + MolecularSystem_instance%pointCharges(i)%charge
      end if
    end do
    state%nFixedCharges = state%nAtoms
    nRef = 0
    do s = 1, nSp
      if (trim(aim_species_kind(s)) == "QUANTUM_NUCLEUS") nRef = nRef + size(MolecularSystem_instance%species(s)%particles)
    end do
    allocate (state%refCentre(nRef), state%refSpecies(nRef), state%refParticle(nRef))
    kRef = 0
    do s = 1, nSp
      if (trim(aim_species_kind(s)) /= "QUANTUM_NUCLEUS") cycle
      do i = 1, size(MolecularSystem_instance%species(s)%particles)
        call aim_append_center(MolecularSystem_instance%species(s)%particles(i)%origin, 0.0_8, &
                               state%nAtoms, state%atomXYZ, state%atomicZ, idxCtr, forceNew=.true.)
        kRef = kRef + 1
        state%refCentre(kRef) = idxCtr
        state%refSpecies(kRef) = s        !! host species ID until the operator table is built
        state%refParticle(kRef) = i
      end do
    end do
    state%nRefCentres = kRef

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
        !! Decomposition of every root energy (appendix AIMTERM1), when the solver wrote it
        gHaveTerms = .false.
        read (gasUnit, iostat=gasIO) gasMagic
        if (gasIO == 0 .and. gasMagic == "AIMTERM1") then
          read (gasUnit, iostat=gasIO) gasVersion
          if (gasIO == 0 .and. gasVersion == 1) then
            allocate (gTermOne(nSp, 3, nRootsGas), gTermPair(nSp, nSp, nRootsGas), gTermRes(nRootsGas))
            read (gasUnit, iostat=gasIO) gVnn
            if (gasIO == 0) read (gasUnit, iostat=gasIO) gTermOne
            if (gasIO == 0) read (gasUnit, iostat=gasIO) gTermPair
            if (gasIO == 0) read (gasUnit, iostat=gasIO) gTermRes
            gHaveTerms = gasIO == 0
          end if
        end if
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
      !! Spin-resolved electrons (E-ALPHA / E-BETA): one orthonormal spatial set of natural orbitals of
      !! the spin-summed density, spanning the closed span of the alpha and beta orbitals, replaces
      !! the alpha + beta orbital list (whose spatial parts are near-duplicates and fail the loader's
      !! Gram test). TA / TB carry the spin blocks of every RDM into that set.
      state%hasElectrons = .true.
      nKeepA = 0
      nKeepB = 0
      nCtrA = 0
      nCtrB = 0
      if (idA > 0) then
        nCtrA = MolecularSystem_getTotalNumberOfContractions(idA)
        nOcc = MolecularSystem_getOcupationNumber(idA)
        allocate (cTmp(nCtrA, nCtrA), occA(nCtrA), eneA(nCtrA))
        call load_export_mos(idA, nCtrA, nOcc, 1.0_8, cTmp, occA, eneA)
        nKeepA = count(occA > aim_keep_occupation)
        if (nKeepA == 0 .and. nOcc > 0) nKeepA = min(nOcc, nCtrA)
        allocate (cAOA(nCtrA, nKeepA))
        cAOA = cTmp(:, 1:nKeepA)
        deallocate (cTmp)
      end if
      if (idB > 0) then
        nCtrB = MolecularSystem_getTotalNumberOfContractions(idB)
        nOcc = MolecularSystem_getOcupationNumber(idB)
        allocate (cTmp(nCtrB, nCtrB), occB(nCtrB), eneB(nCtrB))
        call load_export_mos(idB, nCtrB, nOcc, 1.0_8, cTmp, occB, eneB)
        nKeepB = count(occB > aim_keep_occupation)
        if (nKeepB == 0 .and. nOcc > 0) nKeepB = min(nOcc, nCtrB)
        allocate (cAOB(nCtrB, nKeepB))
        cAOB = cTmp(:, 1:nKeepB)
        deallocate (cTmp)
      end if
      if (idA > 0 .and. idB > 0) then
        if (nCtrA /= nCtrB) then
          state%refused = .true.
          state%refusalReason = "the alpha and beta electron species have different basis dimensions; "// &
                                "one orthonormal spatial orbital set cannot represent them"
        end if
      end if
      nCtr = max(nCtrA, nCtrB)
      state%nAlpha = 0
      state%nBeta = 0
      if (idA > 0) state%nAlpha = MolecularSystem_getOcupationNumber(idA)
      if (idB > 0) state%nBeta = MolecularSystem_getOcupationNumber(idB)
      state%nElectrons = real(state%nAlpha + state%nBeta, 8)
      state%nAlphaOrbitals = nKeepA
      state%nBetaOrbitals = nKeepB
      state%orbitalSetKind = "CLOSED_SPAN_NATURAL_ORBITALS"

      if (.not. state%refused) then
        idOverlap = merge(idA, idB, idA > 0)
        arguments(1) = "OVERLAP"
        arguments(2) = MolecularSystem_getNameOfSpecies(idOverlap)
        coeffMat = Matrix_getFromFile(unit=wfnUnit, rows=int(nCtr, 8), columns=int(nCtr, 8), &
                                      binary=.true., arguments=arguments)
        allocate (ovAO(nCtr, nCtr))
        ovAO = coeffMat%values
        call Matrix_destructor(coeffMat)
        if (.not. allocated(cAOA)) allocate (cAOA(nCtr, 0))
        if (.not. allocated(cAOB)) allocate (cAOB(nCtr, 0))
        if (.not. allocated(occA)) allocate (occA(0))
        if (.not. allocated(occB)) allocate (occB(0))
        call aim_common_orbital_set(nCtr, ovAO, nKeepA, cAOA, occA(1:nKeepA), nKeepB, cAOB, occB(1:nKeepB), &
                                    nCommon, uCommon, occCommon, TA, TB, &
                                    state%orbitalGramDeviation, state%orbitalProjectionResidual, commonOK, commonReason)
        if (.not. commonOK) then
          state%refused = .true.
          state%refusalReason = "no orthonormal spatial orbital set for the electrons: "//trim(commonReason)
        end if
      end if

      if (.not. state%refused) then
        idUnfold = merge(idA, idB, idA > 0)
        call aim_unfold_species_basis(idUnfold, nCommon, uCommon, state%nEPrims, primXYZ, &
                                      state%ePrimType, state%ePrimLXYZ, state%ePrimExp, state%eMOPrimC)
        state%nEMO = nCommon
        allocate (state%eMOOcc(nCommon), state%eMOEnergy(nCommon), state%eMOSpin(nCommon), &
                  state%ePrimCtr(state%nEPrims))
        state%eMOOcc = occCommon
        state%eMOEnergy = 0.0_8
        state%eMOSpin = 0
        do i = 1, state%nEPrims
          call aim_append_center(primXYZ(:, i), 0.0_8, state%nAtoms, state%atomXYZ, state%atomicZ, state%ePrimCtr(i))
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
            if (state%hasSeparateElectronBasisShells) then
              state%refused = .true.
              state%refusalReason = "the alpha and beta electron species use different contracted-shell "// &
                                    "schemes; one orthonormal spatial orbital set cannot represent them"
            else
              call aim_destroy_basis_shell_archive(state%eBetaBasisShells)
            end if
          end if
        end if
        if (hasGasscf) then
          !! The GASSCF determinant basis fixes M_s but is not spin adapted; do
          !! not present 2|M_s|+1 as the total-spin multiplicity.
          state%multiplicity = 0
        else
          state%multiplicity = abs(state%nAlpha - state%nBeta) + 1
        end if
        deallocate (primXYZ)
      end if

      if (allocated(ovAO)) deallocate (ovAO)
      if (allocated(uCommon)) deallocate (uCommon)
      if (allocated(occCommon)) deallocate (occCommon)
      if (allocated(eneA)) deallocate (eneA)
      if (allocated(eneB)) deallocate (eneB)
    end if

    if (state%refused) then
      if (hasCI) close (ciUnit)
      close (wfnUnit)
      return
    end if

    if (hasGasscf .and. state%hasElectrons .and. (idA > 0 .or. idB > 0)) then
      call aim_build_electronic_active_2rdm(state, idA, idB, nKeepA, nKeepB, TA, TB, &
                                            gNOrb, gNCore, gNAct, gRdm1, gNoRot, gRdm2, gInter)
    else if (state%hasElectrons .and. state%xcTier == 4) then
      allocate (detDa(state%nEMO, state%nEMO), detDb(state%nEMO, state%nEMO))
      detDa = 0.0_8
      detDb = 0.0_8
      detOK = .true.
      if (idE > 0) then
        do p = 1, state%nEMO
          if (abs(state%eMOOcc(p)) > 1.0D-6 .and. abs(state%eMOOcc(p) - 2.0_8) > 1.0D-6) detOK = .false.
          detDa(p, p) = 0.5_8*state%eMOOcc(p)
          detDb(p, p) = 0.5_8*state%eMOOcc(p)
        end do
      else
        do j = 1, nKeepA
          if (abs(occA(j)) > 1.0D-6 .and. abs(occA(j) - 1.0_8) > 1.0D-6) detOK = .false.
          do q = 1, state%nEMO
            do p = 1, state%nEMO
              detDa(p, q) = detDa(p, q) + occA(j)*TA(p, j)*TA(q, j)
            end do
          end do
        end do
        do j = 1, nKeepB
          if (abs(occB(j)) > 1.0D-6 .and. abs(occB(j) - 1.0_8) > 1.0D-6) detOK = .false.
          do q = 1, state%nEMO
            do p = 1, state%nEMO
              detDb(p, q) = detDb(p, q) + occB(j)*TB(p, j)*TB(q, j)
            end do
          end do
        end do
      end if
      if (detOK) then
        call aim_build_determinant_electronic_2rdm(state, detDa, detDb)
      else
        state%pairReason = "fractional orbital occupations: a determinant pair density is not defined"
      end if
      deallocate (detDa, detDb)
    end if
    if (allocated(occA)) deallocate (occA)
    if (allocated(occB)) deallocate (occB)
    if (allocated(cAOA)) deallocate (cAOA)
    if (allocated(cAOB)) deallocate (cAOB)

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
    state%nQQPairs = 0
    allocate (state%qqPairs(max(1, state%nQSpecies*(state%nQSpecies - 1)/2)))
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
          call aim_build_ea_2rdm_no(s, qs, idA, idB, state%nEMO, nKeepA, nKeepB, TA, TB, &
                                    gNOrb, gNCore, gNAct, gRdm1, gNoRot, gInter)
        end if
      end associate
      if (hasGasscf) then
        call aim_build_gas_quantum_pairs(state, qIdx, spMap, gNOrb, gNCore, gNAct, gRdm1, gNoRot, gRdm2, gInter)
      end if
    end do

    deallocate (spMap)

    !! 4. Operator record, net charge and the energy ledger of the exported state
    call aim_build_operator_table(state, fixedChargeSum, idE, idA, idB)
    if (.not. hasGasscf .and. .not. hasCI) then
      call aim_build_scf_ledger(state, wfnUnit, nSp)
    else if (hasGasscf) then
      call aim_build_gas_ledger(state, nSp, gHaveTerms, gVnn, gTermOne, gTermPair, gTermRes, targetGas)
    else
      call aim_build_ci_ledger(state, wfnUnit, nSp, ciOne)
    end if

    !! 5. State identity and species-labelled RDM archive
    if (.not. state%refused) then
      scfKnown = .false.
      scfConv = .false.
      if (.not. hasGasscf .and. aim_wfn_has_label(wfnUnit, "SCFCONVERGED")) then
        call Vector_getFromFile(unit=wfnUnit, binary=.true., value=scfValue, arguments=["SCFCONVERGED"])
        scfKnown = .true.
        scfConv = scfValue > 0.5_8
      end if
      state%scfConvergenceKnown = scfKnown
      state%scfConverged = scfConv
      if (.not. hasGasscf .or. state%rdmStateCount > 0) then
        call aim_build_species_archive(state, hasGasscf, hasCI, int(targetGas - 1, 8), scfConv, scfKnown)
      end if
    end if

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
        if (hasCI) call aim_one_body_energies(wfnUnit, id, n, coeff, occ, ciOne(id, :))
      end if
    end subroutine load_export_mos

  end subroutine AimStateBuilder_build

  !> One S-orthonormal set of natural orbitals of the spin-summed density, spanning the closed
  !! span of the alpha and beta orbitals (alpha orbitals plus the S-orthogonalised residual of
  !! the beta orbitals; no occupation cutoff). TA/TB carry each spin block into that set
  !! (T_s = U^T S C_s), so the spin blocks of any RDM can be transformed exactly.
  subroutine aim_common_orbital_set(nAO, S, nA, CA, occA, nB, CB, occB, m, U, occ, TA, TB, &
                                    gramDeviation, projectionResidual, ok, reason)
    implicit none
    integer, intent(in) :: nAO, nA, nB
    real(8), intent(in) :: S(nAO, nAO), CA(nAO, nA), CB(nAO, nB), occA(nA), occB(nB)
    integer, intent(out) :: m
    real(8), allocatable, intent(out) :: U(:, :), occ(:), TA(:, :), TB(:, :)
    real(8), intent(out) :: gramDeviation, projectionResidual
    logical, intent(out) :: ok
    character(*), intent(out) :: reason

    !! eigenvalue of the residual Gram matrix, i.e. a residual norm of 1e-12
    real(8), parameter :: rankTolerance = 1.0D-24
    integer :: nExtra, i, j, k, info, m0, pass
    real(8), allocatable :: Tab(:, :), R(:, :), G(:, :), lam(:), E(:, :), U0(:, :), D0(:, :), W(:, :)
    real(8), allocatable :: T0A(:, :), T0B(:, :), work(:), SE(:, :), Gm(:, :), res(:, :), Sres(:, :), mu(:)
    real(8) :: spinResidual, d

    ok = .false.
    reason = ""
    m = 0
    gramDeviation = 0.0_8
    projectionResidual = 0.0_8

    if (nA + nB <= 0) then
      reason = "no electron orbitals"
      return
    end if

    !! 1. closed span: the alpha set plus the S-orthogonalised residual of the beta set
    nExtra = 0
    allocate (E(nAO, max(1, nB)))
    E = 0.0_8
    if (nB > 0) then
      allocate (R(nAO, nB), G(nB, nB), lam(nB), work(max(1, 3*nB)))
      R = CB
      do pass = 1, 2
        if (nA > 0) then
          allocate (Tab(nA, nB))
          Tab = matmul(transpose(CA), matmul(S, R))
          R = R - matmul(CA, Tab)
          deallocate (Tab)
        end if
      end do
      G = matmul(transpose(R), matmul(S, R))
      G = 0.5_8*(G + transpose(G))
      call dsyev("V", "U", nB, G, nB, lam, work, size(work), info)
      if (info /= 0) then
        reason = "diagonalisation of the beta residual Gram matrix failed"
        return
      end if
      do j = 1, nB
        if (lam(j) > rankTolerance) then
          nExtra = nExtra + 1
          E(:, nExtra) = matmul(R, G(:, j))/sqrt(lam(j))
        end if
      end do
      deallocate (R, G, lam, work)
    end if

    !! Re-orthogonalise the added directions against the alpha set and among themselves.
    if (nExtra > 0) then
      do pass = 1, 2
        if (nA > 0) E(:, 1:nExtra) = E(:, 1:nExtra) - matmul(CA, matmul(transpose(CA), matmul(S, E(:, 1:nExtra))))
        allocate (SE(nAO, nExtra), Gm(nExtra, nExtra), lam(nExtra), work(max(1, 3*nExtra)))
        SE = matmul(S, E(:, 1:nExtra))
        Gm = matmul(transpose(E(:, 1:nExtra)), SE)
        Gm = 0.5_8*(Gm + transpose(Gm))
        call dsyev("V", "U", nExtra, Gm, nExtra, lam, work, size(work), info)
        if (info /= 0 .or. any(lam <= 0.0_8)) then
          reason = "re-orthogonalisation of the added beta directions failed"
          return
        end if
        allocate (R(nExtra, nExtra))
        do j = 1, nExtra
          do i = 1, nExtra
            R(i, j) = Gm(i, j)/sqrt(lam(j))
          end do
        end do
        E(:, 1:nExtra) = matmul(E(:, 1:nExtra), matmul(R, transpose(Gm)))
        deallocate (SE, Gm, lam, work, R)
      end do
    end if

    m0 = nA + nExtra
    if (m0 <= 0 .or. m0 > nAO) then
      reason = "closed span of the alpha and beta orbitals has an invalid dimension"
      return
    end if
    allocate (U0(nAO, m0))
    if (nA > 0) U0(:, 1:nA) = CA
    if (nExtra > 0) U0(:, nA + 1:m0) = E(:, 1:nExtra)
    deallocate (E)

    !! 2. spin blocks in the closed-span basis and the spin-summed 1-RDM
    allocate (T0A(m0, nA), T0B(m0, nB))
    if (nA > 0) T0A = matmul(transpose(U0), matmul(S, CA))
    if (nB > 0) T0B = matmul(transpose(U0), matmul(S, CB))
    allocate (D0(m0, m0))
    D0 = 0.0_8
    do k = 1, nA
      do j = 1, m0
        do i = 1, m0
          D0(i, j) = D0(i, j) + occA(k)*T0A(i, k)*T0A(j, k)
        end do
      end do
    end do
    do k = 1, nB
      do j = 1, m0
        do i = 1, m0
          D0(i, j) = D0(i, j) + occB(k)*T0B(i, k)*T0B(j, k)
        end do
      end do
    end do

    !! 3. natural orbitals of the spin-summed density inside the span
    allocate (W(m0, m0), mu(m0), work(max(1, 3*m0)))
    W = 0.5_8*(D0 + transpose(D0))
    call dsyev("V", "U", m0, W, m0, mu, work, size(work), info)
    if (info /= 0) then
      reason = "diagonalisation of the spin-summed 1-RDM failed"
      return
    end if
    m = m0
    allocate (U(nAO, m), occ(m), TA(m, nA), TB(m, nB))
    do j = 1, m
      k = m - j + 1
      occ(j) = mu(k)
      U(:, j) = matmul(U0, W(:, k))
      if (nA > 0) TA(j, :) = matmul(W(:, k), T0A)
      if (nB > 0) TB(j, :) = matmul(W(:, k), T0B)
    end do
    deallocate (U0, T0A, T0B, D0, W, mu, work)

    !! 4. checks: orthonormality of the exported set and exact reproduction of each spin set
    allocate (Gm(m, m), SE(nAO, m))
    SE = matmul(S, U)
    Gm = matmul(transpose(U), SE)
    do j = 1, m
      do i = 1, m
        d = abs(Gm(i, j) - merge(1.0_8, 0.0_8, i == j))
        if (d > gramDeviation) gramDeviation = d
      end do
    end do
    deallocate (Gm)
    if (nA > 0) then
      allocate (res(nAO, nA), Sres(nAO, nA))
      res = CA - matmul(U, TA)
      Sres = matmul(S, res)
      spinResidual = sqrt(max(0.0_8, sum(res*Sres)))
      projectionResidual = max(projectionResidual, spinResidual)
      deallocate (res, Sres)
    end if
    if (nB > 0) then
      allocate (res(nAO, nB), Sres(nAO, nB))
      res = CB - matmul(U, TB)
      Sres = matmul(S, res)
      spinResidual = sqrt(max(0.0_8, sum(res*Sres)))
      projectionResidual = max(projectionResidual, spinResidual)
      deallocate (res, Sres)
    end if
    deallocate (SE)
    if (gramDeviation > 1.0D-8) then
      write (reason, '(A,ES10.2)') "Gram deviation of the exported orbital set is ", gramDeviation
      return
    end if
    if (projectionResidual > 1.0D-9) then
      write (reason, '(A,ES10.2)') "an alpha or beta orbital set is not contained in the exported span (residual ", &
        projectionResidual
      return
    end if
    ok = .true.
  end subroutine aim_common_orbital_set

  !> Row-major flattening (first index slowest) of a 4-index array of extent m in every index.
  subroutine aim_flatten_row_major(t, m, flat)
    implicit none
    integer, intent(in) :: m
    real(8), intent(in) :: t(m, m, m, m)
    real(8), intent(out) :: flat(:)
    integer :: p, q, r, s
    integer(8) :: idx
    idx = 0_8
    do p = 1, m
      do q = 1, m
        do r = 1, m
          do s = 1, m
            idx = idx + 1_8
            flat(idx) = t(p, q, r, s)
          end do
        end do
      end do
    end do
  end subroutine aim_flatten_row_major

  !> GASSCF target root: spin-summed 1-RDM and 2-RDM of the electrons in the common natural-orbital
  !! set (state%eMOPrimC). The alpha-alpha, beta-beta and alpha-beta blocks are reconstructed in
  !! the natural orbitals of each spin species (closed core + active) and carried into the common
  !! set with TA/TB; P2[p,q,r,s] = sum over spins of <a+_p a+_r a_s a_q>, trace N(N-1).
  subroutine aim_build_electronic_active_2rdm(state, idA, idB, nKeepA, nKeepB, TA, TB, &
                                               gNOrb, gNCore, gNAct, gRdm1, gNoRot, gRdm2, gInter)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: idA, idB, nKeepA, nKeepB
    real(8), intent(in) :: TA(:, :), TB(:, :)
    integer, intent(in) :: gNOrb(:), gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :), gNoRot(:, :, :)
    type(RDM4Box), intent(in) :: gRdm2(:)
    type(InterRDMBox), intent(in) :: gInter(:, :)

    integer, parameter :: maxExportActive = 64
    integer :: nA, nB, m, nSrcA, nSrcB, p, q, r, s, i
    integer(8) :: n2, n4, idx
    real(8), allocatable :: uA(:, :), uB(:, :), srcAA(:, :, :, :), srcBB(:, :, :, :), srcAB(:, :, :, :)
    real(8), allocatable :: aa(:, :, :, :), bb(:, :, :, :), ab(:, :, :, :)
    real(8), allocatable :: tmp(:, :, :, :), acc(:, :, :, :), abT(:, :, :, :)

    state%hasActiveERDM = .false.
    if (allocated(state%eActiveRDM1)) deallocate (state%eActiveRDM1)
    if (allocated(state%eActiveRDM2)) deallocate (state%eActiveRDM2)
    nA = max(0, nKeepA)
    nB = max(0, nKeepB)
    m = state%nEMO
    if (m <= 0 .or. m > maxExportActive) then
      state%pairReason = "the common electronic orbital set has more than 64 orbitals"
      return
    end if

    nSrcA = 0
    nSrcB = 0
    if (idA > 0) nSrcA = gNCore(idA) + gNAct(idA)
    if (idB > 0) nSrcB = gNCore(idB) + gNAct(idB)
    if (nSrcA > maxExportActive .or. nSrcB > maxExportActive) then
      state%pairReason = "a spin species has more than 64 occupied GASSCF orbitals"
      return
    end if
    if (idA > 0) then
      if (nSrcA > gNOrb(idA) .or. nA > nSrcA) then
        state%pairReason = "alpha natural orbitals exceed the core+active space of the GASSCF checkpoint"
        return
      end if
    end if
    if (idB > 0) then
      if (nSrcB > gNOrb(idB) .or. nB > nSrcB) then
        state%pairReason = "beta natural orbitals exceed the core+active space of the GASSCF checkpoint"
        return
      end if
    end if

    n2 = int(m, 8)*int(m, 8)
    n4 = n2*n2
    allocate (state%eActiveRDM1(n2), state%eActiveRDM2(n4))
    state%eActiveRDM1 = 0.0_8
    state%eActiveRDM2 = 0.0_8
    do i = 1, m
      state%eActiveRDM1((i - 1)*m + i) = state%eMOOcc(i)
    end do
    allocate (acc(m, m, m, m))
    acc = 0.0_8

    if (nA > 0) then
      allocate (uA(nSrcA, nA), srcAA(nSrcA, nSrcA, nSrcA, nSrcA))
      uA = gNoRot(1:nSrcA, 1:nA, idA)
      do p = 1, nSrcA
        do q = 1, nSrcA
          do r = 1, nSrcA
            do s = 1, nSrcA
              srcAA(p, q, r, s) = aim_gasscf_full_rdm2_ss(p, q, r, s, idA, gNCore, gNAct, gRdm1, gRdm2)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(srcAA, uA, uA, uA, uA, aa)
      call aim_transform_rdm4(aa, transpose(TA), transpose(TA), transpose(TA), transpose(TA), tmp)
      acc = acc + tmp
      deallocate (srcAA, aa)
    end if

    if (nB > 0) then
      allocate (uB(nSrcB, nB), srcBB(nSrcB, nSrcB, nSrcB, nSrcB))
      uB = gNoRot(1:nSrcB, 1:nB, idB)
      do p = 1, nSrcB
        do q = 1, nSrcB
          do r = 1, nSrcB
            do s = 1, nSrcB
              srcBB(p, q, r, s) = aim_gasscf_full_rdm2_ss(p, q, r, s, idB, gNCore, gNAct, gRdm1, gRdm2)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(srcBB, uB, uB, uB, uB, bb)
      call aim_transform_rdm4(bb, transpose(TB), transpose(TB), transpose(TB), transpose(TB), tmp)
      acc = acc + tmp
      deallocate (srcBB, bb)
    end if

    if (nA > 0 .and. nB > 0) then
      allocate (srcAB(nSrcA, nSrcA, nSrcB, nSrcB))
      do p = 1, nSrcA
        do q = 1, nSrcA
          do r = 1, nSrcB
            do s = 1, nSrcB
              srcAB(p, q, r, s) = aim_gasscf_full_rdm2_st(p, q, r, s, idA, idB, gNCore, gNAct, gRdm1, gInter)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(srcAB, uA, uA, uB, uB, ab)
      !! alpha-beta block <a+_pa a+_rb a_sb a_qa> and its pair-exchanged beta-alpha partner
      call aim_transform_rdm4(ab, transpose(TA), transpose(TA), transpose(TB), transpose(TB), tmp)
      acc = acc + tmp
      allocate (abT(nB, nB, nA, nA))
      do p = 1, nB
        do q = 1, nB
          do r = 1, nA
            do s = 1, nA
              abT(p, q, r, s) = ab(r, s, p, q)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(abT, transpose(TB), transpose(TB), transpose(TA), transpose(TA), tmp)
      acc = acc + tmp
      deallocate (srcAB, ab, abT)
    end if
    call aim_flatten_row_major(acc, m, state%eActiveRDM2)
    deallocate (acc)
    if (allocated(tmp)) deallocate (tmp)
    state%nEActive = m

    if (.not. aim_electronic_2rdm_is_consistent(state)) then
      deallocate (state%eActiveRDM1, state%eActiveRDM2)
      state%nEActive = 0
      state%pairReason = "the spin-summed GASSCF 2-RDM fails the trace and contraction checks"
      return
    end if

    state%hasActiveERDM = .true.
    state%xcTier = 1
    state%pairDensityUnavailable = .false.
    state%noExchange = .false.
  end subroutine aim_build_electronic_active_2rdm

  !> Single-determinant (HF) electrons: spin-summed 1-RDM and 2-RDM in the exported orbital set from
  !! the spin blocks Da, Db of the determinant in that set (restricted: Da = Db = D/2):
  !! P2[p,q,r,s] = sum_{ss'} D_s[p,q] D_s'[r,s] - sum_s D_s[p,s] D_s[r,q], chemist order, trace N(N-1).
  subroutine aim_build_determinant_electronic_2rdm(state, Da, Db)
    implicit none
    type(AimExportState), intent(inout) :: state
    real(8), intent(in) :: Da(:, :), Db(:, :)
    integer, parameter :: maxExportActive = 64
    integer :: n, p, q, r, s
    integer(8) :: n2, n4, idx
    real(8) :: value

    state%hasActiveERDM = .false.
    if (allocated(state%eActiveRDM1)) deallocate (state%eActiveRDM1)
    if (allocated(state%eActiveRDM2)) deallocate (state%eActiveRDM2)
    n = state%nEMO
    if (n <= 0) return
    if (n > maxExportActive) then
      state%pairReason = "the electronic orbital set has more than 64 orbitals"
      return
    end if
    if (size(Da, 1) /= n .or. size(Da, 2) /= n .or. size(Db, 1) /= n .or. size(Db, 2) /= n) return
    if (.not. all(ieee_is_finite(Da)) .or. .not. all(ieee_is_finite(Db))) return

    n2 = int(n, 8)*int(n, 8)
    n4 = n2*n2
    state%nEActive = n
    allocate (state%eActiveRDM1(n2), state%eActiveRDM2(n4))
    state%eActiveRDM1 = 0.0_8
    state%eActiveRDM2 = 0.0_8
    do q = 1, n
      do p = 1, n
        state%eActiveRDM1((p - 1)*n + q) = Da(p, q) + Db(p, q)
      end do
    end do
    do p = 1, n
      do q = 1, n
        do r = 1, n
          do s = 1, n
            value = (Da(p, q) + Db(p, q))*(Da(r, s) + Db(r, s)) - Da(p, s)*Da(r, q) - Db(p, s)*Db(r, q)
            idx = (((int(p - 1, 8)*n + (q - 1))*n + (r - 1))*n) + s
            state%eActiveRDM2(idx) = value
          end do
        end do
      end do
    end do

    if (.not. aim_electronic_2rdm_is_consistent(state)) then
      deallocate (state%eActiveRDM1, state%eActiveRDM2)
      state%nEActive = 0
      state%pairReason = "the determinant 2-RDM fails the trace and contraction checks"
      return
    end if
    state%hasActiveERDM = .true.
    state%hasDeterminantERDM = .true.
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
    if (abs(tr1 - state%nElectrons) > 1.0D-9 * max(1.0_8, abs(state%nElectrons))) return
    if (abs(tr2 - targetTrace) > 1.0D-9 * max(1.0_8, abs(targetTrace))) return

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
        tolerance = 1.0D-9 * max(1.0_8, abs(target))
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

  !> Electron-nucleus pair 2-RDM of quantum species sIdx, spin-summed over the electrons and written in
  !! the common electronic orbital set (TA/TB carry the alpha and beta natural orbitals into it) and
  !! in the natural orbitals of the species: gamma[(p,a),(q,b)] = <a+_p a+_a a_b a_q> (legacy layout).
  subroutine aim_build_ea_2rdm_no(sIdx, qs, idA, idB, nEMO, nKeepA, nKeepB, TA, TB, &
                                  gNOrb, gNCore, gNAct, gRdm1, gNoRot, gInter)
    implicit none
    integer, intent(in) :: sIdx, idA, idB, nEMO, nKeepA, nKeepB
    type(AimSpeciesExport), intent(inout) :: qs
    real(8), intent(in) :: TA(:, :), TB(:, :)
    integer, intent(in) :: gNOrb(:), gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :), gNoRot(:, :, :)
    type(InterRDMBox), intent(in) :: gInter(:, :)

    integer :: nSpOrb, ePass, eID, nKeepE
    integer(8) :: pairDim, totLen, idx
    integer :: nOe, nOs, nce, ncs, nae, nas, p, q, r, u, i, j, a, b
    real(8), allocatable :: gMO(:, :, :, :), tmp(:, :, :, :), gNO(:, :, :, :)
    real(8), allocatable :: Ve(:, :), Vs(:, :), M(:, :), N(:, :), Tsel(:, :), Mc(:, :)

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
        eID = idA; nKeepE = nKeepA
      else
        eID = idB; nKeepE = nKeepB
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

      !! carry the electronic indices into the common set: Mc = T gNO(:,:,a,b) T^T
      allocate (Tsel(nEMO, nKeepE), Mc(nEMO, nEMO))
      if (ePass == 1) then
        Tsel = TA(:, 1:nKeepE)
      else
        Tsel = TB(:, 1:nKeepE)
      end if
      do a = 1, nSpOrb
        do b = 1, nSpOrb
          Mc = matmul(Tsel, matmul(gNO(:, :, a, b), transpose(Tsel)))
          do q = 1, nEMO
            do p = 1, nEMO
              idx = ((int(p - 1, 8)*nSpOrb + (a - 1))*pairDim) + (int(q - 1, 8)*nSpOrb + (b - 1)) + 1
              qs%gammaEA(idx) = qs%gammaEA(idx) + Mc(p, q)
            end do
          end do
        end do
      end do
      deallocate (Tsel, Mc)

      deallocate (Ve, gMO, tmp, gNO)
    end do

    deallocate (Vs)
  end subroutine aim_build_ea_2rdm_no

  !> GASSCF root: same-species 2-RDM of quantum species qIdx (two or more particles) and its pair tensors with
  !! the earlier quantum species, reconstructed from the closed core and the active space and carried into the
  !! natural orbitals exported for each species. Canonical axes [a,c,b,d] = <a+_a a+_c a_d a_b>.
  subroutine aim_build_gas_quantum_pairs(state, qIdx, hostIDs, gNOrb, gNCore, gNAct, gRdm1, gNoRot, gRdm2, gInter)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: qIdx, hostIDs(:)
    integer, intent(in) :: gNOrb(:), gNCore(:), gNAct(:)
    real(8), intent(in) :: gRdm1(:, :, :), gNoRot(:, :, :)
    type(RDM4Box), intent(in) :: gRdm2(:)
    type(InterRDMBox), intent(in) :: gInter(:, :)

    integer, parameter :: maxPairDimension = 4194304
    integer :: s, t, r, nSrcS, nSrcT, n, nT, a, b, c, d, p, q, u, v
    integer(8) :: idx
    real(8), allocatable :: src4(:, :, :, :), out4(:, :, :, :), Vs(:, :), Vt(:, :)

    s = hostIDs(qIdx)
    nSrcS = gNCore(s) + gNAct(s)
    n = state%qSpecies(qIdx)%nOrb
    if (n <= 0 .or. nSrcS <= 0 .or. nSrcS > gNOrb(s) .or. n > nSrcS) return
    allocate (Vs(nSrcS, n))
    Vs = gNoRot(1:nSrcS, 1:n, s)

    if (state%qSpecies(qIdx)%nParticles > 1.5_8 .and. int(n, 8)**4 <= maxPairDimension) then
      allocate (src4(nSrcS, nSrcS, nSrcS, nSrcS))
      do v = 1, nSrcS
        do u = 1, nSrcS
          do q = 1, nSrcS
            do p = 1, nSrcS
              src4(p, q, u, v) = aim_gasscf_full_rdm2_ss(p, q, u, v, s, gNCore, gNAct, gRdm1, gRdm2)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(src4, Vs, Vs, Vs, Vs, out4)
      allocate (state%qSpecies(qIdx)%rdm2Same(int(n, 8)**4))
      idx = 0_8
      do a = 1, n
        do c = 1, n
          do b = 1, n
            do d = 1, n
              idx = idx + 1_8
              state%qSpecies(qIdx)%rdm2Same(idx) = out4(a, b, c, d)
            end do
          end do
        end do
      end do
      state%qSpecies(qIdx)%hasRdm2Same = .true.
      deallocate (src4, out4)
    end if

    do r = 1, qIdx - 1
      t = hostIDs(r)
      nSrcT = gNCore(t) + gNAct(t)
      nT = state%qSpecies(r)%nOrb
      if (nT <= 0 .or. nSrcT <= 0 .or. nSrcT > gNOrb(t) .or. nT > nSrcT) cycle
      if (int(nT, 8)*int(n, 8)*int(nT, 8)*int(n, 8) > maxPairDimension) cycle
      allocate (Vt(nSrcT, nT), src4(nSrcT, nSrcT, nSrcS, nSrcS))
      Vt = gNoRot(1:nSrcT, 1:nT, t)
      do v = 1, nSrcS
        do u = 1, nSrcS
          do q = 1, nSrcT
            do p = 1, nSrcT
              src4(p, q, u, v) = aim_gasscf_full_rdm2_st(p, q, u, v, t, s, gNCore, gNAct, gRdm1, gInter)
            end do
          end do
        end do
      end do
      call aim_transform_rdm4(src4, Vt, Vt, Vs, Vs, out4)
      state%nQQPairs = state%nQQPairs + 1
      associate (pr => state%qqPairs(state%nQQPairs))
        pr%speciesA = r
        pr%speciesB = qIdx
        pr%dimA = int(nT, 8)
        pr%dimB = int(n, 8)
        allocate (pr%values(int(nT, 8)*int(n, 8)*int(nT, 8)*int(n, 8)))
        idx = 0_8
        do a = 1, nT
          do c = 1, n
            do b = 1, nT
              do d = 1, n
                idx = idx + 1_8
                pr%values(idx) = out4(a, b, c, d)
              end do
            end do
          end do
        end do
      end associate
      deallocate (Vt, src4, out4)
    end do
    deallocate (Vs)
  end subroutine aim_build_gas_quantum_pairs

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

  !> Kind of a host species for the operator table.
  function aim_species_kind(s) result(kind)
    implicit none
    integer, intent(in) :: s
    character(24) :: kind
    character(30) :: nm, sy

    nm = trim(String_getUppercase(trim(MolecularSystem_instance%species(s)%name)))
    sy = trim(String_getUppercase(trim(MolecularSystem_instance%species(s)%symbol)))
    if (aim_is_electronic_name(nm)) then
      kind = "ELECTRON"
    else if (nm == "E+" .or. sy == "E+") then
      kind = "POSITRON"
    else if (nm == "U+" .or. nm == "U-" .or. sy == "U+" .or. sy == "U-" .or. nm(1:2) == "MU") then
      kind = "MUON"
    else if (MolecularSystem_instance%species(s)%charge > 0.0_8 .and. &
             MolecularSystem_instance%species(s)%mass > 100.0_8) then
      kind = "QUANTUM_NUCLEUS"
    else
      kind = "OTHER_QUANTUM_PARTICLE"
    end if
  end function aim_species_kind

  !> True when lowdin.wfn holds the labelled record (label, species) written by MultiSCF_saveWfn.
  !! The scan is the one of Vector_getFromFile, but it ends quietly at the end of the file.
  logical function aim_wfn_has_record(unit, label, speciesName) result(found)
    implicit none
    integer, intent(in) :: unit
    character(*), intent(in) :: label, speciesName
    character(5000) :: line
    integer :: status

    found = .false.
    rewind (unit)
    do
      line = ""
      read (unit, iostat=status) line(1:len_trim(label))
      if (status == -1) return
      if (trim(line) == trim(label)) then
        line = ""
        read (unit, iostat=status) line(1:len_trim(speciesName))
        if (status == -1) return
        if (trim(line) == trim(speciesName)) then
          found = .true.
          return
        end if
      end if
    end do
  end function aim_wfn_has_record

  !> True when lowdin.wfn holds a record with this single label (no species label).
  logical function aim_wfn_has_label(unit, label) result(found)
    implicit none
    integer, intent(in) :: unit
    character(*), intent(in) :: label
    character(5000) :: line
    integer :: status

    found = .false.
    rewind (unit)
    do
      line = ""
      read (unit, iostat=status) line(1:len_trim(label))
      if (status == -1) return
      if (trim(line) == trim(label)) then
        found = .true.
        return
      end if
    end do
  end function aim_wfn_has_label

  !> Read the run configuration that defines the exported operator and decide whether the export
  !! can describe the run. Post-SCF totals (MP, EN, PT, NOCI, TDHF) are refused unless the SCF
  !! reference is requested explicitly; terms AIM cannot evaluate are named, not refused.
  subroutine aim_inspect_configuration(state, hasCI, hasGasscf)
    implicit none
    type(AimExportState), intent(inout) :: state
    logical, intent(in) :: hasCI, hasGasscf

    character(160) :: postScf
    character(64) :: envValue
    character(40) :: piece
    integer :: envLength
    logical :: asReference

    postScf = ""
    if (CONTROL_instance%MOLLER_PLESSET_CORRECTION /= 0) then
      write (piece, '("MP",I0)') CONTROL_instance%MOLLER_PLESSET_CORRECTION
      postScf = trim(postScf)//" "//trim(piece)
    end if
    if (CONTROL_instance%EPSTEIN_NESBET_CORRECTION /= 0) then
      write (piece, '("EN",I0)') CONTROL_instance%EPSTEIN_NESBET_CORRECTION
      postScf = trim(postScf)//" "//trim(piece)
    end if
    if (CONTROL_instance%PT_ORDER /= 0) then
      write (piece, '("PT",I0)') CONTROL_instance%PT_ORDER
      postScf = trim(postScf)//" "//trim(piece)
    end if
    if (CONTROL_instance%NONORTHOGONAL_CONFIGURATION_INTERACTION) postScf = trim(postScf)//" NOCI"
    if (CONTROL_instance%TDHF) postScf = trim(postScf)//" TDHF"
    postScf = adjustl(postScf)

    if (len_trim(postScf) > 0 .and. .not. hasCI .and. .not. hasGasscf) then
      envValue = ""
      call get_environment_variable("OPENLOWDIN_AIM_EXPORT_SCF_REFERENCE", envValue, length=envLength)
      asReference = envLength > 0 .and. (envValue(1:1) == "1" .or. envValue(1:1) == "T" .or. &
                                         envValue(1:1) == "t" .or. envValue(1:1) == "Y" .or. envValue(1:1) == "y")
      if (asReference) then
        state%referenceNote = "SCF reference of a "//trim(postScf)//" run"
      else
        state%refused = .true.
        state%refusalReason = "this run adds a post-SCF correction ("//trim(postScf)//") whose total energy the export "// &
          "does not describe; the exported state would be the SCF reference. Set "// &
          "OPENLOWDIN_AIM_EXPORT_SCF_REFERENCE=1 to export the SCF reference, labelled as such, with the SCF energy."
        return
      end if
    end if

    !! the GASSCF solver builds its Hamiltonian from the bare core and the Coulomb integrals only: terms of the
    !! SCF operator that it does not contain would be named in the operator record but absent from the root energy
    if (hasGasscf) then
      if (CONTROL_instance%COSMO .or. &
          trim(CONTROL_instance%NUCLEAR_ELECTRON_CORRELATION_FUNCTIONAL) /= "NONE" .or. &
          trim(CONTROL_instance%POSITRON_ELECTRON_CORRELATION_FUNCTIONAL) /= "NONE" .or. &
          trim(CONTROL_instance%MUON_ELECTRON_CORRELATION_FUNCTIONAL) /= "NONE" .or. &
          trim(CONTROL_instance%METHOD) == "RKS" .or. trim(CONTROL_instance%METHOD) == "UKS") then
        state%refused = .true.
        state%refusalReason = "the GASSCF solver does not include the solvent (COSMO) or interspecies correlation "// &
                              "functional terms of this run's operator, so its root energy is not the energy of that operator"
        return
      end if
    end if

    !! operator descriptors
    if (hasGasscf) then
      state%operatorMethod = "SA-GASSCF"
    else if (hasCI) then
      state%operatorMethod = "CI:"//trim(CONTROL_instance%CONFIGURATION_INTERACTION_LEVEL)
    else
      state%operatorMethod = trim(CONTROL_instance%METHOD)
    end if
    if (len_trim(state%referenceNote) > 0) state%operatorMethod = trim(state%referenceNote)

    if (trim(CONTROL_instance%METHOD) == "RKS" .or. trim(CONTROL_instance%METHOD) == "UKS") then
      state%densityFunctional = "EXCHANGE="//trim(CONTROL_instance%ELECTRON_EXCHANGE_FUNCTIONAL)// &
        " CORRELATION="//trim(CONTROL_instance%ELECTRON_CORRELATION_FUNCTIONAL)// &
        " EXCHANGE_CORRELATION="//trim(CONTROL_instance%ELECTRON_EXCHANGE_CORRELATION_FUNCTIONAL)
      state%exchangeFractionNote = "defined by the functional"
    else
      state%densityFunctional = "NONE"
      state%exchangeFractionNote = "1.0"
    end if
    state%interspeciesCorrelation = "NUCLEAR_ELECTRON="//trim(CONTROL_instance%NUCLEAR_ELECTRON_CORRELATION_FUNCTIONAL)// &
      " POSITRON_ELECTRON="//trim(CONTROL_instance%POSITRON_ELECTRON_CORRELATION_FUNCTIONAL)// &
      " MUON_ELECTRON="//trim(CONTROL_instance%MUON_ELECTRON_CORRELATION_FUNCTIONAL)

    if (CONTROL_instance%COSMO) then
      write (state%solvent, '(A,ES12.5)') "COSMO eps=", CONTROL_instance%COSMO_SOLVENT_DIELECTRIC
    end if

    state%externalTerms = ""
    if (CONTROL_instance%IS_THERE_EXTERNAL_POTENTIAL) state%externalTerms = trim(state%externalTerms)//" GAUSSIAN_EXTERNAL_POTENTIAL"
    if (sum(abs(CONTROL_instance%ELECTRIC_FIELD)) /= 0.0_8) then
      write (piece, '(3(ES11.3))') CONTROL_instance%ELECTRIC_FIELD
      state%externalTerms = trim(state%externalTerms)//" ELECTRIC_FIELD"//trim(piece)
    end if
    if (CONTROL_instance%ARE_THERE_QDO_POTENTIALS) state%externalTerms = trim(state%externalTerms)//" QDO"
    if (CONTROL_instance%CHARGES_MM) state%externalTerms = trim(state%externalTerms)//" MM_POINT_CHARGES"
    state%externalTerms = adjustl(state%externalTerms)
    if (len_trim(state%externalTerms) == 0) state%externalTerms = "NONE"

    state%kineticModifiers = ""
    if (CONTROL_instance%REMOVE_TRANSLATIONAL_CONTAMINATION) &
      state%kineticModifiers = trim(state%kineticModifiers)//" REMOVE_TRANSLATIONAL_CONTAMINATION"
    if (CONTROL_instance%FINITE_MASS_CORRECTION) &
      state%kineticModifiers = trim(state%kineticModifiers)//" FINITE_MASS_CORRECTION"
    if (CONTROL_instance%SET_QDO_ENERGY_ZERO) &
      state%kineticModifiers = trim(state%kineticModifiers)//" SET_QDO_ENERGY_ZERO"
    state%kineticModifiers = adjustl(state%kineticModifiers)
    state%hasKineticModifier = len_trim(state%kineticModifiers) > 0
    if (.not. state%hasKineticModifier) state%kineticModifiers = "NONE"
  end subroutine aim_inspect_configuration

  !> Operator species table (species 1 = aggregated electrons), quantum reference centres mapped to
  !! it, and the net charge of the exported system.
  subroutine aim_build_operator_table(state, fixedChargeSum, idE, idA, idB)
    implicit none
    type(AimExportState), intent(inout) :: state
    real(8), intent(in) :: fixedChargeSum
    integer, intent(in) :: idE, idA, idB

    integer :: q, k, base, idRef, nOp
    real(8) :: quantumCharge

    nOp = state%nQSpecies
    base = 0
    if (state%hasElectrons) then
      nOp = nOp + 1
      base = 1
    end if
    state%nOpSpecies = nOp
    allocate (state%opSpecies(nOp))
    if (state%hasElectrons) then
      idRef = idE
      if (idRef <= 0) idRef = merge(idA, idB, idA > 0)
      associate (op => state%opSpecies(1))
        op%index = 1
        op%symbol = "E-"
        op%kind = "ELECTRON"
        op%massMe = MolecularSystem_getMass(idRef)
        op%charge = MolecularSystem_getCharge(idRef)
        op%spin = 0.5_8
        op%statistics = "FERMION"
        op%nParticles = state%nElectrons
        op%spinSector = "ALPHA_BETA_SUMMED"
        op%nAlpha = state%nAlpha
        op%nBeta = state%nBeta
      end associate
    end if
    quantumCharge = 0.0_8
    do q = 1, state%nQSpecies
      associate (op => state%opSpecies(base + q), qs => state%qSpecies(q))
        op%index = base + q
        op%symbol = qs%symbol
        op%kind = aim_species_kind(qs%speciesID)
        op%massMe = qs%massMe
        op%charge = qs%charge
        op%spin = qs%spin
        op%statistics = qs%statistics
        op%nParticles = qs%nParticles
        op%spinSector = "NOT_APPLICABLE"
        quantumCharge = quantumCharge + qs%charge*qs%nParticles
      end associate
    end do
    do k = 1, state%nRefCentres
      do q = 1, state%nQSpecies
        if (state%qSpecies(q)%speciesID == state%refSpecies(k)) then
          state%refSpecies(k) = base + q
          exit
        end if
      end do
    end do
    do q = 1, state%nQSpecies
      associate (op => state%opSpecies(base + q))
        op%nRefCenters = count(state%refSpecies(1:state%nRefCentres) == base + q)
        allocate (op%refCenters(max(1, op%nRefCenters)))
        op%refCenters = 0
        idRef = 0
        do k = 1, state%nRefCentres
          if (state%refSpecies(k) == base + q) then
            idRef = idRef + 1
            op%refCenters(idRef) = state%refCentre(k)
          end if
        end do
      end associate
    end do
    state%netCharge = fixedChargeSum + quantumCharge - state%nElectrons
    if (state%nQSpecies > 0) then
      state%nuclearTreatment = "NON_BORN_OPPENHEIMER"
    else
      state%nuclearTreatment = "CLAMPED"
    end if
  end subroutine aim_build_operator_table

  !> Energy ledger of an SCF state from the component records of lowdin.wfn.
  !> Operator species index of every host species (electronic species -> 1).
  subroutine aim_operator_index_map(state, nSp, opOf)
    implicit none
    type(AimExportState), intent(in) :: state
    integer, intent(in) :: nSp
    integer, intent(out) :: opOf(nSp)
    integer :: s, k, base
    character(30) :: nm

    base = merge(1, 0, state%hasElectrons)
    do s = 1, nSp
      nm = MolecularSystem_getNameOfSpecies(s)
      if (aim_is_electronic_name(nm)) then
        opOf(s) = 1
      else
        opOf(s) = 0
        do k = 1, state%nQSpecies
          if (state%qSpecies(k)%speciesID == s) opOf(s) = base + k
        end do
      end if
    end do
  end subroutine aim_operator_index_map

  !> Kinetic, fixed-charge attraction and remaining one-body energies of a species with the natural
  !! orbitals C (AO basis) and occupations occ, from the one-body matrices of lowdin.wfn.
  subroutine aim_one_body_energies(wfnUnit, speciesID, n, C, occ, out)
    implicit none
    integer, intent(in) :: wfnUnit, speciesID, n
    real(8), intent(in) :: C(n, n), occ(n)
    real(8), intent(out) :: out(3)
    character(50) :: args(2)
    type(Matrix) :: kin, att, hc
    real(8), allocatable :: dens(:, :)
    integer :: i

    args(2) = MolecularSystem_getNameOfSpecies(speciesID)
    allocate (dens(n, n))
    dens = 0.0_8
    do i = 1, n
      if (abs(occ(i)) > 0.0_8) dens = dens + occ(i)*spread(C(:, i), 2, n)*spread(C(:, i), 1, n)
    end do
    args(1) = "KINETIC"
    kin = Matrix_getFromFile(unit=wfnUnit, rows=int(n, 8), columns=int(n, 8), binary=.true., arguments=args)
    args(1) = "ATTRACTION"
    att = Matrix_getFromFile(unit=wfnUnit, rows=int(n, 8), columns=int(n, 8), binary=.true., arguments=args)
    args(1) = "HCORE"
    hc = Matrix_getFromFile(unit=wfnUnit, rows=int(n, 8), columns=int(n, 8), binary=.true., arguments=args)
    out(1) = sum(dens*kin%values)
    out(2) = sum(dens*att%values)
    out(3) = sum(dens*hc%values) - out(1) - out(2)
    call Matrix_destructor(kin)
    call Matrix_destructor(att)
    call Matrix_destructor(hc)
    deallocate (dens)
  end subroutine aim_one_body_energies

  !> Energy ledger of a GASSCF target root from the decomposition computed by the solver.
  subroutine aim_build_gas_ledger(state, nSp, haveTerms, vnn, termOne, termPair, termRes, root)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: nSp, root
    logical, intent(in) :: haveTerms
    real(8), intent(in) :: vnn
    real(8), intent(in), allocatable :: termOne(:, :, :), termPair(:, :, :), termRes(:)

    integer :: s, t, k, nOp, opOf(nSp)
    logical, allocatable :: isEl(:)
    real(8), allocatable :: nPart(:)
    character(31) :: tag

    call AimEnergyTerms_reset(state%ledger)
    if (.not. haveTerms) then
      state%ledger%status = "the GASSCF checkpoint has no root energy decomposition (written by an older build)"
      return
    end if
    if (abs(termRes(root)) > 1.0D-8*max(1.0_8, abs(state%totalEnergy))) then
      state%ledger%failed = .true.
      write (state%ledger%status, '(A,ES11.3,A)') "the solver's decomposition of the root energy leaves a residual of ", &
        termRes(root), " hartree"
      state%refused = .true.
      state%refusalReason = "the native energy terms do not add up to the total energy of the exported state: "// &
                            trim(state%ledger%status)
      return
    end if
    nOp = state%nOpSpecies
    allocate (isEl(nOp), nPart(nOp))
    do k = 1, nOp
      isEl(k) = trim(state%opSpecies(k)%kind) == "ELECTRON"
      nPart(k) = state%opSpecies(k)%nParticles
    end do
    call aim_operator_index_map(state, nSp, opOf)
    call AimEnergyTerms_add(state%ledger, "CLASSICAL_REPULSION", 0, 0, vnn)
    do s = 1, nSp
      if (opOf(s) == 0) cycle
      call AimEnergyTerms_add(state%ledger, "KINETIC", opOf(s), 0, termOne(s, 1, root))
      call AimEnergyTerms_add(state%ledger, "FIXED_ATTRACTION", opOf(s), 0, termOne(s, 2, root))
      call AimEnergyTerms_add(state%ledger, "EXTERNAL", opOf(s), 0, termOne(s, 3, root))
      call AimEnergyTerms_add(state%ledger, "PAIR", opOf(s), opOf(s), termPair(s, s, root))
      do t = s + 1, nSp
        if (opOf(t) == 0) cycle
        call AimEnergyTerms_add(state%ledger, "PAIR", opOf(s), opOf(t), termPair(s, t, root))
      end do
    end do
    write (tag, '("GASSCF_ROOT_",I0)') root
    call AimEnergyTerms_finish(state%ledger, state%totalEnergy, nOp, isEl, nPart, state%hasKineticModifier, tag)
    if (state%ledger%failed) then
      state%refused = .true.
      state%refusalReason = "the native energy terms do not add up to the total energy of the exported state: "// &
                            trim(state%ledger%status)
    end if
    deallocate (isEl, nPart)
  end subroutine aim_build_gas_ledger

  !> Energy ledger of a CI root 1: exact one-body energies from the CI natural orbitals; the two-body
  !! energy is the remainder of the CI total (it is named `two_electron` for an electron-only system and
  !! `two_body_remainder` otherwise, because the CI driver exports no pair RDMs).
  subroutine aim_build_ci_ledger(state, wfnUnit, nSp, oneBody)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: wfnUnit, nSp
    real(8), intent(in) :: oneBody(nSp, 3)

    integer :: s, k, nOp, opOf(nSp)
    logical, allocatable :: isEl(:)
    real(8), allocatable :: nPart(:)
    real(8) :: vnn, accounted

    call AimEnergyTerms_reset(state%ledger)
    nOp = state%nOpSpecies
    allocate (isEl(nOp), nPart(nOp))
    do k = 1, nOp
      isEl(k) = trim(state%opSpecies(k)%kind) == "ELECTRON"
      nPart(k) = state%opSpecies(k)%nParticles
    end do
    call aim_operator_index_map(state, nSp, opOf)
    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=vnn, arguments=["PUNTUALINTERACTIONENERGY"])
    call AimEnergyTerms_add(state%ledger, "CLASSICAL_REPULSION", 0, 0, vnn)
    accounted = vnn
    do s = 1, nSp
      if (opOf(s) == 0) cycle
      call AimEnergyTerms_add(state%ledger, "KINETIC", opOf(s), 0, oneBody(s, 1))
      call AimEnergyTerms_add(state%ledger, "FIXED_ATTRACTION", opOf(s), 0, oneBody(s, 2))
      call AimEnergyTerms_add(state%ledger, "EXTERNAL", opOf(s), 0, oneBody(s, 3))
      accounted = accounted + sum(oneBody(s, :))
    end do
    call AimEnergyTerms_add(state%ledger, "TWO_BODY_REMAINDER", 0, 0, state%totalEnergy - accounted)
    call AimEnergyTerms_finish(state%ledger, state%totalEnergy, nOp, isEl, nPart, state%hasKineticModifier, "CI_ROOT_1")
    if (state%ledger%failed) then
      state%refused = .true.
      state%refusalReason = "the native energy terms do not add up to the total energy of the exported state: "// &
                            trim(state%ledger%status)
    end if
    deallocate (isEl, nPart)
  end subroutine aim_build_ci_ledger

  subroutine aim_build_scf_ledger(state, wfnUnit, nSp)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: wfnUnit, nSp

    integer :: s, t, op, k, base, nOp
    integer, allocatable :: opOf(:)
    logical, allocatable :: isEl(:)
    real(8), allocatable :: nPart(:)
    real(8) :: puntual, cosmo3, totalWfn
    character(50) :: args(2)
    type(Vector) :: comp
    character(30) :: nm

    call AimEnergyTerms_reset(state%ledger)
    nOp = state%nOpSpecies
    base = merge(1, 0, state%hasElectrons)
    allocate (opOf(nSp), isEl(nOp), nPart(nOp))
    do k = 1, nOp
      isEl(k) = trim(state%opSpecies(k)%kind) == "ELECTRON"
      nPart(k) = state%opSpecies(k)%nParticles
    end do
    do s = 1, nSp
      nm = MolecularSystem_getNameOfSpecies(s)
      if (aim_is_electronic_name(nm)) then
        opOf(s) = 1
      else
        opOf(s) = 0
        do k = 1, state%nQSpecies
          if (state%qSpecies(k)%speciesID == s) opOf(s) = base + k
        end do
      end if
    end do

    do s = 1, nSp
      if (opOf(s) == 0) cycle
      nm = MolecularSystem_getNameOfSpecies(s)
      if (.not. aim_wfn_has_record(wfnUnit, "ENERGY-COMPONENTS", nm)) then
        state%ledger%status = "lowdin.wfn has no ENERGY-COMPONENTS record for "//trim(nm)// &
                              " (checkpoint written by a build without the energy components)"
        deallocate (opOf, isEl, nPart)
        return
      end if
    end do

    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=puntual, arguments=["PUNTUALINTERACTIONENERGY"])
    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=cosmo3, arguments=["COSMO3ENERGY"])
    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=totalWfn, arguments=["TOTALENERGY"])
    call AimEnergyTerms_add(state%ledger, "CLASSICAL_REPULSION", 0, 0, puntual)
    call AimEnergyTerms_add(state%ledger, "COSMO3", 0, 0, cosmo3)

    do s = 1, nSp
      if (opOf(s) == 0) cycle
      args(1) = "ENERGY-COMPONENTS"
      args(2) = MolecularSystem_getNameOfSpecies(s)
      call Vector_getFromFile(elementsNum=int(5 + 2*nSp, 8), unit=wfnUnit, binary=.true., arguments=args, output=comp)
      op = opOf(s)
      call AimEnergyTerms_add(state%ledger, "KINETIC", op, 0, comp%values(1))
      call AimEnergyTerms_add(state%ledger, "FIXED_ATTRACTION", op, 0, comp%values(2))
      call AimEnergyTerms_add(state%ledger, "EXTERNAL", op, 0, comp%values(3))
      call AimEnergyTerms_add(state%ledger, "EXCHANGE", op, 0, comp%values(4))
      call AimEnergyTerms_add(state%ledger, "COSMO", op, 0, comp%values(5))
      call AimEnergyTerms_add(state%ledger, "COULOMB", op, op, comp%values(5 + s))
      call AimEnergyTerms_add(state%ledger, "XC", op, op, comp%values(5 + nSp + s))
      do t = s + 1, nSp
        if (opOf(t) == 0) cycle
        call AimEnergyTerms_add(state%ledger, "COULOMB", op, opOf(t), comp%values(5 + t))
        call AimEnergyTerms_add(state%ledger, "XC", op, opOf(t), comp%values(5 + nSp + t))
      end do
      call Vector_destructor(comp)
    end do

    call AimEnergyTerms_finish(state%ledger, state%totalEnergy, nOp, isEl, nPart, state%hasKineticModifier, "SCF")
    if (state%ledger%failed) then
      state%refused = .true.
      state%refusalReason = "the native energy terms do not add up to the total energy of the exported state: "// &
                            trim(state%ledger%status)
    end if
    deallocate (opOf, isEl, nPart)
  end subroutine aim_build_scf_ledger

  !> Grow the RDM archive arrays of the state by the given numbers of entries.
  subroutine aim_archive_reserve(state, extraStates, extraRoots, extraRecords, extraCoverage)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer, intent(in) :: extraStates, extraRoots, extraRecords, extraCoverage
    type(AimRDMStateExport), allocatable :: gs(:)
    type(AimRDMBasisRootExport), allocatable :: gr(:)
    type(AimRDMRecordExport), allocatable :: gt(:)
    type(AimRDMCoverageExport), allocatable :: gc(:)
    integer :: i

    allocate (gs(state%rdmStateCount + extraStates))
    if (allocated(state%rdmStates)) then
      do i = 1, state%rdmStateCount
        gs(i) = state%rdmStates(i)
      end do
      deallocate (state%rdmStates)
    end if
    call move_alloc(gs, state%rdmStates)

    allocate (gr(state%rdmBasisRootCount + extraRoots))
    if (allocated(state%rdmBasisRoots)) then
      do i = 1, state%rdmBasisRootCount
        gr(i) = state%rdmBasisRoots(i)
      end do
      deallocate (state%rdmBasisRoots)
    end if
    call move_alloc(gr, state%rdmBasisRoots)

    allocate (gt(state%rdmRecordCount + extraRecords))
    if (allocated(state%rdmRecords)) then
      do i = 1, state%rdmRecordCount
        gt(i) = state%rdmRecords(i)
      end do
      deallocate (state%rdmRecords)
    end if
    call move_alloc(gt, state%rdmRecords)

    allocate (gc(state%rdmCoverageCount + extraCoverage))
    if (allocated(state%rdmCoverage)) then
      do i = 1, state%rdmCoverageCount
        gc(i) = state%rdmCoverage(i)
      end do
      deallocate (state%rdmCoverage)
    end if
    call move_alloc(gc, state%rdmCoverage)
  end subroutine aim_archive_reserve

  subroutine aim_archive_add_root(state, basisID, nFunctions)
    implicit none
    type(AimExportState), intent(inout) :: state
    character(*), intent(in) :: basisID
    integer(8), intent(in) :: nFunctions
    state%rdmBasisRootCount = state%rdmBasisRootCount + 1
    state%rdmBasisRoots(state%rdmBasisRootCount)%basisID = basisID
    state%rdmBasisRoots(state%rdmBasisRootCount)%nFunctions = nFunctions
  end subroutine aim_archive_add_root

  subroutine aim_archive_add_coverage(state, stateID, rank, legs, kind, status, reason)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer(8), intent(in) :: stateID
    integer, intent(in) :: rank
    character(*), intent(in) :: legs(:)
    character(*), intent(in) :: kind, status, reason
    integer :: i
    state%rdmCoverageCount = state%rdmCoverageCount + 1
    associate (c => state%rdmCoverage(state%rdmCoverageCount))
      c%stateID = stateID
      c%rank = rank
      c%speciesCount = rank
      do i = 1, rank
        c%speciesLeg(i) = legs(i)
      end do
      c%densityKind = kind
      c%status = status
      c%reason = reason
    end associate
  end subroutine aim_archive_add_coverage

  !> Append a canonical rank-1 or rank-2 tensor record. values are in the canonical axis order
  !! (rank 2: [first particle, second particle, first particle, second particle]); the trace is
  !! computed here and must equal expectedTrace, otherwise nothing is added and ok is false.
  subroutine aim_archive_add_record(state, stateID, rank, legs, basisIDs, dims, spinLabels, kind, scope, &
                                    label, values, expectedTrace, sourceConvention, sourcePermutation, ok, why)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer(8), intent(in) :: stateID
    integer, intent(in) :: rank
    character(*), intent(in) :: legs(:), basisIDs(:), spinLabels(:)
    integer(8), intent(in) :: dims(:)
    character(*), intent(in) :: kind, scope, label, sourceConvention
    real(8), intent(in) :: values(:), expectedTrace
    integer(8), intent(in) :: sourcePermutation(4)
    logical, intent(out) :: ok
    character(*), intent(out) :: why

    integer :: i, p, r
    integer(8) :: n1, n2, nTotal
    real(8) :: tr

    ok = .false.
    why = ""
    nTotal = 1_8
    do i = 1, rank
      nTotal = nTotal*dims(i)*dims(i)
    end do
    if (size(values, kind=8) /= nTotal) then
      why = "internal error: tensor extent does not match its axes"
      return
    end if
    tr = 0.0_8
    n1 = dims(1)
    if (rank == 1) then
      do p = 1, int(n1)
        tr = tr + values(int((p - 1_8)*n1 + p))
      end do
    else
      n2 = dims(2)
      do p = 1, int(n1)
        do r = 1, int(n2)
          tr = tr + values(int((((p - 1_8)*n2 + (r - 1_8))*n1 + (p - 1_8))*n2 + r))
        end do
      end do
    end if
    if (abs(tr - expectedTrace) > 1.0D-8*max(1.0_8, abs(expectedTrace))) then
      write (why, '(A,ES14.6,A,ES14.6)') "trace check failed: tensor trace ", tr, " expected ", expectedTrace
      return
    end if

    state%rdmRecordCount = state%rdmRecordCount + 1
    associate (rec => state%rdmRecords(state%rdmRecordCount))
      rec%recordID = int(state%rdmRecordCount - 1, 8)
      rec%braStateID = stateID
      rec%ketStateID = stateID
      rec%rank = rank
      rec%nAxes = 2*rank
      do i = 1, rank
        rec%speciesAxis(i) = legs(i)
        rec%speciesAxis(rank + i) = legs(i)
        rec%basisAxis(i) = basisIDs(i)
        rec%basisAxis(rank + i) = basisIDs(i)
        rec%spinAxis(i) = spinLabels(i)
        rec%spinAxis(rank + i) = spinLabels(i)
        rec%dimensions(i) = dims(i)
        rec%dimensions(rank + i) = dims(i)
      end do
      rec%valueCount = nTotal
      rec%densityKind = kind
      rec%basisScope = scope
      rec%label = label
      rec%traceReal = tr
      rec%expectedTraceReal = expectedTrace
      rec%hasTrace = 1
      rec%hasExpectedTrace = 1
      rec%traceVerified = 1
      if (len_trim(sourceConvention) > 0) then
        rec%sourceIndexConvention = sourceConvention
        rec%sourceAxisPermutation = sourcePermutation
      end if
      allocate (rec%realValues(nTotal))
      rec%realValues = values
    end associate
    ok = .true.
  end subroutine aim_archive_add_record

  !> Species-labelled RDM archive of the exported state, for every method (proposed AIM-MC-EXPORT-1).
  !! Axes are the species `E-` (all electrons, spin-summed) and each quantum species; every tensor is
  !! expressed in the natural-orbital basis exported in the same file. Each sector gets a coverage
  !! record with a stated class; rank 3 and transition/response sectors are UNAVAILABLE with a reason.
  subroutine aim_build_species_archive(state, hasGasscf, hasCI, gasStateID, scfConverged, scfKnown)
    implicit none
    type(AimExportState), intent(inout) :: state
    logical, intent(in) :: hasGasscf, hasCI, scfKnown, scfConverged
    integer(8), intent(in) :: gasStateID

    integer(8), parameter :: productCap = 4194304_8
    integer :: nQ, nSpec, q, r, k, p, a, b, c, d, nStatesAdd, nRecMax, nCovMax, nTriples, maxRank
    integer(8) :: sid, m8, nq8, nr8
    integer(8) :: dims(2), perm(4)
    character(64) :: eLeg
    character(128) :: eBasis, qBasis(state%nQSpecies)
    character(64) :: kind, kindMixed
    character(32) :: stat1, scope1
    character(192) :: why
    character(64) :: legs(3)
    character(128) :: bases(2)
    character(32) :: spins(2)
    real(8), allocatable :: vals(:)
    real(8) :: nE, nQp, occP, occR
    integer :: m
    logical :: ok, determinantOK
    character(256) :: note

    nQ = state%nQSpecies
    nSpec = nQ + merge(1, 0, state%hasElectrons)
    m = state%nEMO
    eLeg = "E-"
    eBasis = "openLOWDIN:electronic:natural_orbitals"
    maxRank = 3
    perm = [0_8, 2_8, 1_8, 3_8]

    if (hasGasscf) then
      kind = "ROOT_NATURAL_ORBITALS"
    else if (hasCI) then
      kind = "CI_UNRELAXED"
    else if (trim(CONTROL_instance%METHOD) == "RKS" .or. trim(CONTROL_instance%METHOD) == "UKS") then
      kind = "KS_DETERMINANT"
    else
      kind = "HF_DETERMINANT"
    end if
    kindMixed = "PRODUCT_ANSATZ"
    if (hasGasscf .or. hasCI) kindMixed = kind
    stat1 = merge("APPROXIMATE", "AVAILABLE  ", trim(kind) == "KS_DETERMINANT")
    scope1 = merge("full_determinant", "full_basis      ", trim(kind) == "HF_DETERMINANT" .or. trim(kind) == "KS_DETERMINANT")

    nTriples = 1
    if (nSpec <= 6) nTriples = (nSpec + 2)*(nSpec + 1)*nSpec/6
    nRecMax = 3 + 3*nQ + nQ*(nQ - 1)/2 + 2
    nCovMax = 2 + nSpec + 1 + nQ + nQ + nQ*(nQ - 1)/2 + nTriples + 2
    nStatesAdd = merge(0, 1, hasGasscf)

    call aim_archive_reserve(state, nStatesAdd, 1 + nQ, nRecMax, nCovMax)

    !! the catalog state of an SCF or CI export; GASSCF reuses its selected root
    if (.not. hasGasscf) then
      state%rdmStateCount = state%rdmStateCount + 1
      sid = int(state%rdmStateCount - 1, 8)
      associate (st => state%rdmStates(state%rdmStateCount))
        st%stateID = sid
        st%hasNativeRoot = 0
        st%nativeRoot = -1_8
        st%rootResolved = 0
        st%hasEnsembleID = 0
        st%hasEnsembleMember = 0
        st%hasEnsembleWeight = 0
        st%hasEnergy = 1
        st%energy = state%totalEnergy
        st%solved = 1
        st%selected = 1
        st%method = state%model
        st%symmetry = "UNRESOLVED"
        st%ensembleLabel = ""
        if (hasCI) then
          st%converged = 0
          st%label = "Selected CI root 1"
          st%dataStatus = "Selected CI root 1; natural-orbital 1-RDMs; pair density not exported by the CI driver."
        else if (trim(kind) == "KS_DETERMINANT") then
          st%converged = merge(1, 0, scfKnown .and. scfConverged)
          st%label = "Selected KS determinant"
          st%dataStatus = "Selected KS determinant (model state): density is model-derived, pair density unavailable."
        else
          st%converged = merge(1, 0, scfKnown .and. scfConverged)
          st%label = "Selected HF determinant"
          if (.not. scfKnown) then
            st%dataStatus = "Selected SCF determinant; the SCF convergence flag is not recorded."
          else if (scfConverged) then
            st%dataStatus = "Selected SCF determinant; no CI root or ensemble; native SCF convergence criterion met."
          else
            st%dataStatus = "Selected SCF determinant; no CI root or ensemble; SCF stopped at the iteration limit."
          end if
        end if
        if (state%hasElectrons .and. state%nAlpha == state%nBeta .and. &
            trim(state%orbitalSetKind) == "RESTRICTED_NATURAL_ORBITALS") then
          st%hasMultiplicity = 1
          st%multiplicity = max(1, state%multiplicity)
          st%spinSector = "RESTRICTED_CLOSED_SHELL"
        else
          st%hasSpinProjection = 1
          st%spinProjection = 0.5_8*real(state%nAlpha - state%nBeta, 8)
          st%spinSector = "FIXED_M_S_ALPHA_BETA"
        end if
      end associate
    else
      sid = gasStateID
    end if

    !! basis roots: the exported natural-orbital bases
    if (state%hasElectrons) call aim_archive_add_root(state, eBasis, int(m, 8))
    do q = 1, nQ
      qBasis(q) = "openLOWDIN:species:"//trim(state%qSpecies(q)%symbol)//":natural_orbitals"
      call aim_archive_add_root(state, qBasis(q), int(state%qSpecies(q)%nOrb, 8))
    end do

    !! ---- rank 1 -------------------------------------------------------------------------
    if (state%hasElectrons) then
      allocate (vals(int(m, 8)*m))
      vals = 0.0_8
      do p = 1, m
        vals((p - 1)*m + p) = state%eMOOcc(p)
      end do
      legs(1) = eLeg
      bases(1) = eBasis
      spins(1) = "SPIN_SUM"
      call aim_archive_add_record(state, sid, 1, legs(1:1), bases(1:1), [int(m, 8)], spins(1:1), kind, &
                                  scope1, "Electronic 1-RDM in the exported natural orbitals", vals, &
                                  state%nElectrons, "", perm, ok, why)
      if (ok) then
        call aim_archive_add_coverage(state, sid, 1, legs(1:1), kind, trim(stat1), &
          "Natural-orbital 1-RDM of all electrons, spin-summed; the occupations are the WFX occupations.")
      else
        call aim_archive_add_coverage(state, sid, 1, legs(1:1), kind, "NOT_EXPORTED", why)
      end if
      deallocate (vals)
    end if
    do q = 1, nQ
      associate (qs => state%qSpecies(q))
        allocate (vals(int(qs%nOrb, 8)*qs%nOrb))
        vals = 0.0_8
        do p = 1, qs%nOrb
          vals((p - 1)*qs%nOrb + p) = qs%moOcc(p)
        end do
        legs(1) = qs%symbol
        bases(1) = qBasis(q)
        spins(1) = "NOT_APPLICABLE"
        call aim_archive_add_record(state, sid, 1, legs(1:1), bases(1:1), [int(qs%nOrb, 8)], spins(1:1), kind, &
                                    scope1, "Quantum-species 1-RDM in the exported natural orbitals", vals, &
                                    qs%nParticles, "", perm, ok, why)
        if (ok) then
          call aim_archive_add_coverage(state, sid, 1, legs(1:1), kind, trim(stat1), &
            "Natural-orbital 1-RDM of this quantum species; the occupations are the species occupations.")
        else
          call aim_archive_add_coverage(state, sid, 1, legs(1:1), kind, "NOT_EXPORTED", why)
        end if
        deallocate (vals)
      end associate
    end do

    !! ---- rank 2, same species --------------------------------------------------------------
    if (state%hasElectrons) then
      legs(1) = eLeg
      if (state%nElectrons < 1.5_8) then
        call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "NOT_APPLICABLE", &
                                      "Fewer than two electrons: the pair density is identically zero.")
      else if (state%hasActiveERDM .and. state%nEActive == m) then
        allocate (vals(int(m, 8)**4))
        call aim_chemist_to_canonical(state%eActiveRDM2, m, vals)
        legs(2) = eLeg
        bases(1) = eBasis
        bases(2) = eBasis
        spins(1) = "SPIN_SUM"
        spins(2) = "SPIN_SUM"
        if (hasGasscf) then
          note = "Spin-summed electron pair density of the root from its closed core and active space "// &
                 "(no core-active correlation); exact."
        else
          note = "Pair density of the single-determinant model state, spin-summed; exact for that state only."
        end if
        call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [int(m, 8), int(m, 8)], spins(1:2), kind, &
                                    scope1, "Electronic 2-RDM in the exported natural orbitals", vals, &
                                    state%nElectrons*(state%nElectrons - 1.0_8), &
                                    "openlowdin.rdm2.pqrs.v1", perm, ok, why)
        if (ok) then
          call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "AVAILABLE", trim(note))
        else
          call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "NOT_EXPORTED", why)
        end if
        deallocate (vals)
      else
        if (len_trim(state%pairReason) > 0) then
          call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "UNAVAILABLE", trim(state%pairReason))
        else if (hasCI) then
          call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "UNAVAILABLE", &
                                        "The CI driver exports no pair RDMs; the pair density was not computed.")
        else if (trim(kind) == "KS_DETERMINANT") then
          call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "UNAVAILABLE", &
                                        "A KS determinant has no physical pair density; none is exported.")
        else
          call aim_archive_add_coverage(state, sid, 2, [eLeg, eLeg], kind, "UNAVAILABLE", &
                                        "The electronic pair density could not be built for this state.")
        end if
      end if
    end if
    do q = 1, nQ
      associate (qs => state%qSpecies(q))
        legs(1) = qs%symbol
        determinantOK = .not. (hasGasscf .or. hasCI .or. trim(kind) == "KS_DETERMINANT") .and. &
                        qs%nParticles > 1.5_8 .and. trim(qs%statistics) == "FERMION"
        if (determinantOK) then
          do p = 1, qs%nOrb
            if (abs(qs%moOcc(p)) > 1.0D-6 .and. abs(qs%moOcc(p) - 1.0_8) > 1.0D-6) determinantOK = .false.
          end do
        end if
        if (qs%nParticles < 1.5_8) then
          call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "NOT_APPLICABLE", &
                                        "Fewer than two particles in this species: the pair density is identically zero.")
        else if (determinantOK) then
          allocate (vals(int(qs%nOrb, 8)**4))
          vals = 0.0_8
          k = qs%nOrb
          do p = 1, k
            do r = 1, k
              do a = 1, k
                do b = 1, k
                  !! canonical [p,r,q,s] = occ_p occ_r (delta_pq delta_rs - delta_ps delta_rq)
                  occP = qs%moOcc(p)
                  occR = qs%moOcc(r)
                  c = 0
                  if (p == a .and. r == b) c = c + 1
                  if (p == b .and. r == a) c = c - 1
                  vals((((p - 1)*k + (r - 1))*k + (a - 1))*k + b) = occP*occR*real(c, 8)
                end do
              end do
            end do
          end do
          legs(2) = qs%symbol
          bases(1) = qBasis(q)
          bases(2) = qBasis(q)
          spins(1) = "NOT_APPLICABLE"
          spins(2) = "NOT_APPLICABLE"
          call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [int(k, 8), int(k, 8)], spins(1:2), kind, &
                                      scope1, "Same-species 2-RDM of a quantum species (determinant)", vals, &
                                      qs%nParticles*(qs%nParticles - 1.0_8), "", perm, ok, why)
          if (ok) then
            call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "AVAILABLE", &
              "Pair density of the single-determinant model state of this fermion species; exact for that state only.")
          else
            call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "NOT_EXPORTED", why)
          end if
          deallocate (vals)
        else if (hasGasscf .and. qs%hasRdm2Same) then
          legs(2) = qs%symbol
          bases(1) = qBasis(q)
          bases(2) = qBasis(q)
          spins(1) = "NOT_APPLICABLE"
          spins(2) = "NOT_APPLICABLE"
          call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [int(qs%nOrb, 8), int(qs%nOrb, 8)], &
                                      spins(1:2), kind, scope1, "Same-species 2-RDM of a quantum species (root)", &
                                      qs%rdm2Same, qs%nParticles*(qs%nParticles - 1.0_8), "", perm, ok, why)
          if (ok) then
            call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "AVAILABLE", &
              "Root pair density of this species reconstructed from its closed core and active space; exact.")
          else
            call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "NOT_EXPORTED", why)
          end if
        else if (trim(qs%statistics) /= "FERMION" .and. .not. (hasGasscf .or. hasCI)) then
          call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "NOT_EXPORTED", &
                                        "Boson species: the mean-field pair density is not exported.")
        else
          call aim_archive_add_coverage(state, sid, 2, [legs(1), legs(1)], kind, "UNAVAILABLE", &
                                        "The same-species pair density of this quantum species is not exported for this method.")
        end if
      end associate
    end do

    !! ---- rank 2, mixed species ---------------------------------------------------------------
    do q = 1, nQ
      associate (qs => state%qSpecies(q))
        if (.not. state%hasElectrons) exit
        m8 = int(m, 8)
        nq8 = int(qs%nOrb, 8)
        if (hasGasscf .and. qs%hasEA2RDM .and. allocated(qs%gammaEA) .and. qs%eaNEOrb == m) then
          allocate (vals(m8*nq8*m8*nq8))
          !! legacy layout gammaEA[(p,a),(q,b)] is already the canonical [p,a,q,b]
          vals = qs%gammaEA
          legs(1) = eLeg
          legs(2) = qs%symbol
          bases(1) = eBasis
          bases(2) = qBasis(q)
          spins(1) = "SPIN_SUM"
          spins(2) = "NOT_APPLICABLE"
          call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [m8, nq8], spins(1:2), kind, &
                                      scope1, "Electron-quantum-species 2-RDM of the root", vals, &
                                      state%nElectrons*qs%nParticles, "", perm, ok, why)
          if (ok) then
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kind, "AVAILABLE", &
              "Root pair density reconstructed from the closed core and active space of both species; exact.")
          else
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kind, "NOT_EXPORTED", why)
          end if
          deallocate (vals)
        else if (hasGasscf .or. hasCI .or. trim(kind) == "KS_DETERMINANT") then
          legs(1) = eLeg
          legs(2) = qs%symbol
          call aim_archive_add_coverage(state, sid, 2, legs(1:2), kind, "UNAVAILABLE", &
            "The electron-quantum-species pair density is not exported for this method and state.")
        else if (m8*nq8*m8*nq8 > productCap) then
          legs(1) = eLeg
          legs(2) = qs%symbol
          call aim_archive_add_coverage(state, sid, 2, legs(1:2), kindMixed, "NOT_EXPORTED", &
            "Product of the species 1-RDMs by construction of the NEO-HF ansatz; too large to store (over 4194304 values).")
        else
          allocate (vals(m8*nq8*m8*nq8))
          vals = 0.0_8
          do p = 1, m
            do a = 1, qs%nOrb
              vals((((p - 1)*qs%nOrb + (a - 1))*m + (p - 1))*qs%nOrb + a) = state%eMOOcc(p)*qs%moOcc(a)
            end do
          end do
          legs(1) = eLeg
          legs(2) = qs%symbol
          bases(1) = eBasis
          bases(2) = qBasis(q)
          spins(1) = "SPIN_SUM"
          spins(2) = "NOT_APPLICABLE"
          call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [m8, nq8], spins(1:2), kindMixed, &
                                      "product_ansatz", "Electron-quantum-species 2-RDM, product ansatz", vals, &
                                      state%nElectrons*qs%nParticles, "", perm, ok, why)
          if (ok) then
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kindMixed, "APPROXIMATE", &
              "Product of the species 1-RDMs: the exact pair density of the NEO-HF product state, a model, not correlation.")
          else
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kindMixed, "NOT_EXPORTED", why)
          end if
          deallocate (vals)
        end if
      end associate
    end do
    do q = 1, nQ
      do r = q + 1, nQ
        legs(1) = state%qSpecies(q)%symbol
        legs(2) = state%qSpecies(r)%symbol
        nq8 = int(state%qSpecies(q)%nOrb, 8)
        nr8 = int(state%qSpecies(r)%nOrb, 8)
        if (hasGasscf .and. aim_find_pair_tensor(state, q, r) > 0) then
          k = aim_find_pair_tensor(state, q, r)
          bases(1) = qBasis(q)
          bases(2) = qBasis(r)
          spins(1) = "NOT_APPLICABLE"
          spins(2) = "NOT_APPLICABLE"
          call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [nq8, nr8], spins(1:2), kind, scope1, &
                                      "Quantum-species pair 2-RDM of the root", state%qqPairs(k)%values, &
                                      state%qSpecies(q)%nParticles*state%qSpecies(r)%nParticles, "", perm, ok, why)
          if (ok) then
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kind, "AVAILABLE", &
              "Root pair density reconstructed from the closed core and active space of both species; exact.")
          else
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kind, "NOT_EXPORTED", why)
          end if
        else if (hasGasscf .or. hasCI .or. trim(kind) == "KS_DETERMINANT") then
          call aim_archive_add_coverage(state, sid, 2, legs(1:2), kind, "UNAVAILABLE", &
            "The pair density between these quantum species is not exported for this method and state.")
        else if (nq8*nr8*nq8*nr8 > productCap) then
          call aim_archive_add_coverage(state, sid, 2, legs(1:2), kindMixed, "NOT_EXPORTED", &
            "Product of the species 1-RDMs by construction of the NEO-HF ansatz; too large to store (over 4194304 values).")
        else
          allocate (vals(nq8*nr8*nq8*nr8))
          vals = 0.0_8
          do a = 1, state%qSpecies(q)%nOrb
            do b = 1, state%qSpecies(r)%nOrb
              vals((((a - 1)*state%qSpecies(r)%nOrb + (b - 1))*state%qSpecies(q)%nOrb + (a - 1))* &
                   state%qSpecies(r)%nOrb + b) = state%qSpecies(q)%moOcc(a)*state%qSpecies(r)%moOcc(b)
            end do
          end do
          bases(1) = qBasis(q)
          bases(2) = qBasis(r)
          spins(1) = "NOT_APPLICABLE"
          spins(2) = "NOT_APPLICABLE"
          call aim_archive_add_record(state, sid, 2, legs(1:2), bases(1:2), [nq8, nr8], spins(1:2), kindMixed, &
                                      "product_ansatz", "Quantum-species pair 2-RDM, product ansatz", vals, &
                                      state%qSpecies(q)%nParticles*state%qSpecies(r)%nParticles, "", perm, ok, why)
          if (ok) then
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kindMixed, "APPROXIMATE", &
              "Product of the species 1-RDMs: the exact pair density of the NEO-HF product state, a model, not correlation.")
          else
            call aim_archive_add_coverage(state, sid, 2, legs(1:2), kindMixed, "NOT_EXPORTED", why)
          end if
          deallocate (vals)
        end if
      end do
    end do

    !! ---- rank 3 and transition/response: unavailable with a reason ---------------------------
    call aim_rank3_coverage(state, sid, kind, nSpec, nQ)
    if (state%hasElectrons) then
      legs(1) = eLeg
    else
      legs(1) = state%qSpecies(1)%symbol
    end if
    call aim_archive_add_coverage(state, sid, 1, legs(1:1), "TRANSITION_RESPONSE", "UNAVAILABLE", &
      "No transition density or response RDM was computed for this state.")
  end subroutine aim_build_species_archive

  integer function aim_find_pair_tensor(state, a, b) result(k)
    implicit none
    type(AimExportState), intent(in) :: state
    integer, intent(in) :: a, b
    integer :: i
    k = 0
    do i = 1, state%nQQPairs
      if (state%qqPairs(i)%speciesA == a .and. state%qqPairs(i)%speciesB == b) then
        k = i
        return
      end if
    end do
  end function aim_find_pair_tensor

  !> Rank-3 coverage: one UNAVAILABLE record per unordered species triple (wildcard legs beyond 6 species).
  subroutine aim_rank3_coverage(state, sid, kind, nSpec, nQ)
    implicit none
    type(AimExportState), intent(inout) :: state
    integer(8), intent(in) :: sid
    character(*), intent(in) :: kind
    integer, intent(in) :: nSpec, nQ
    integer :: i, j, k, base
    character(64) :: names(max(1, nSpec)), legs(3)
    character(*), parameter :: reason = &
      "A joint rank-3 tensor is not exported; it is never inferred from lower-rank RDMs."

    base = merge(1, 0, state%hasElectrons)
    if (base == 1) names(1) = "E-"
    do i = 1, nQ
      names(base + i) = state%qSpecies(i)%symbol
    end do
    if (nSpec > 6 .or. nSpec < 1) then
      legs = "ALL_SPECIES"
      call aim_archive_add_coverage(state, sid, 3, legs, "JOINT_RDM", "UNAVAILABLE", reason)
      return
    end if
    do i = 1, nSpec
      do j = i, nSpec
        do k = j, nSpec
          legs(1) = names(i)
          legs(2) = names(j)
          legs(3) = names(k)
          call aim_archive_add_coverage(state, sid, 3, legs, "JOINT_RDM", "UNAVAILABLE", reason)
        end do
      end do
    end do
  end subroutine aim_rank3_coverage

  !> Chemist-order P2[p,q,r,s] = <a+_p a+_r a_s a_q> (row-major, p slowest) to canonical axes [p,r,q,s].
  subroutine aim_chemist_to_canonical(chem, n, canon)
    implicit none
    real(8), intent(in) :: chem(:)
    integer, intent(in) :: n
    real(8), intent(out) :: canon(:)
    integer :: p, q, r, s
    integer(8) :: ci
    ci = 0_8
    do p = 1, n
      do r = 1, n
        do q = 1, n
          do s = 1, n
            ci = ci + 1_8
            canon(ci) = chem((((int(p - 1, 8)*n + (q - 1))*n + (r - 1))*n) + s)
          end do
        end do
      end do
    end do
  end subroutine aim_chemist_to_canonical

  !> Say, loudly and once per run, that the export was refused and why; the finished calculation is
  !! not affected. A receipt `<prefix>.aim-refusal.txt` is written in the export directory.
  subroutine AimStateBuilder_reportRefusal(state, directory, basePrefix)
    implicit none
    type(AimExportState), intent(in) :: state
    character(*), intent(in) :: directory, basePrefix
    integer :: unitNo, stat
    character(768) :: path
    character(*), parameter :: bar = " ################################################################################"

    if (aim_refusalReported) return
    aim_refusalReported = .true.
    write (*, "(A)") ""
    write (*, "(A)") bar
    write (*, "(A)") " AIM EXPORT REFUSED (openLOWDIN, layout AIM-MC-EXPORT-1)"
    write (*, "(A)") "   input : "//trim(CONTROL_instance%INPUT_FILE)
    write (*, "(A)") "   method: "//trim(CONTROL_instance%METHOD)
    write (*, "(A)") "   reason: "//trim(state%refusalReason)
    write (*, "(A)") "   No AIM file was written. The calculation itself finished normally."
    write (*, "(A)") bar
    write (0, "(A)") "AIM EXPORT REFUSED: "//trim(state%refusalReason)
    path = trim(directory)//"/"//trim(basePrefix)//".aim-refusal.txt"
    open (newunit=unitNo, file=trim(path), status="replace", action="write", iostat=stat)
    if (stat == 0) then
      write (unitNo, "(A)") "AIM EXPORT REFUSED"
      write (unitNo, "(A)") "layout=AIM-MC-EXPORT-1 openLOWDIN proposed"
      write (unitNo, "(A)") "input="//trim(CONTROL_instance%INPUT_FILE)
      write (unitNo, "(A)") "method="//trim(CONTROL_instance%METHOD)
      write (unitNo, "(A)") "reason="//trim(state%refusalReason)
      close (unitNo)
    end if
  end subroutine AimStateBuilder_reportRefusal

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
        if (allocated(state%qSpecies(i)%rdm2Same)) deallocate (state%qSpecies(i)%rdm2Same)
      end do
      deallocate (state%qSpecies)
    end if
    if (allocated(state%qqPairs)) then
      do i = 1, size(state%qqPairs)
        if (allocated(state%qqPairs(i)%values)) deallocate (state%qqPairs(i)%values)
      end do
      deallocate (state%qqPairs)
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
