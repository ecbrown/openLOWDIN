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
!! @brief Multi-component Any-Particle Molecular Orbital State-Averaged
!!        Generalized Active Space SCF (APMO-SA-GASSCF) solver.
!!
!! Supports N_GAS = 1..8 subspaces per quantum species (electrons,
!! protons/deuterons/tritons, positrons, muons), arbitrary state-averaged
!! multi-root CI weights, non-redundant orbital rotations (including
!! inter-GAS active-active rotations), intra-species 1-RDMs and 2-RDMs
!! Gamma^{ss}, and inter-species active pair 2-RDMs Gamma^{st} / Gamma^{e alpha}.
!!
module GASSCF_
  use CONTROL_
  use Exception_
  use Matrix_
  use Vector_
  use MolecularSystem_
  use InputCI_
  use InputGAS_
  use IndexMap_, only: IndexMap_tensorR4ToVectorB
  use ReadTransformedIntegrals_
  use String_
  use omp_lib
  implicit none

  !! The LP64 DSYEV workspace uses 3*nConf - 1 default integers.
  integer, parameter, private :: GAS_MAX_CONFIGURATIONS = huge(0)/3

  integer, parameter, private :: GAS_BFGS_HISTORY = 8
  type, private :: GASOrbitalHistory
    real(8), allocatable :: gradient(:), step(:), steps(:, :), differences(:, :)
    real(8) :: rho(GAS_BFGS_HISTORY)
    integer :: count = 0
  end type GASOrbitalHistory

  type, private :: GASSpeciesData
    integer :: speciesID = 0
    character(30) :: name = ""
    character(30) :: symbol = ""
    character(10) :: statistics = "FERMION"
    logical :: isBoson = .false.
    real(8) :: charge = 0.0_8
    integer :: nOrb = 0
    integer :: nOcc = 0
    integer :: nCore = 0
    integer :: nAct = 0
    integer :: nActPart = 0
    integer :: nVirt = 0
    integer :: nGAS = 1
    integer :: gasOrb(GASSCF_MAX_SPACES) = 0
    integer :: minOcc(GASSCF_MAX_SPACES) = 0
    integer :: maxOcc(GASSCF_MAX_SPACES) = 0
    integer, allocatable :: subspaceID(:)      !! (nOrb): 0=core, 1..nGAS=GAS, nGAS+1=virt
    integer :: nStrings = 0
    integer, allocatable :: stringsOcc(:, :)   !! (nAct, nStrings): integer occ 0/1 or boson occ
    real(8), allocatable :: hAO(:, :)
    real(8), allocatable :: hMO(:, :)
    real(8), allocatable :: C0(:, :)
    real(8), allocatable :: C(:, :)
    real(8), allocatable :: U(:, :)
    real(8), allocatable :: heffAct(:, :)
    real(8), allocatable :: rdm1SA(:, :)
    real(8), allocatable :: rdm1State(:, :, :)
    real(8), allocatable :: rdm2Act(:, :, :, :) !! state-averaged active-only 2-RDM
    real(8), allocatable :: rdm2ActR1(:, :, :, :) !! target-root active-only 2-RDM
    real(8), allocatable :: rdm2ActState(:, :, :, :, :) !! root-specific active-only 2-RDM
    real(8), allocatable :: fockGen(:, :)
    real(8), allocatable :: gradOrb(:, :)
    real(8), allocatable :: g4(:, :, :, :)     !! (nOrb, nOrb, nOrb, nOrb)
  end type GASSpeciesData

  type, private :: GASInterData
    real(8), allocatable :: g4(:, :, :, :)       !! (nOrb_s, nOrb_s, nOrb_t, nOrb_t)
    real(8), allocatable :: rdm2ActSA(:, :, :, :) !! (nAct_s, nAct_s, nAct_t, nAct_t)
    real(8), allocatable :: rdm2ActR1(:, :, :, :) !! root-1 / target state pair 2-RDM
    real(8), allocatable :: rdm2ActState(:, :, :, :, :) !! root-specific active-only pair 2-RDM
  end type GASInterData

  public :: GASSCF_main

  private

contains

  !!---------------------------------------------------------------------------
  !! Entry point: APMO-SA-GASSCF macro/micro driver
  !!---------------------------------------------------------------------------
  subroutine GASSCF_main(nSpeciesInGAS)
    implicit none
    integer, intent(in) :: nSpeciesInGAS

    integer :: nSp, nRoots, maxIter, iter, s, t, i, j, k, p, q, u, nConf
    integer :: targetRoot, info
    real(8) :: vnn, eCore, eSA, eSAPrev, dE, maxGrad, levelShift
    real(8) :: eTol, gTol, virial, totalKinetic, totalPotential
    type(GASSpeciesData), allocatable :: sp(:)
    type(GASInterData), allocatable :: inter(:, :)
    real(8), allocatable :: weights(:), evals(:), Hmat(:, :), ciVecs(:, :)
    real(8), allocatable :: work(:)
    real(8), allocatable :: termOne(:, :, :), termPair(:, :, :), termResidual(:)
    type(GASOrbitalHistory) :: history
    real(8) :: predicted
    logical :: accepted, restoreAccepted
    integer, allocatable :: prodIdx(:, :)
    logical :: converged

    nSp = MolecularSystem_getNumberOfQuantumSpecies()
    if (nSp < 1) call Exception_stopError("No quantum species in MolecularSystem", "GASSCF_main")

    call InputGAS_constructor()
    call InputGAS_load(nSpeciesInGAS)

    nRoots = max(1, max(CONTROL_instance%GASSCF_NUMBER_OF_ROOTS, CONTROL_instance%NUMBER_OF_CI_STATES))
    targetRoot = max(1, min(nRoots, CONTROL_instance%GASSCF_TARGET_STATE))
    maxIter = max(1, CONTROL_instance%GASSCF_MAX_ITERATIONS)
    eTol = CONTROL_instance%GASSCF_ENERGY_TOLERANCE
    gTol = CONTROL_instance%GASSCF_GRADIENT_TOLERANCE
    levelShift = max(0.0_8, CONTROL_instance%GASSCF_LEVEL_SHIFT)

    allocate (sp(nSp))
    allocate (inter(nSp, nSp))

    call gasscf_load_reference(nSp, sp, inter, vnn)
    call gasscf_setup_subspaces(nSp, sp)

    write (*, *) ""
    write (*, *) "======================================================================"
    write (*, *) "               APMO-SA-GASSCF MULTI-COMPONENT SOLVER                  "
    write (*, *) "======================================================================"
    write (*, "(A,I4,A,I0)") "  Quantum species: ", nSp, "   Requested state-averaged roots: ", nRoots
    do s = 1, nSp
      write (*, "(A,I2,A,A,A,I3,A,I3,A,I3,A,I2)") &
        "   Species ", s, " [", trim(sp(s)%name), "] nOrb=", sp(s)%nOrb, &
        " nCore=", sp(s)%nCore, " nAct=", sp(s)%nAct, " nGAS=", sp(s)%nGAS
    end do

    call gasscf_build_strings(nSp, sp, nConf, prodIdx)
    if (nConf < 1) call Exception_stopError("Empty GAS CI configuration space", "GASSCF_main")
    nRoots = min(nRoots, nConf)
    targetRoot = min(targetRoot, nRoots)
    allocate (weights(nRoots))
    call gasscf_init_weights(nRoots, weights)

    write (*, "(A,I10)") "  Total APMO-GAS CI configurations: ", nConf
    write (*, *) "----------------------------------------------------------------------"
    write (*, "(A6,A22,A18,A18)") "Iter", "SA Energy (Eh)", "Delta E", "Max |Orb Grad|"
    write (*, *) "----------------------------------------------------------------------"

    allocate (Hmat(nConf, nConf))
    allocate (ciVecs(nConf, nConf))
    allocate (evals(nConf))
    allocate (work(max(1, 3*nConf - 1)))

    converged = .false.
    eSAPrev = 0.0_8

    iter = 0
    restoreAccepted = .false.
    do
      if (.not. restoreAccepted) iter = iter + 1
      call gasscf_update_one_body(nSp, sp)
      call gasscf_build_effective_core(nSp, sp, inter, vnn, eCore)
      call gasscf_build_hamiltonian(nSp, sp, inter, nConf, prodIdx, eCore, Hmat)

      ciVecs = Hmat
      call dsyev("V", "U", nConf, ciVecs, nConf, evals, work, size(work), info)
      if (info /= 0) call Exception_stopError("LAPACK DSYEV failed in GASSCF CI", "GASSCF_main")

      eSA = 0.0_8
      do i = 1, nRoots
        eSA = eSA + weights(i)*evals(i)
      end do

      call gasscf_compute_rdms(nSp, sp, inter, nConf, nRoots, targetRoot, weights, prodIdx, ciVecs)
      call gasscf_compute_fock_and_gradient(nSp, sp, inter, maxGrad)

      if (iter == 1) then
        dE = 0.0_8
      else
        dE = eSA - eSAPrev
      end if
      write (*, "(I6,F22.12,ES18.6,ES18.6)") iter, eSA, dE, maxGrad

      if (restoreAccepted) exit
      accepted = .true.
      if (allocated(history%step)) then
        ! The packed skew matrix stores both members of each (p,q) pair.
        predicted = 0.5_8*dot_product(history%gradient, history%step)
        accepted = dE <= 1.0e-4_8*predicted + 32.0_8*epsilon(eSA)*max(1.0_8, abs(eSA))
      end if
      if (accepted .and. iter > 1 .and. abs(dE) <= eTol .and. maxGrad <= gTol) then
        converged = .true.
        exit
      end if

      if (iter == maxIter) then
        if (accepted) exit
        ! Rebuild the checkpoint's CI vectors and densities at the last
        ! accepted orbitals without taking another optimization step.
        call gasscf_rotate_orbitals(nSp, sp, inter, -history%step)
        restoreAccepted = .true.
        cycle
      end if
      if (accepted) then
        eSAPrev = eSA
        call gasscf_bfgs_step(nSp, sp, inter, levelShift, history)
        call gasscf_rotate_orbitals(nSp, sp, inter, history%step)
      else
        ! exp(K) exp(-K/2) = exp(K/2) from the last accepted point.
        history%step = 0.5_8*history%step
        call gasscf_rotate_orbitals(nSp, sp, inter, -history%step)
      end if
    end do

    write (*, *) "----------------------------------------------------------------------"
    if (converged) then
      write (*, "(A,F22.12)") "  APMO-SA-GASSCF converged! E_SA = ", eSA
    else
      write (*, "(A,F22.12)") "  APMO-SA-GASSCF reached max iterations. E_SA = ", eSA
    end if
    do i = 1, nRoots
      write (*, "(A,I3,A,F20.12,A,F8.4)") "   Root ", i, "  E = ", evals(i), "  weight = ", weights(i)
    end do

    call gasscf_compute_virial(nSp, sp, eSA, totalKinetic, totalPotential, virial)
    allocate (termOne(nSp, 3, nRoots), termPair(nSp, nSp, nRoots), termResidual(nRoots))
    call gasscf_root_energy_terms(nSp, sp, inter, vnn, nRoots, evals, termOne, termPair, termResidual)
    write (*, "(A,ES12.4)") "  Largest residual of the root-energy decomposition (hartree): ", maxval(abs(termResidual))
    call gasscf_save_outputs(nSp, sp, inter, nRoots, targetRoot, weights, evals, eSA, virial, converged, iter, &
                             vnn, termOne, termPair, termResidual)
    deallocate (termOne, termPair, termResidual)

    deallocate (Hmat, ciVecs, evals, work, weights)
    if (allocated(prodIdx)) deallocate (prodIdx)
    call gasscf_cleanup(nSp, sp, inter)
    call InputGAS_destructor()
  end subroutine GASSCF_main

  !!---------------------------------------------------------------------------
  !! Initialize normalized state-averaging weights
  !!---------------------------------------------------------------------------
  subroutine gasscf_init_weights(nRoots, weights)
    implicit none
    integer, intent(in) :: nRoots
    real(8), intent(out) :: weights(nRoots)
    integer :: nProvided
    real(8) :: wsum

    weights = -1.0_8
    nProvided = min(nRoots, size(CONTROL_instance%GASSCF_STATE_WEIGHTS))
    weights(1:nProvided) = CONTROL_instance%GASSCF_STATE_WEIGHTS(1:nProvided)

    if (any(weights < 0.0_8)) then
      weights = 1.0_8/real(nRoots, 8)
    else
      wsum = sum(weights)
      if (wsum <= 0.0_8) then
        weights = 1.0_8/real(nRoots, 8)
      else
        weights = weights/wsum
      end if
    end if
  end subroutine gasscf_init_weights

  !!---------------------------------------------------------------------------
  !! Load AO HCORE, initial SCF MO coefficients, and transformed 2e integrals
  !!---------------------------------------------------------------------------
  subroutine gasscf_load_reference(nSp, sp, inter, vnn)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(inout) :: inter(nSp, nSp)
    real(8), intent(out) :: vnn

    integer :: s, t, p, q, r, u, wfnUnit, nO
    integer(8) :: idx
    character(50) :: wfnFile, arguments(2)
    type(Matrix) :: matTmp, fcMat

    wfnFile = "lowdin.wfn"
    wfnUnit = 20
    open (unit=wfnUnit, file=trim(wfnFile), status="old", form="unformatted")
    call Vector_getFromFile(unit=wfnUnit, binary=.true., value=vnn, arguments=["PUNTUALINTERACTIONENERGY"])

    do s = 1, nSp
      if (MolecularSystem_getLambda(s) /= 1) then
        close (wfnUnit)
        call Exception_stopError("APMO-SA-GASSCF requires spin-orbital reference (lambda=1)", "gasscf_load_reference")
      end if

      sp(s)%speciesID = s
      sp(s)%name = trim(MolecularSystem_getNameOfSpecies(s))
      sp(s)%symbol = trim(MolecularSystem_getSymbolOfSpecies(s))
      sp(s)%statistics = trim(MolecularSystem_instance%species(s)%statistics)
      sp(s)%isBoson = (trim(String_getUppercase(sp(s)%statistics)) == "BOSON")
      sp(s)%charge = MolecularSystem_getCharge(s)
      sp(s)%nOrb = MolecularSystem_getTotalNumberOfContractions(s)
      sp(s)%nOcc = MolecularSystem_getOcupationNumber(s)
      nO = sp(s)%nOrb

      allocate (sp(s)%hAO(nO, nO), sp(s)%hMO(nO, nO), sp(s)%C0(nO, nO), sp(s)%C(nO, nO), sp(s)%U(nO, nO))
      allocate (sp(s)%rdm1SA(nO, nO), sp(s)%fockGen(nO, nO), sp(s)%gradOrb(nO, nO))
      allocate (sp(s)%g4(nO, nO, nO, nO))

      arguments(2) = sp(s)%name
      arguments(1) = "HCORE"
      matTmp = Matrix_getFromFile(unit=wfnUnit, rows=int(nO, 8), columns=int(nO, 8), binary=.true., arguments=arguments)
      sp(s)%hAO = matTmp%values
      call Matrix_destructor(matTmp)

      arguments(1) = "COEFFICIENTS"
      matTmp = Matrix_getFromFile(unit=wfnUnit, rows=int(nO, 8), columns=int(nO, 8), binary=.true., arguments=arguments)
      sp(s)%C0 = matTmp%values
      call Matrix_destructor(matTmp)

      sp(s)%C = sp(s)%C0
      sp(s)%U = 0.0_8
      do p = 1, nO
        sp(s)%U(p, p) = 1.0_8
      end do
    end do
    close (wfnUnit)

    !! Unpack initial MO 2e integrals into dense 4-index tensors scaled by species charges
    do s = 1, nSp
      nO = sp(s)%nOrb
      call ReadTransformedIntegrals_readOneSpecies(s, fcMat)
      sp(s)%g4 = 0.0_8
      do p = 1, nO
        do q = p, nO
          do r = 1, nO
            do u = r, nO
              idx = IndexMap_tensorR4ToVectorB(int(p,8), int(q,8), int(r,8), int(u,8), int(nO,8))
              sp(s)%g4(p, q, r, u) = fcMat%values(idx, 1)*(sp(s)%charge*sp(s)%charge)
              sp(s)%g4(q, p, r, u) = sp(s)%g4(p, q, r, u)
              sp(s)%g4(p, q, u, r) = sp(s)%g4(p, q, r, u)
              sp(s)%g4(q, p, u, r) = sp(s)%g4(p, q, r, u)
            end do
          end do
        end do
      end do
      call Matrix_destructor(fcMat)
    end do

    do s = 1, nSp
      do t = s + 1, nSp
        allocate (inter(s, t)%g4(sp(s)%nOrb, sp(s)%nOrb, sp(t)%nOrb, sp(t)%nOrb))
        inter(s, t)%g4 = 0.0_8
        call ReadTransformedIntegrals_readTwoSpecies(s, t, fcMat)
        do p = 1, sp(s)%nOrb
          do q = p, sp(s)%nOrb
            do r = 1, sp(t)%nOrb
              do u = r, sp(t)%nOrb
                idx = IndexMap_tensorR4ToVectorB(int(p,8), int(q,8), int(r,8), int(u,8), &
                                                 int(sp(s)%nOrb,8), int(sp(t)%nOrb,8))
                inter(s, t)%g4(p, q, r, u) = fcMat%values(idx, 1)*(sp(s)%charge*sp(t)%charge)
                inter(s, t)%g4(q, p, r, u) = inter(s, t)%g4(p, q, r, u)
                inter(s, t)%g4(p, q, u, r) = inter(s, t)%g4(p, q, r, u)
                inter(s, t)%g4(q, p, u, r) = inter(s, t)%g4(p, q, r, u)
              end do
            end do
          end do
        end do
        call Matrix_destructor(fcMat)
      end do
    end do
  end subroutine gasscf_load_reference

  !!---------------------------------------------------------------------------
  !! Configure per-species GAS subspaces (1..8) and orbital subspace IDs
  !!---------------------------------------------------------------------------
  subroutine gasscf_setup_subspaces(nSp, sp)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)

    integer :: s, g, p, idx, nGAS
    integer(8) :: nActSum

    do s = 1, nSp
      nGAS = InputGAS_Instance(s)%ngas
      if (nGAS < 1 .or. nGAS > GASSCF_MAX_SPACES) then
        call Exception_stopError("Invalid number of GAS subspaces for "//trim(sp(s)%name), "gasscf_setup_subspaces")
      end if
      sp(s)%nGAS = nGAS
      sp(s)%nCore = InputGAS_Instance(s)%frozenCore
      if (sp(s)%nCore < 0 .or. sp(s)%nCore > min(sp(s)%nOcc, sp(s)%nOrb)) then
        call Exception_stopError("Invalid frozen core size for "//trim(sp(s)%name), "gasscf_setup_subspaces")
      end if
      sp(s)%nActPart = sp(s)%nOcc - sp(s)%nCore
      sp(s)%gasOrb = InputGAS_Instance(s)%gasOrb
      sp(s)%minOcc = InputGAS_Instance(s)%minOcc
      sp(s)%maxOcc = InputGAS_Instance(s)%maxOcc

      if (any(sp(s)%gasOrb(1:nGAS) < 0) .or. any(sp(s)%minOcc(1:nGAS) < 0) .or. &
          any(sp(s)%maxOcc(1:nGAS) < sp(s)%minOcc(1:nGAS))) then
        call Exception_stopError("Invalid GAS orbital or occupation limits for "//trim(sp(s)%name), "gasscf_setup_subspaces")
      end if
      nActSum = sum(int(sp(s)%gasOrb(1:nGAS), 8))
      if (sp(s)%nCore + nActSum > sp(s)%nOrb) then
        call Exception_stopError("GAS orbitals exceed basis size for "//trim(sp(s)%name), "gasscf_setup_subspaces")
      end if
      sp(s)%nAct = int(nActSum)
      sp(s)%nVirt = sp(s)%nOrb - sp(s)%nCore - sp(s)%nAct

      allocate (sp(s)%subspaceID(sp(s)%nOrb))
      sp(s)%subspaceID = sp(s)%nGAS + 1
      do p = 1, sp(s)%nCore
        sp(s)%subspaceID(p) = 0
      end do
      idx = sp(s)%nCore
      do g = 1, sp(s)%nGAS
        do p = 1, sp(s)%gasOrb(g)
          idx = idx + 1
          sp(s)%subspaceID(idx) = g
        end do
      end do

      allocate (sp(s)%heffAct(sp(s)%nAct, sp(s)%nAct))
      if (sp(s)%nAct > 0) then
        allocate (sp(s)%rdm2Act(sp(s)%nAct, sp(s)%nAct, sp(s)%nAct, sp(s)%nAct))
        allocate (sp(s)%rdm2ActR1(sp(s)%nAct, sp(s)%nAct, sp(s)%nAct, sp(s)%nAct))
      else
        allocate (sp(s)%rdm2Act(1, 1, 1, 1))
        allocate (sp(s)%rdm2ActR1(1, 1, 1, 1))
      end if
    end do
  end subroutine gasscf_setup_subspaces

  !!---------------------------------------------------------------------------
  !! Generate GAS-constrained strings per species and tensor product CI basis
  !!---------------------------------------------------------------------------
  subroutine gasscf_build_strings(nSp, sp, nConf, prodIdx)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    integer, intent(out) :: nConf
    integer, allocatable, intent(out) :: prodIdx(:, :)

    integer :: s, c, stride, k
    integer, allocatable :: gasOfOrb(:), curOcc(:), tmpStrings(:, :)
    integer :: cap

    do s = 1, nSp
      if (sp(s)%nAct == 0) then
        if (sp(s)%nActPart /= 0 .or. any(sp(s)%minOcc(1:sp(s)%nGAS) > 0)) then
          call Exception_stopError("Empty GAS CI space for "//trim(sp(s)%name), "gasscf_build_strings")
        end if
        sp(s)%nStrings = 1
        allocate (sp(s)%stringsOcc(1, 1))
        sp(s)%stringsOcc(1, 1) = 0
        cycle
      end if

      allocate (gasOfOrb(sp(s)%nAct), curOcc(sp(s)%nAct))
      call gasscf_map_act_gas(sp(s), gasOfOrb)

      cap = 64
      allocate (tmpStrings(sp(s)%nAct, cap))
      sp(s)%nStrings = 0
      curOcc = 0
      call gasscf_gen_strings_rec(sp(s), 1, 0, gasOfOrb, curOcc, tmpStrings, cap)
      if (sp(s)%nStrings == 0) then
        call Exception_stopError("Empty GAS CI space for "//trim(sp(s)%name), "gasscf_build_strings")
      end if

      allocate (sp(s)%stringsOcc(sp(s)%nAct, sp(s)%nStrings))
      sp(s)%stringsOcc(:, :) = tmpStrings(:, 1:sp(s)%nStrings)
      deallocate (gasOfOrb, curOcc, tmpStrings)
    end do

    nConf = 1
    do s = 1, nSp
      if (nConf > GAS_MAX_CONFIGURATIONS/sp(s)%nStrings) then
        call Exception_stopError("GAS CI product exceeds LAPACK workspace range", "gasscf_build_strings")
      end if
      nConf = nConf*sp(s)%nStrings
    end do
    allocate (prodIdx(nSp, nConf))

    do c = 1, nConf
      stride = c - 1
      do s = nSp, 1, -1
        k = mod(stride, sp(s)%nStrings) + 1
        prodIdx(s, c) = k
        stride = stride/sp(s)%nStrings
      end do
    end do
  end subroutine gasscf_build_strings

  subroutine gasscf_map_act_gas(spS, gasOfOrb)
    implicit none
    type(GASSpeciesData), intent(in) :: spS
    integer, intent(out) :: gasOfOrb(spS%nAct)
    integer :: g, j, idx
    idx = 0
    do g = 1, spS%nGAS
      do j = 1, spS%gasOrb(g)
        idx = idx + 1
        gasOfOrb(idx) = g
      end do
    end do
  end subroutine gasscf_map_act_gas

  recursive subroutine gasscf_gen_strings_rec(spS, pos, occSoFar, gasOfOrb, curOcc, buf, cap)
    implicit none
    type(GASSpeciesData), intent(inout) :: spS
    integer, intent(in) :: pos, occSoFar, gasOfOrb(spS%nAct)
    integer, intent(inout) :: curOcc(spS%nAct), cap
    integer, allocatable, intent(inout) :: buf(:, :)

    integer :: maxHere, nVal, g, newOcc, remOrbs, newCap
    integer, allocatable :: nextBuf(:, :)

    if (pos > spS%nAct) then
      if (occSoFar == spS%nActPart) then
        !! Empty GAS blocks still constrain the cumulative particle count.
        do g = 1, spS%nGAS
          if (spS%gasOrb(g) /= 0) cycle
          nVal = sum(curOcc(1:sum(spS%gasOrb(1:g))))
          if (nVal < spS%minOcc(g) .or. nVal > spS%maxOcc(g)) return
        end do
        if (spS%nStrings >= GAS_MAX_CONFIGURATIONS) then
          call Exception_stopError("GAS string count exceeds LAPACK workspace range", "gasscf_gen_strings_rec")
        end if
        spS%nStrings = spS%nStrings + 1
        if (spS%nStrings > cap) then
          newCap = min(GAS_MAX_CONFIGURATIONS, cap*2)
          allocate (nextBuf(spS%nAct, newCap))
          nextBuf(:, 1:cap) = buf(:, 1:cap)
          call move_alloc(nextBuf, buf)
          cap = newCap
        end if
        buf(:, spS%nStrings) = curOcc
      end if
      return
    end if

    g = gasOfOrb(pos)
    if (spS%isBoson) then
      maxHere = spS%nActPart - occSoFar
    else
      maxHere = min(1, spS%nActPart - occSoFar)
    end if

    do nVal = 0, maxHere
      newOcc = occSoFar + nVal
      if (newOcc > spS%maxOcc(g)) cycle

      remOrbs = spS%nAct - pos
      if (.not. spS%isBoson .and. spS%nActPart - newOcc > remOrbs) cycle

      !! Enforce cumulative GAS bounds at the end of each GAS subspace
      if (pos == spS%nAct) then
        if (newOcc < spS%minOcc(g) .or. newOcc > spS%maxOcc(g)) cycle
      else if (gasOfOrb(pos + 1) /= g) then
        if (newOcc < spS%minOcc(g) .or. newOcc > spS%maxOcc(g)) cycle
      end if

      curOcc(pos) = nVal
      call gasscf_gen_strings_rec(spS, pos + 1, newOcc, gasOfOrb, curOcc, buf, cap)
    end do
  end subroutine gasscf_gen_strings_rec

  !!---------------------------------------------------------------------------
  !! Rotate MO integrals into current orbital basis C = C0 * U
  !!---------------------------------------------------------------------------
  subroutine gasscf_update_one_body(nSp, sp)
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    integer :: s

    ! Two-body integrals are rotated incrementally with the orbitals.
    do s = 1, nSp
      sp(s)%hMO = matmul(transpose(sp(s)%C), matmul(sp(s)%hAO, sp(s)%C))
    end do
  end subroutine gasscf_update_one_body

  subroutine gasscf_transform_g4_step(nSp, sp, inter, sIdx, stepU)
    implicit none
    integer, intent(in) :: nSp, sIdx
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(inout) :: inter(nSp, nSp)
    real(8), intent(in) :: stepU(sp(sIdx)%nOrb, sp(sIdx)%nOrb)

    integer :: nO, nOt, r, u, p, q, t
    real(8), allocatable :: tmp(:, :, :, :), M(:, :), Ut(:, :)

    nO = sp(sIdx)%nOrb
    Ut = transpose(stepU)

    !! Intra-species 4-index quarter transformation
    allocate (tmp(nO, nO, nO, nO), M(nO, nO))
    do u = 1, nO
      do r = 1, nO
        M = sp(sIdx)%g4(:, :, r, u)
        tmp(:, :, r, u) = matmul(Ut, matmul(M, stepU))
      end do
    end do
    do q = 1, nO
      do p = 1, nO
        M = tmp(p, q, :, :)
        sp(sIdx)%g4(p, q, :, :) = matmul(Ut, matmul(M, stepU))
      end do
    end do
    deallocate (tmp, M)

    !! Inter-species 4-index transformation involving sIdx
    do t = 1, nSp
      if (t == sIdx) cycle
      if (sIdx < t) then
        nOt = sp(t)%nOrb
        allocate (M(nO, nO))
        do u = 1, nOt
          do r = 1, nOt
            M = inter(sIdx, t)%g4(:, :, r, u)
            inter(sIdx, t)%g4(:, :, r, u) = matmul(Ut, matmul(M, stepU))
          end do
        end do
        deallocate (M)
      else
        nOt = sp(t)%nOrb
        allocate (M(nO, nO))
        do q = 1, nOt
          do p = 1, nOt
            M = inter(t, sIdx)%g4(p, q, :, :)
            inter(t, sIdx)%g4(p, q, :, :) = matmul(Ut, matmul(M, stepU))
          end do
        end do
        deallocate (M)
      end if
    end do
  end subroutine gasscf_transform_g4_step

  !!---------------------------------------------------------------------------
  !! Build frozen-core energy eCore and effective active 1-body operators
  !!---------------------------------------------------------------------------
  subroutine gasscf_build_effective_core(nSp, sp, inter, vnn, eCore)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(in) :: vnn
    real(8), intent(out) :: eCore

    integer :: s, t, c, d, p, q, pAct, qAct
    real(8) :: exchFactor

    eCore = vnn
    do s = 1, nSp
      exchFactor = merge(1.0_8, -1.0_8, sp(s)%isBoson)

      do c = 1, sp(s)%nCore
        eCore = eCore + sp(s)%hMO(c, c)
        do d = c + 1, sp(s)%nCore
          eCore = eCore + sp(s)%g4(c, c, d, d) + exchFactor*sp(s)%g4(c, d, d, c)
        end do
        do t = s + 1, nSp
          do d = 1, sp(t)%nCore
            eCore = eCore + inter(s, t)%g4(c, c, d, d)
          end do
        end do
      end do

      do pAct = 1, sp(s)%nAct
        p = sp(s)%nCore + pAct
        do qAct = 1, sp(s)%nAct
          q = sp(s)%nCore + qAct
          sp(s)%heffAct(pAct, qAct) = sp(s)%hMO(p, q)
          do c = 1, sp(s)%nCore
            sp(s)%heffAct(pAct, qAct) = sp(s)%heffAct(pAct, qAct) + &
              sp(s)%g4(p, q, c, c) + exchFactor*sp(s)%g4(p, c, c, q)
          end do
          do t = 1, nSp
            if (t == s) cycle
            do c = 1, sp(t)%nCore
              if (s < t) then
                sp(s)%heffAct(pAct, qAct) = sp(s)%heffAct(pAct, qAct) + inter(s, t)%g4(p, q, c, c)
              else
                sp(s)%heffAct(pAct, qAct) = sp(s)%heffAct(pAct, qAct) + inter(t, s)%g4(c, c, p, q)
              end if
            end do
          end do
        end do
      end do
    end do
  end subroutine gasscf_build_effective_core

  !!---------------------------------------------------------------------------
  !! Exact single-species and two-species active excitation couplings
  !!---------------------------------------------------------------------------
  subroutine gasscf_pair_coupling_species(spS, iStr, jStr, diffCount, p1, q1, p2, q2, phase)
    implicit none
    type(GASSpeciesData), intent(in) :: spS
    integer, intent(in) :: iStr, jStr
    integer, intent(out) :: diffCount, p1, q1, p2, q2
    real(8), intent(out) :: phase

    integer :: k, dn, nCre, nAnn, cre(2), ann(2), r, parity
    integer :: occA(spS%nAct), occB(spS%nAct)

    diffCount = 0
    p1 = 0; q1 = 0; p2 = 0; q2 = 0
    phase = 1.0_8
    if (spS%nAct == 0) return

    occA = spS%stringsOcc(:, iStr)
    occB = spS%stringsOcc(:, jStr)

    nCre = 0
    nAnn = 0
    do k = 1, spS%nAct
      dn = occA(k) - occB(k)
      if (dn > 0) then
        if (nCre + dn > 2) then
          diffCount = 99
          return
        end if
        do r = 1, dn
          nCre = nCre + 1
          cre(nCre) = k
        end do
      else if (dn < 0) then
        if (nAnn - dn > 2) then
          diffCount = 99
          return
        end if
        do r = 1, -dn
          nAnn = nAnn + 1
          ann(nAnn) = k
        end do
      end if
    end do

    if (nCre /= nAnn) then
      diffCount = 99
      return
    end if
    diffCount = nCre

    if (diffCount == 1) then
      p1 = cre(1)
      q1 = ann(1)
      if (spS%isBoson) then
        phase = sqrt(real(occB(q1), 8)*(real(occB(p1), 8) + 1))
      else
        parity = 0
        do r = min(p1, q1) + 1, max(p1, q1) - 1
          parity = parity + occB(r)
        end do
        if (mod(parity, 2) /= 0) phase = -1.0_8
      end if
    else if (diffCount == 2) then
      p1 = cre(1); p2 = cre(2)
      q1 = ann(1); q2 = ann(2)
      if (spS%isBoson) then
        if (p1 == p2 .and. q1 == q2) then
          phase = sqrt(real(occB(q1), 8)*(real(occB(q1), 8) - 1)*(real(occB(p1), 8) + 1)*(real(occB(p1), 8) + 2))
        else if (p1 == p2) then
          phase = sqrt(real(occB(q1), 8)*real(occB(q2), 8)*(real(occB(p1), 8) + 1)*(real(occB(p1), 8) + 2))
        else if (q1 == q2) then
          phase = sqrt(real(occB(q1), 8)*(real(occB(q1), 8) - 1)*(real(occB(p1), 8) + 1)*(real(occB(p2), 8) + 1))
        else
          phase = sqrt(real(occB(q1), 8)*real(occB(q2), 8)*(real(occB(p1), 8) + 1)*(real(occB(p2), 8) + 1))
        end if
      else
        !! Apply a^+_p1 a^+_p2 a_q2 a_q1 |occB> = phase * |occA>
        parity = 0
        do r = 1, q1 - 1
          parity = parity + occB(r)
        end do
        occB(q1) = occB(q1) - 1
        do r = 1, q2 - 1
          parity = parity + occB(r)
        end do
        occB(q2) = occB(q2) - 1
        do r = 1, p2 - 1
          parity = parity + occB(r)
        end do
        occB(p2) = occB(p2) + 1
        do r = 1, p1 - 1
          parity = parity + occB(r)
        end do
        if (mod(parity, 2) /= 0) phase = -1.0_8
      end if
    end if
  end subroutine gasscf_pair_coupling_species

  !!---------------------------------------------------------------------------
  !! Build exact multi-component CI Hamiltonian matrix
  !!---------------------------------------------------------------------------
  subroutine gasscf_build_hamiltonian(nSp, sp, inter, nConf, prodIdx, eCore, Hmat)
    implicit none
    integer, intent(in) :: nSp, nConf, prodIdx(nSp, nConf)
    type(GASSpeciesData), intent(in) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(in) :: eCore
    real(8), intent(out) :: Hmat(nConf, nConf)

    integer :: a, b, s, t, totalDiff, p, q, u, v, d, p1, q1, p2, q2, r1, s1, r2, s2
    integer :: diffS(nSp), pp1(nSp), qq1(nSp), pp2(nSp), qq2(nSp)
    real(8) :: phS(nSp), val, gDir, gExch
    integer :: s1Idx, s2Idx

    Hmat = 0.0_8
    !$omp parallel do schedule(dynamic) &
    !$omp private(a,b,s,t,totalDiff,p,q,u,v,d,p1,q1,p2,q2,r1,s1,r2,s2,diffS,pp1,qq1,pp2,qq2,phS,val,gDir,gExch,s1Idx,s2Idx)
    do a = 1, nConf
      do b = a, nConf
        totalDiff = 0
        do s = 1, nSp
          call gasscf_pair_coupling_species(sp(s), prodIdx(s, a), prodIdx(s, b), &
                                            diffS(s), pp1(s), qq1(s), pp2(s), qq2(s), phS(s))
          totalDiff = totalDiff + diffS(s)
          if (totalDiff > 2) exit
        end do
        if (totalDiff > 2) cycle

        val = 0.0_8
        if (totalDiff == 0) then
          val = eCore
          do s = 1, nSp
            do p = 1, sp(s)%nAct
              d = sp(s)%stringsOcc(p, prodIdx(s, a))
              if (d == 0) cycle
              val = val + real(d, 8)*sp(s)%heffAct(p, p)
              if (d > 1) then
                val = val + 0.5_8*(real(d, 8)*(d - 1))*sp(s)%g4(sp(s)%nCore + p, sp(s)%nCore + p, sp(s)%nCore + p, sp(s)%nCore + p)
              end if
              do q = p + 1, sp(s)%nAct
                u = sp(s)%stringsOcc(q, prodIdx(s, a))
                if (u == 0) cycle
                gDir = sp(s)%g4(sp(s)%nCore + p, sp(s)%nCore + p, sp(s)%nCore + q, sp(s)%nCore + q)
                gExch = sp(s)%g4(sp(s)%nCore + p, sp(s)%nCore + q, sp(s)%nCore + q, sp(s)%nCore + p)
                if (sp(s)%isBoson) then
                  val = val + (real(d, 8)*u)*(gDir + gExch)
                else
                  val = val + (real(d, 8)*u)*(gDir - gExch)
                end if
              end do
              do t = s + 1, nSp
                do q = 1, sp(t)%nAct
                  u = sp(t)%stringsOcc(q, prodIdx(t, a))
                  if (u == 0) cycle
                  val = val + (real(d, 8)*u)*inter(s, t)%g4(sp(s)%nCore + p, sp(s)%nCore + p, sp(t)%nCore + q, sp(t)%nCore + q)
                end do
              end do
            end do
          end do

        else if (totalDiff == 1) then
          s1Idx = 0
          do s = 1, nSp
            if (diffS(s) == 1) then
              s1Idx = s
              exit
            end if
          end do
          p = pp1(s1Idx); q = qq1(s1Idx)
          val = sp(s1Idx)%heffAct(p, q)
          do u = 1, sp(s1Idx)%nAct
            d = sp(s1Idx)%stringsOcc(u, prodIdx(s1Idx, b))
            if (u == q) d = d - 1
            if (d <= 0) cycle
            gDir = sp(s1Idx)%g4(sp(s1Idx)%nCore + p, sp(s1Idx)%nCore + q, sp(s1Idx)%nCore + u, sp(s1Idx)%nCore + u)
            gExch = sp(s1Idx)%g4(sp(s1Idx)%nCore + p, sp(s1Idx)%nCore + u, sp(s1Idx)%nCore + u, sp(s1Idx)%nCore + q)
            if (sp(s1Idx)%isBoson) then
              !! Equal creation or annihilation indices have one distinct permutation.
              if (u == p .or. u == q) gExch = 0.0_8
              val = val + real(d, 8)*(gDir + gExch)
            else
              val = val + real(d, 8)*(gDir - gExch)
            end if
          end do
          do t = 1, nSp
            if (t == s1Idx) cycle
            do u = 1, sp(t)%nAct
              d = sp(t)%stringsOcc(u, prodIdx(t, a))
              if (d == 0) cycle
              if (s1Idx < t) then
                val = val + real(d, 8)*inter(s1Idx, t)%g4(sp(s1Idx)%nCore + p, sp(s1Idx)%nCore + q, &
                                                          sp(t)%nCore + u, sp(t)%nCore + u)
              else
                val = val + real(d, 8)*inter(t, s1Idx)%g4(sp(t)%nCore + u, sp(t)%nCore + u, &
                                                          sp(s1Idx)%nCore + p, sp(s1Idx)%nCore + q)
              end if
            end do
          end do
          val = val*phS(s1Idx)

        else if (totalDiff == 2) then
          s1Idx = 0; s2Idx = 0
          do s = 1, nSp
            if (diffS(s) == 2) then
              s1Idx = s
              exit
            else if (diffS(s) == 1) then
              if (s1Idx == 0) then
                s1Idx = s
              else
                s2Idx = s
              end if
            end if
          end do
          if (s2Idx == 0) then
            p1 = sp(s1Idx)%nCore + pp1(s1Idx)
            p2 = sp(s1Idx)%nCore + pp2(s1Idx)
            q1 = sp(s1Idx)%nCore + qq1(s1Idx)
            q2 = sp(s1Idx)%nCore + qq2(s1Idx)
            gDir = sp(s1Idx)%g4(p1, q1, p2, q2)
            gExch = sp(s1Idx)%g4(p1, q2, p2, q1)
            if (sp(s1Idx)%isBoson) then
              if (p1 == p2 .and. q1 == q2) then
                val = 0.5_8*gDir
              else if (p1 == p2 .or. q1 == q2) then
                val = gDir
              else
                val = gDir + gExch
              end if
            else
              val = gDir - gExch
            end if
            val = val*phS(s1Idx)
          else
            p = sp(s1Idx)%nCore + pp1(s1Idx)
            q = sp(s1Idx)%nCore + qq1(s1Idx)
            r1 = sp(s2Idx)%nCore + pp1(s2Idx)
            s1 = sp(s2Idx)%nCore + qq1(s2Idx)
            val = phS(s1Idx)*phS(s2Idx)*inter(s1Idx, s2Idx)%g4(p, q, r1, s1)
          end if
        end if

        Hmat(a, b) = val
        Hmat(b, a) = val
      end do
    end do
    !$omp end parallel do
  end subroutine gasscf_build_hamiltonian

  !!---------------------------------------------------------------------------
  !! Compute state-averaged & state-specific 1-RDMs, Gamma^{ss}, Gamma^{st}
  !!---------------------------------------------------------------------------
  subroutine gasscf_compute_rdms(nSp, sp, inter, nConf, nRoots, targetRoot, weights, prodIdx, ciVecs)
    implicit none
    integer, intent(in) :: nSp, nConf, nRoots, targetRoot, prodIdx(nSp, nConf)
    real(8), intent(in) :: weights(nRoots), ciVecs(nConf, nConf)
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(inout) :: inter(nSp, nSp)

    integer :: s, t, a, b, root, totalDiff, p, q, u, v, d, du
    integer :: diffS(nSp), pp1(nSp), qq1(nSp), pp2(nSp), qq2(nSp)
    real(8) :: phS(nSp), wDen, wR1, wRoot, fac, pf
    integer :: s1Idx, s2Idx

    do s = 1, nSp
      if (allocated(sp(s)%rdm1State)) deallocate (sp(s)%rdm1State)
      allocate (sp(s)%rdm1State(sp(s)%nOrb, sp(s)%nOrb, nRoots))
      sp(s)%rdm1State = 0.0_8
      sp(s)%rdm1SA = 0.0_8
      sp(s)%rdm2Act = 0.0_8
      sp(s)%rdm2ActR1 = 0.0_8
      if (allocated(sp(s)%rdm2ActState)) deallocate (sp(s)%rdm2ActState)
      allocate (sp(s)%rdm2ActState(max(1, sp(s)%nAct), max(1, sp(s)%nAct), &
                                    max(1, sp(s)%nAct), max(1, sp(s)%nAct), nRoots))
      sp(s)%rdm2ActState = 0.0_8
      do root = 1, nRoots
        do p = 1, sp(s)%nCore
          sp(s)%rdm1State(p, p, root) = 1.0_8
        end do
      end do
    end do

    do s = 1, nSp
      do t = s + 1, nSp
        if (allocated(inter(s, t)%rdm2ActSA)) deallocate (inter(s, t)%rdm2ActSA)
        if (allocated(inter(s, t)%rdm2ActR1)) deallocate (inter(s, t)%rdm2ActR1)
        if (allocated(inter(s, t)%rdm2ActState)) deallocate (inter(s, t)%rdm2ActState)
        allocate (inter(s, t)%rdm2ActSA(max(1, sp(s)%nAct), max(1, sp(s)%nAct), max(1, sp(t)%nAct), max(1, sp(t)%nAct)))
        allocate (inter(s, t)%rdm2ActR1(max(1, sp(s)%nAct), max(1, sp(s)%nAct), max(1, sp(t)%nAct), max(1, sp(t)%nAct)))
        allocate (inter(s, t)%rdm2ActState(max(1, sp(s)%nAct), max(1, sp(s)%nAct), &
                                            max(1, sp(t)%nAct), max(1, sp(t)%nAct), nRoots))
        inter(s, t)%rdm2ActSA = 0.0_8
        inter(s, t)%rdm2ActR1 = 0.0_8
        inter(s, t)%rdm2ActState = 0.0_8
      end do
    end do

    do a = 1, nConf
      do b = a, nConf
        totalDiff = 0
        do s = 1, nSp
          call gasscf_pair_coupling_species(sp(s), prodIdx(s, a), prodIdx(s, b), &
                                            diffS(s), pp1(s), qq1(s), pp2(s), qq2(s), phS(s))
          totalDiff = totalDiff + diffS(s)
          if (totalDiff > 2) exit
        end do
        if (totalDiff > 2) cycle

        fac = merge(1.0_8, 2.0_8, a == b)
        wDen = 0.0_8
        do root = 1, nRoots
          wDen = wDen + weights(root)*ciVecs(a, root)*ciVecs(b, root)
        end do
        wR1 = ciVecs(a, targetRoot)*ciVecs(b, targetRoot)

        if (totalDiff == 0) then
          do s = 1, nSp
            do p = 1, sp(s)%nAct
              d = sp(s)%stringsOcc(p, prodIdx(s, a))
              if (d == 0) cycle
              do root = 1, nRoots
                sp(s)%rdm1State(sp(s)%nCore + p, sp(s)%nCore + p, root) = &
                  sp(s)%rdm1State(sp(s)%nCore + p, sp(s)%nCore + p, root) + &
                  (ciVecs(a, root)*ciVecs(a, root))*real(d, 8)
              end do
              if (d > 1) then
                sp(s)%rdm2Act(p, p, p, p) = sp(s)%rdm2Act(p, p, p, p) + wDen*(real(d, 8)*(d - 1))
                sp(s)%rdm2ActR1(p, p, p, p) = sp(s)%rdm2ActR1(p, p, p, p) + wR1*(real(d, 8)*(d - 1))
                do root = 1, nRoots
                  wRoot = ciVecs(a, root)*ciVecs(b, root)
                  sp(s)%rdm2ActState(p, p, p, p, root) = sp(s)%rdm2ActState(p, p, p, p, root) + &
                    wRoot*(real(d, 8)*(d - 1))
                end do
              end if
              do q = p + 1, sp(s)%nAct
                du = sp(s)%stringsOcc(q, prodIdx(s, a))
                if (du == 0) cycle
                sp(s)%rdm2Act(p, p, q, q) = sp(s)%rdm2Act(p, p, q, q) + wDen*(real(d, 8)*du)
                sp(s)%rdm2Act(q, q, p, p) = sp(s)%rdm2Act(q, q, p, p) + wDen*(real(d, 8)*du)
                sp(s)%rdm2ActR1(p, p, q, q) = sp(s)%rdm2ActR1(p, p, q, q) + wR1*(real(d, 8)*du)
                sp(s)%rdm2ActR1(q, q, p, p) = sp(s)%rdm2ActR1(q, q, p, p) + wR1*(real(d, 8)*du)
                do root = 1, nRoots
                  wRoot = ciVecs(a, root)*ciVecs(b, root)
                  sp(s)%rdm2ActState(p, p, q, q, root) = sp(s)%rdm2ActState(p, p, q, q, root) + &
                    wRoot*(real(d, 8)*du)
                  sp(s)%rdm2ActState(q, q, p, p, root) = sp(s)%rdm2ActState(q, q, p, p, root) + &
                    wRoot*(real(d, 8)*du)
                end do
                pf = merge(1.0_8, -1.0_8, sp(s)%isBoson)
                sp(s)%rdm2Act(p, q, q, p) = sp(s)%rdm2Act(p, q, q, p) + pf*wDen*(real(d, 8)*du)
                sp(s)%rdm2Act(q, p, p, q) = sp(s)%rdm2Act(q, p, p, q) + pf*wDen*(real(d, 8)*du)
                sp(s)%rdm2ActR1(p, q, q, p) = sp(s)%rdm2ActR1(p, q, q, p) + pf*wR1*(real(d, 8)*du)
                sp(s)%rdm2ActR1(q, p, p, q) = sp(s)%rdm2ActR1(q, p, p, q) + pf*wR1*(real(d, 8)*du)
                do root = 1, nRoots
                  wRoot = ciVecs(a, root)*ciVecs(b, root)
                  sp(s)%rdm2ActState(p, q, q, p, root) = sp(s)%rdm2ActState(p, q, q, p, root) + &
                    pf*wRoot*(real(d, 8)*du)
                  sp(s)%rdm2ActState(q, p, p, q, root) = sp(s)%rdm2ActState(q, p, p, q, root) + &
                    pf*wRoot*(real(d, 8)*du)
                end do
              end do
              do t = s + 1, nSp
                do q = 1, sp(t)%nAct
                  du = sp(t)%stringsOcc(q, prodIdx(t, a))
                  if (du == 0) cycle
                  inter(s, t)%rdm2ActSA(p, p, q, q) = inter(s, t)%rdm2ActSA(p, p, q, q) + wDen*(real(d, 8)*du)
                  inter(s, t)%rdm2ActR1(p, p, q, q) = inter(s, t)%rdm2ActR1(p, p, q, q) + wR1*(real(d, 8)*du)
                  do root = 1, nRoots
                    wRoot = ciVecs(a, root)*ciVecs(b, root)
                    inter(s, t)%rdm2ActState(p, p, q, q, root) = &
                      inter(s, t)%rdm2ActState(p, p, q, q, root) + wRoot*(real(d, 8)*du)
                  end do
                end do
              end do
            end do
          end do

        else if (totalDiff == 1) then
          s1Idx = 0
          do s = 1, nSp
            if (diffS(s) == 1) then
              s1Idx = s
              exit
            end if
          end do
          p = pp1(s1Idx); q = qq1(s1Idx)
          do root = 1, nRoots
            pf = ciVecs(a, root)*ciVecs(b, root)*phS(s1Idx)
            sp(s1Idx)%rdm1State(sp(s1Idx)%nCore + p, sp(s1Idx)%nCore + q, root) = &
              sp(s1Idx)%rdm1State(sp(s1Idx)%nCore + p, sp(s1Idx)%nCore + q, root) + pf
            sp(s1Idx)%rdm1State(sp(s1Idx)%nCore + q, sp(s1Idx)%nCore + p, root) = &
              sp(s1Idx)%rdm1State(sp(s1Idx)%nCore + q, sp(s1Idx)%nCore + p, root) + pf
          end do
          do u = 1, sp(s1Idx)%nAct
            d = sp(s1Idx)%stringsOcc(u, prodIdx(s1Idx, b))
            if (u == q) d = d - 1
            if (d <= 0) cycle
            pf = merge(1.0_8, -1.0_8, sp(s1Idx)%isBoson)
            call gasscf_accum_rdm2_ss_sym(sp(s1Idx)%rdm2Act, p, q, u, u, wDen*phS(s1Idx)*real(d, 8), pf)
            call gasscf_accum_rdm2_ss_sym(sp(s1Idx)%rdm2ActR1, p, q, u, u, wR1*phS(s1Idx)*real(d, 8), pf)
            do root = 1, nRoots
              wRoot = ciVecs(a, root)*ciVecs(b, root)
              call gasscf_accum_rdm2_ss_sym(sp(s1Idx)%rdm2ActState(:, :, :, :, root), p, q, u, u, &
                wRoot*phS(s1Idx)*real(d, 8), pf)
            end do
          end do
          do t = 1, nSp
            if (t == s1Idx) cycle
            do u = 1, sp(t)%nAct
              d = sp(t)%stringsOcc(u, prodIdx(t, a))
              if (d == 0) cycle
              if (s1Idx < t) then
                inter(s1Idx, t)%rdm2ActSA(p, q, u, u) = inter(s1Idx, t)%rdm2ActSA(p, q, u, u) + wDen*phS(s1Idx)*real(d, 8)
                inter(s1Idx, t)%rdm2ActSA(q, p, u, u) = inter(s1Idx, t)%rdm2ActSA(q, p, u, u) + wDen*phS(s1Idx)*real(d, 8)
                inter(s1Idx, t)%rdm2ActR1(p, q, u, u) = inter(s1Idx, t)%rdm2ActR1(p, q, u, u) + wR1*phS(s1Idx)*real(d, 8)
                inter(s1Idx, t)%rdm2ActR1(q, p, u, u) = inter(s1Idx, t)%rdm2ActR1(q, p, u, u) + wR1*phS(s1Idx)*real(d, 8)
                do root = 1, nRoots
                  wRoot = ciVecs(a, root)*ciVecs(b, root)*phS(s1Idx)*real(d, 8)
                  inter(s1Idx, t)%rdm2ActState(p, q, u, u, root) = &
                    inter(s1Idx, t)%rdm2ActState(p, q, u, u, root) + wRoot
                  inter(s1Idx, t)%rdm2ActState(q, p, u, u, root) = &
                    inter(s1Idx, t)%rdm2ActState(q, p, u, u, root) + wRoot
                end do
              else
                inter(t, s1Idx)%rdm2ActSA(u, u, p, q) = inter(t, s1Idx)%rdm2ActSA(u, u, p, q) + wDen*phS(s1Idx)*real(d, 8)
                inter(t, s1Idx)%rdm2ActSA(u, u, q, p) = inter(t, s1Idx)%rdm2ActSA(u, u, q, p) + wDen*phS(s1Idx)*real(d, 8)
                inter(t, s1Idx)%rdm2ActR1(u, u, p, q) = inter(t, s1Idx)%rdm2ActR1(u, u, p, q) + wR1*phS(s1Idx)*real(d, 8)
                inter(t, s1Idx)%rdm2ActR1(u, u, q, p) = inter(t, s1Idx)%rdm2ActR1(u, u, q, p) + wR1*phS(s1Idx)*real(d, 8)
                do root = 1, nRoots
                  wRoot = ciVecs(a, root)*ciVecs(b, root)*phS(s1Idx)*real(d, 8)
                  inter(t, s1Idx)%rdm2ActState(u, u, p, q, root) = &
                    inter(t, s1Idx)%rdm2ActState(u, u, p, q, root) + wRoot
                  inter(t, s1Idx)%rdm2ActState(u, u, q, p, root) = &
                    inter(t, s1Idx)%rdm2ActState(u, u, q, p, root) + wRoot
                end do
              end if
            end do
          end do

        else if (totalDiff == 2) then
          s1Idx = 0; s2Idx = 0
          do s = 1, nSp
            if (diffS(s) == 2) then
              s1Idx = s; exit
            else if (diffS(s) == 1) then
              if (s1Idx == 0) then
                s1Idx = s
              else
                s2Idx = s
              end if
            end if
          end do
          if (s2Idx == 0) then
            pf = merge(1.0_8, -1.0_8, sp(s1Idx)%isBoson)
            call gasscf_accum_rdm2_ss_2diff(sp(s1Idx)%rdm2Act, sp(s1Idx)%isBoson, &
                 pp1(s1Idx), qq1(s1Idx), pp2(s1Idx), qq2(s1Idx), wDen*phS(s1Idx), pf)
            call gasscf_accum_rdm2_ss_2diff(sp(s1Idx)%rdm2ActR1, sp(s1Idx)%isBoson, &
                 pp1(s1Idx), qq1(s1Idx), pp2(s1Idx), qq2(s1Idx), wR1*phS(s1Idx), pf)
            do root = 1, nRoots
              wRoot = ciVecs(a, root)*ciVecs(b, root)
              call gasscf_accum_rdm2_ss_2diff(sp(s1Idx)%rdm2ActState(:, :, :, :, root), sp(s1Idx)%isBoson, &
                   pp1(s1Idx), qq1(s1Idx), pp2(s1Idx), qq2(s1Idx), wRoot*phS(s1Idx), pf)
            end do
          else
            p = pp1(s1Idx); q = qq1(s1Idx)
            u = pp1(s2Idx); v = qq1(s2Idx)
            pf = phS(s1Idx)*phS(s2Idx)
            inter(s1Idx, s2Idx)%rdm2ActSA(p, q, u, v) = inter(s1Idx, s2Idx)%rdm2ActSA(p, q, u, v) + wDen*pf
            inter(s1Idx, s2Idx)%rdm2ActSA(q, p, v, u) = inter(s1Idx, s2Idx)%rdm2ActSA(q, p, v, u) + wDen*pf
            inter(s1Idx, s2Idx)%rdm2ActR1(p, q, u, v) = inter(s1Idx, s2Idx)%rdm2ActR1(p, q, u, v) + wR1*pf
            inter(s1Idx, s2Idx)%rdm2ActR1(q, p, v, u) = inter(s1Idx, s2Idx)%rdm2ActR1(q, p, v, u) + wR1*pf
            do root = 1, nRoots
              wRoot = ciVecs(a, root)*ciVecs(b, root)*pf
              inter(s1Idx, s2Idx)%rdm2ActState(p, q, u, v, root) = &
                inter(s1Idx, s2Idx)%rdm2ActState(p, q, u, v, root) + wRoot
              inter(s1Idx, s2Idx)%rdm2ActState(q, p, v, u, root) = &
                inter(s1Idx, s2Idx)%rdm2ActState(q, p, v, u, root) + wRoot
            end do
          end if
        end if
      end do
    end do

    do s = 1, nSp
      do root = 1, nRoots
        sp(s)%rdm1SA = sp(s)%rdm1SA + weights(root)*sp(s)%rdm1State(:, :, root)
      end do
    end do
  end subroutine gasscf_compute_rdms

  subroutine gasscf_accum_rdm2_ss_sym(G, p, q, u, v, val, pf)
    implicit none
    real(8), intent(inout) :: G(:, :, :, :)
    integer, intent(in) :: p, q, u, v
    real(8), intent(in) :: val, pf
    !! Accumulate symmetric 1-diff contributions <a| a^+_p a^+_u a_v a_q |b> + hermitian
    G(p, q, u, v) = G(p, q, u, v) + val
    G(u, v, p, q) = G(u, v, p, q) + val
    G(q, p, v, u) = G(q, p, v, u) + val
    G(v, u, q, p) = G(v, u, q, p) + val

    if (pf > 0.0_8 .and. (p == u .or. q == v)) return
    G(p, v, u, q) = G(p, v, u, q) + pf*val
    G(u, q, p, v) = G(u, q, p, v) + pf*val
    G(v, p, q, u) = G(v, p, q, u) + pf*val
    G(q, u, v, p) = G(q, u, v, p) + pf*val
  end subroutine gasscf_accum_rdm2_ss_sym

  subroutine gasscf_accum_rdm2_ss_2diff(G, isBoson, p1, q1, p2, q2, val, pf)
    implicit none
    real(8), intent(inout) :: G(:, :, :, :)
    logical, intent(in) :: isBoson
    integer, intent(in) :: p1, q1, p2, q2
    real(8), intent(in) :: val, pf
    real(8) :: scale

    scale = val
    if (isBoson) then
      if (p1 == p2 .and. q1 == q2) then
        scale = 0.5_8*val
      end if
    end if

    G(p1, q1, p2, q2) = G(p1, q1, p2, q2) + scale
    G(p2, q2, p1, q1) = G(p2, q2, p1, q1) + scale
    G(q1, p1, q2, p2) = G(q1, p1, q2, p2) + scale
    G(q2, p2, q1, p1) = G(q2, p2, q1, p1) + scale

    if (.not. (isBoson .and. (p1 == p2 .or. q1 == q2))) then
      G(p1, q2, p2, q1) = G(p1, q2, p2, q1) + pf*scale
      G(p2, q1, p1, q2) = G(p2, q1, p1, q2) + pf*scale
      G(q2, p1, q1, p2) = G(q2, p1, q1, p2) + pf*scale
      G(q1, p2, q2, p1) = G(q1, p2, q2, p1) + pf*scale
    end if
  end subroutine gasscf_accum_rdm2_ss_2diff

  !!---------------------------------------------------------------------------
  !! Return full-basis state-averaged 2-RDM element (including core/active)
  !!---------------------------------------------------------------------------
  real(8) function gasscf_full_rdm2_ss(spS, p, r, u, v) result(val)
    implicit none
    type(GASSpeciesData), intent(in) :: spS
    integer, intent(in) :: p, r, u, v
    integer :: nc, pa, ra, ua, va
    real(8) :: pf

    val = 0.0_8
    nc = spS%nCore
    if (p > nc + spS%nAct .or. r > nc + spS%nAct .or. u > nc + spS%nAct .or. v > nc + spS%nAct) return
    pf = merge(1.0_8, -1.0_8, spS%isBoson)

    if (p <= nc .and. r <= nc .and. u <= nc .and. v <= nc) then
      !! Each frozen orbital contains a single particle.
      if (p == r .and. p == u .and. p == v) return
      if (p == r .and. u == v) val = val + 1.0_8
      if (p == v .and. u == r) val = val + pf
    else if (p <= nc .and. r <= nc .and. u > nc .and. v > nc) then
      if (p == r) val = spS%rdm1SA(u, v)
    else if (u <= nc .and. v <= nc .and. p > nc .and. r > nc) then
      if (u == v) val = spS%rdm1SA(p, r)
    else if (p <= nc .and. v <= nc .and. r > nc .and. u > nc) then
      if (p == v) val = pf*spS%rdm1SA(u, r)
    else if (r <= nc .and. u <= nc .and. p > nc .and. v > nc) then
      if (r == u) val = pf*spS%rdm1SA(p, v)
    else if (p > nc .and. r > nc .and. u > nc .and. v > nc) then
      pa = p - nc; ra = r - nc; ua = u - nc; va = v - nc
      val = spS%rdm2Act(pa, ra, ua, va)
    end if
  end function gasscf_full_rdm2_ss

  real(8) function gasscf_full_rdm2_st(spS, spT, interST, p, r, u, v) result(val)
    implicit none
    type(GASSpeciesData), intent(in) :: spS, spT
    type(GASInterData), intent(in) :: interST
    integer, intent(in) :: p, r, u, v
    integer :: ncs, nct

    val = 0.0_8
    ncs = spS%nCore; nct = spT%nCore
    if (p > ncs + spS%nAct .or. r > ncs + spS%nAct) return
    if (u > nct + spT%nAct .or. v > nct + spT%nAct) return

    if (p <= ncs .and. r <= ncs .and. u <= nct .and. v <= nct) then
      if (p == r .and. u == v) val = 1.0_8
    else if (p <= ncs .and. r <= ncs .and. u > nct .and. v > nct) then
      if (p == r) val = spT%rdm1SA(u, v)
    else if (u <= nct .and. v <= nct .and. p > ncs .and. r > ncs) then
      if (u == v) val = spS%rdm1SA(p, r)
    else if (p > ncs .and. r > ncs .and. u > nct .and. v > nct) then
      val = interST%rdm2ActSA(p - ncs, r - ncs, u - nct, v - nct)
    end if
  end function gasscf_full_rdm2_st

  !!---------------------------------------------------------------------------
  !! Build Generalized Fock matrix and non-redundant orbital gradient
  !!---------------------------------------------------------------------------
  subroutine gasscf_compute_fock_and_gradient(nSp, sp, inter, maxGrad)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(out) :: maxGrad

    integer :: s, t, p, q, r, u, v, nO, nOA, nOt
    real(8) :: acc, g2, gij

    maxGrad = 0.0_8
    do s = 1, nSp
      nO = sp(s)%nOrb
      nOA = sp(s)%nCore + sp(s)%nAct
      sp(s)%fockGen = 0.0_8
      sp(s)%gradOrb = 0.0_8

      do p = 1, nOA
        do q = 1, nO
          acc = 0.0_8
          do r = 1, nOA
            acc = acc + sp(s)%rdm1SA(p, r)*sp(s)%hMO(q, r)
            do u = 1, nOA
              do v = 1, nOA
                g2 = gasscf_full_rdm2_ss(sp(s), p, r, u, v)
                if (abs(g2) > 1.0D-15) then
                  acc = acc + g2*sp(s)%g4(q, r, u, v)
                end if
              end do
            end do
          end do

          do t = 1, nSp
            if (t == s) cycle
            nOt = sp(t)%nCore + sp(t)%nAct
            do r = 1, nOA
              do u = 1, nOt
                do v = 1, nOt
                  if (s < t) then
                    g2 = gasscf_full_rdm2_st(sp(s), sp(t), inter(s, t), p, r, u, v)
                    if (abs(g2) > 1.0D-15) acc = acc + g2*inter(s, t)%g4(q, r, u, v)
                  else
                    g2 = gasscf_full_rdm2_st(sp(t), sp(s), inter(t, s), u, v, p, r)
                    if (abs(g2) > 1.0D-15) acc = acc + g2*inter(t, s)%g4(u, v, q, r)
                  end if
                end do
              end do
            end do
          end do

          sp(s)%fockGen(p, q) = acc
        end do
      end do

      !! Non-redundant pairs: strictly different GAS/core/virtual subspaces
      do p = 1, nO
        do q = p + 1, nO
          if (sp(s)%subspaceID(p) == sp(s)%subspaceID(q)) cycle
          !! With C_new = C exp(K), dC_p/dK_pq = -C_q.
          gij = 2.0_8*(sp(s)%fockGen(q, p) - sp(s)%fockGen(p, q))
          sp(s)%gradOrb(p, q) = gij
          sp(s)%gradOrb(q, p) = -gij
          if (abs(gij) > maxGrad) maxGrad = abs(gij)
        end do
      end do
    end do
  end subroutine gasscf_compute_fock_and_gradient

  !!---------------------------------------------------------------------------
  !! Diagonal orbital Hessian + level-shifted Newton step kappa_{pq}
  !!---------------------------------------------------------------------------
  subroutine gasscf_inverse_curvature(s, nSp, sp, inter, levelShift, inverseDiag)
    implicit none
    integer, intent(in) :: s, nSp
    type(GASSpeciesData), intent(in) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(in) :: levelShift
    real(8), intent(out) :: inverseDiag(sp(s)%nOrb, sp(s)%nOrb)

    integer :: p, q, t, r, nO, nOt
    real(8) :: fInact(sp(s)%nOrb), hDiag, dP, dQ, stepVal

    nO = sp(s)%nOrb
    inverseDiag = 0.0_8

    !! Inactive+active effective diagonal Fock estimate for preconditioner
    do p = 1, nO
      fInact(p) = sp(s)%hMO(p, p)
      do r = 1, sp(s)%nCore + sp(s)%nAct
        if (sp(s)%isBoson) then
          fInact(p) = fInact(p) + sp(s)%rdm1SA(r, r)*(sp(s)%g4(p, p, r, r) + sp(s)%g4(p, r, r, p))
        else
          fInact(p) = fInact(p) + sp(s)%rdm1SA(r, r)*(sp(s)%g4(p, p, r, r) - sp(s)%g4(p, r, r, p))
        end if
      end do
      do t = 1, nSp
        if (t == s) cycle
        nOt = sp(t)%nCore + sp(t)%nAct
        do r = 1, nOt
          if (s < t) then
            fInact(p) = fInact(p) + sp(t)%rdm1SA(r, r)*inter(s, t)%g4(p, p, r, r)
          else
            fInact(p) = fInact(p) + sp(t)%rdm1SA(r, r)*inter(t, s)%g4(r, r, p, p)
          end if
        end do
      end do
    end do

    do p = 1, nO
      do q = p + 1, nO
        if (sp(s)%subspaceID(p) == sp(s)%subspaceID(q)) cycle
        dP = sp(s)%rdm1SA(p, p)
        dQ = sp(s)%rdm1SA(q, q)
        hDiag = 2.0_8*((dP - dQ)*(fInact(q) - fInact(p)))
        hDiag = max(1e-5_8, abs(hDiag))
        hDiag = hDiag + levelShift
        stepVal = 1.0_8/hDiag
        inverseDiag(p, q) = stepVal
        inverseDiag(q, p) = stepVal
      end do
    end do

  end subroutine gasscf_inverse_curvature

  ! L-BFGS in the non-redundant orbital rotation coordinates. The
  ! diagonal curvature supplies a positive initial inverse Hessian.
  subroutine gasscf_bfgs_step(nSp, sp, inter, levelShift, history)
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(in) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(in) :: levelShift
    type(GASOrbitalHistory), intent(inout) :: history
    integer :: s, n, k
    integer(8) :: first, last, count
    real(8), allocatable :: grad(:), diagonal(:), work(:), block(:, :)
    real(8) :: curvature, coefficient(GAS_BFGS_HISTORY), radius

    count = sum(int(sp%nOrb, 8)**2)
    allocate (grad(count), diagonal(count), work(count))
    first = 1
    do s = 1, nSp
      n = sp(s)%nOrb
      last = first + int(n, 8)*n - 1
      allocate (block(n, n))
      call gasscf_inverse_curvature(s, nSp, sp, inter, levelShift, block)
      diagonal(first:last) = reshape(block, [int(n, 8)*n])
      grad(first:last) = reshape(sp(s)%gradOrb, [int(n, 8)*n])
      deallocate (block)
      first = last + 1
    end do

    if (.not. allocated(history%step)) then
      allocate (history%step(count), history%gradient(count))
      allocate (history%steps(count, GAS_BFGS_HISTORY), history%differences(count, GAS_BFGS_HISTORY))
    else
      work = grad - history%gradient
      curvature = dot_product(history%step, work)
      if (curvature > 1.0e-10_8*norm2(history%step)*norm2(work)) then
        if (history%count == GAS_BFGS_HISTORY) then
          history%count = history%count - 1
          history%steps(:, :history%count) = history%steps(:, 2:)
          history%differences(:, :history%count) = history%differences(:, 2:)
          history%rho(:history%count) = history%rho(2:)
        end if
        history%count = history%count + 1
        k = history%count
        history%steps(:, k) = history%step
        history%differences(:, k) = work
        history%rho(k) = 1.0_8/curvature
      else
        history%count = 0
      end if
    end if

    work = grad
    do k = history%count, 1, -1
      coefficient(k) = history%rho(k)*dot_product(history%steps(:, k), work)
      work = work - coefficient(k)*history%differences(:, k)
    end do
    work = diagonal*work
    do k = 1, history%count
      work = work + (coefficient(k) - history%rho(k)*dot_product(history%differences(:, k), work))*history%steps(:, k)
    end do
    if (dot_product(grad, work) <= 0.0_8) then
      history%count = 0
      work = diagonal*grad
    end if
    history%gradient = grad
    radius = maxval(abs(work))
    history%step = -work / max(1.0_8, radius/0.20_8)
  end subroutine gasscf_bfgs_step

  subroutine gasscf_rotate_orbitals(nSp, sp, inter, step)
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(inout) :: inter(nSp, nSp)
    real(8), intent(in) :: step(:)
    real(8), allocatable :: rotation(:, :)
    integer :: s, n
    integer(8) :: first, last

    first = 1
    do s = 1, nSp
      n = sp(s)%nOrb
      last = first + int(n, 8)*n - 1
      if (any(step(first:last) /= 0.0_8)) then
        allocate (rotation(n, n))
        call gasscf_skew_exp(n, reshape(step(first:last), [n,n]), rotation)
        sp(s)%U = matmul(sp(s)%U, rotation)
        call gasscf_orthonormalize(n, sp(s)%U)
        sp(s)%C = matmul(sp(s)%C0, sp(s)%U)
        call gasscf_transform_g4_step(nSp, sp, inter, s, rotation)
        deallocate (rotation)
      end if
      first = last + 1
    end do
  end subroutine gasscf_rotate_orbitals

  !!---------------------------------------------------------------------------
  !! Skew-symmetric matrix exponential U = exp(K) via scaling and squaring
  !!---------------------------------------------------------------------------
  subroutine gasscf_skew_exp(n, K, U)
    implicit none
    integer, intent(in) :: n
    real(8), intent(in) :: K(n, n)
    real(8), intent(out) :: U(n, n)

    integer :: i, mPow, sSq
    real(8) :: nrm, invS
    real(8) :: A(n, n), term(n, n), tmp(n, n)

    nrm = maxval(abs(K))*real(n, 8)
    sSq = 0
    invS = 1.0_8
    do while (nrm*invS > 0.1_8 .and. sSq < 12)
      sSq = sSq + 1
      invS = invS*0.5_8
    end do

    A = K*invS
    U = 0.0_8
    term = 0.0_8
    do i = 1, n
      U(i, i) = 1.0_8
      term(i, i) = 1.0_8
    end do
    do mPow = 1, 10
      term = matmul(term, A)/real(mPow, 8)
      U = U + term
      if (maxval(abs(term)) < 1.0D-16) exit
    end do
    do i = 1, sSq
      tmp = matmul(U, U)
      U = tmp
    end do
    call gasscf_orthonormalize(n, U)
  end subroutine gasscf_skew_exp

  !!---------------------------------------------------------------------------
  !! Symmetric Lowdin re-orthonormalization of U (U^T U = I)
  !!---------------------------------------------------------------------------
  subroutine gasscf_orthonormalize(n, U)
    implicit none
    integer, intent(in) :: n
    real(8), intent(inout) :: U(n, n)
    real(8) :: S(n, n), evals(n), work(max(1, 3*n - 1)), invSqrt(n, n)
    integer :: i, info

    S = matmul(transpose(U), U)
    call dsyev("V", "U", n, S, n, evals, work, size(work), info)
    if (info /= 0) return
    invSqrt = 0.0_8
    do i = 1, n
      if (evals(i) > 1.0D-14) then
        invSqrt = invSqrt + (1.0_8/sqrt(evals(i)))*spread(S(:, i), 2, n)*spread(S(:, i), 1, n)
      end if
    end do
    U = matmul(U, invSqrt)
  end subroutine gasscf_orthonormalize

  subroutine gasscf_compute_virial(nSp, sp, eTot, totalKinetic, totalPotential, virial)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(in) :: sp(nSp)
    real(8), intent(in) :: eTot
    real(8), intent(out) :: totalKinetic, totalPotential, virial

    integer :: s, wfnUnit, mu, nu, nO
    character(50) :: wfnFile, arguments(2)
    type(Matrix) :: kinMat
    real(8), allocatable :: densAO(:, :)

    totalKinetic = 0.0_8
    wfnFile = "lowdin.wfn"
    wfnUnit = 20
    open (unit=wfnUnit, file=trim(wfnFile), status="old", form="unformatted")
    do s = 1, nSp
      nO = sp(s)%nOrb
      arguments(2) = sp(s)%name
      arguments(1) = "KINETIC"
      kinMat = Matrix_getFromFile(unit=wfnUnit, rows=int(nO, 8), columns=int(nO, 8), binary=.true., arguments=arguments)
      allocate (densAO(nO, nO))
      densAO = matmul(sp(s)%C, matmul(sp(s)%rdm1SA, transpose(sp(s)%C)))
      do mu = 1, nO
        do nu = 1, nO
          totalKinetic = totalKinetic + densAO(mu, nu)*kinMat%values(mu, nu)
        end do
      end do
      deallocate (densAO)
      call Matrix_destructor(kinMat)
    end do
    close (wfnUnit)

    totalPotential = eTot - totalKinetic
    if (abs(totalKinetic) > 1.0D-14) then
      virial = -(totalPotential/totalKinetic)
    else
      virial = 2.0_8
    end if
  end subroutine gasscf_compute_virial

  !!---------------------------------------------------------------------------
  !! Persist updated MOs, natural orbitals, Matrices.ci, and lowdin.gasscf
  !!---------------------------------------------------------------------------
  !!---------------------------------------------------------------------------
  !! Full-space 2-RDM elements of one root (closed core reconstructed around the active tensor)
  !!---------------------------------------------------------------------------
  real(8) function gasscf_root_rdm2_ss(spS, gam, act, p, r, u, v) result(val)
    implicit none
    type(GASSpeciesData), intent(in) :: spS
    real(8), intent(in) :: gam(:, :), act(:, :, :, :)
    integer, intent(in) :: p, r, u, v
    integer :: nc
    real(8) :: pf

    val = 0.0_8
    nc = spS%nCore
    if (p > nc + spS%nAct .or. r > nc + spS%nAct .or. u > nc + spS%nAct .or. v > nc + spS%nAct) return
    pf = merge(1.0_8, -1.0_8, spS%isBoson)

    if (p <= nc .and. r <= nc .and. u <= nc .and. v <= nc) then
      if (p == r .and. p == u .and. p == v) return
      if (p == r .and. u == v) val = val + 1.0_8
      if (p == v .and. u == r) val = val + pf
    else if (p <= nc .and. r <= nc .and. u > nc .and. v > nc) then
      if (p == r) val = gam(u, v)
    else if (u <= nc .and. v <= nc .and. p > nc .and. r > nc) then
      if (u == v) val = gam(p, r)
    else if (p <= nc .and. v <= nc .and. r > nc .and. u > nc) then
      if (p == v) val = pf*gam(u, r)
    else if (r <= nc .and. u <= nc .and. p > nc .and. v > nc) then
      if (r == u) val = pf*gam(p, v)
    else if (p > nc .and. r > nc .and. u > nc .and. v > nc) then
      val = act(p - nc, r - nc, u - nc, v - nc)
    end if
  end function gasscf_root_rdm2_ss

  real(8) function gasscf_root_rdm2_st(spS, spT, gamS, gamT, act, p, r, u, v) result(val)
    implicit none
    type(GASSpeciesData), intent(in) :: spS, spT
    real(8), intent(in) :: gamS(:, :), gamT(:, :), act(:, :, :, :)
    integer, intent(in) :: p, r, u, v
    integer :: ncs, nct

    val = 0.0_8
    ncs = spS%nCore
    nct = spT%nCore
    if (p > ncs + spS%nAct .or. r > ncs + spS%nAct) return
    if (u > nct + spT%nAct .or. v > nct + spT%nAct) return

    if (p <= ncs .and. r <= ncs .and. u <= nct .and. v <= nct) then
      if (p == r .and. u == v) val = 1.0_8
    else if (p <= ncs .and. r <= ncs .and. u > nct .and. v > nct) then
      if (p == r) val = gamT(u, v)
    else if (u <= nct .and. v <= nct .and. p > ncs .and. r > ncs) then
      if (u == v) val = gamS(p, r)
    else if (p > ncs .and. r > ncs .and. u > nct .and. v > nct) then
      val = act(p - ncs, r - ncs, u - nct, v - nct)
    end if
  end function gasscf_root_rdm2_st

  !!---------------------------------------------------------------------------
  !! Decomposition of every root energy into the terms of the AIM export manifest:
  !!   E_root = vnn + sum_s (T_s + V_s + X_s) + sum_s E_ss + sum_{s<t} E_st
  !! with T the kinetic, V the fixed-charge attraction and X the remaining one-body energy
  !! (external potential and field terms) of species s, E_ss the same-species pair energy and
  !! E_st the species-pair energy. residual = sum - root energy.
  !!---------------------------------------------------------------------------
  subroutine gasscf_root_energy_terms(nSp, sp, inter, vnn, nRoots, evals, oneBody, pairE, residual)
    implicit none
    integer, intent(in) :: nSp, nRoots
    type(GASSpeciesData), intent(in) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(in) :: vnn, evals(nRoots)
    real(8), intent(out) :: oneBody(nSp, 3, nRoots), pairE(nSp, nSp, nRoots), residual(nRoots)

    integer :: s, t, root, nO, wfnUnit, p, q, u, v, nOccS, nOccT
    character(50) :: arguments(2)
    type(Matrix) :: kinMat, attMat
    real(8), allocatable :: kinMO(:, :, :), attMO(:, :, :)
    real(8) :: acc, tot

    oneBody = 0.0_8
    pairE = 0.0_8
    residual = 0.0_8

    wfnUnit = 20
    open (unit=wfnUnit, file="lowdin.wfn", status="old", form="unformatted")
    do s = 1, nSp
      nO = sp(s)%nOrb
      if (.not. allocated(kinMO)) allocate (kinMO(maxval(sp(:)%nOrb), maxval(sp(:)%nOrb), nSp), &
                                            attMO(maxval(sp(:)%nOrb), maxval(sp(:)%nOrb), nSp))
      arguments(2) = sp(s)%name
      arguments(1) = "KINETIC"
      kinMat = Matrix_getFromFile(unit=wfnUnit, rows=int(nO, 8), columns=int(nO, 8), binary=.true., arguments=arguments)
      kinMO(1:nO, 1:nO, s) = matmul(transpose(sp(s)%C), matmul(kinMat%values, sp(s)%C))
      call Matrix_destructor(kinMat)
      arguments(1) = "ATTRACTION"
      attMat = Matrix_getFromFile(unit=wfnUnit, rows=int(nO, 8), columns=int(nO, 8), binary=.true., arguments=arguments)
      attMO(1:nO, 1:nO, s) = matmul(transpose(sp(s)%C), matmul(attMat%values, sp(s)%C))
      call Matrix_destructor(attMat)
    end do
    close (wfnUnit)

    do root = 1, nRoots
      do s = 1, nSp
        nO = sp(s)%nOrb
        nOccS = sp(s)%nCore + sp(s)%nAct
        oneBody(s, 1, root) = sum(kinMO(1:nO, 1:nO, s)*sp(s)%rdm1State(:, :, root))
        oneBody(s, 2, root) = sum(attMO(1:nO, 1:nO, s)*sp(s)%rdm1State(:, :, root))
        oneBody(s, 3, root) = sum(sp(s)%hMO*sp(s)%rdm1State(:, :, root)) - oneBody(s, 1, root) - oneBody(s, 2, root)

        acc = 0.0_8
        do u = 1, nOccS
          do v = 1, nOccS
            do q = 1, nOccS
              do p = 1, nOccS
                acc = acc + sp(s)%g4(p, q, u, v)* &
                      gasscf_root_rdm2_ss(sp(s), sp(s)%rdm1State(:, :, root), sp(s)%rdm2ActState(:, :, :, :, root), p, q, u, v)
              end do
            end do
          end do
        end do
        pairE(s, s, root) = 0.5_8*acc

        do t = s + 1, nSp
          nOccT = sp(t)%nCore + sp(t)%nAct
          acc = 0.0_8
          do v = 1, nOccT
            do u = 1, nOccT
              do q = 1, nOccS
                do p = 1, nOccS
                  acc = acc + inter(s, t)%g4(p, q, u, v)* &
                        gasscf_root_rdm2_st(sp(s), sp(t), sp(s)%rdm1State(:, :, root), sp(t)%rdm1State(:, :, root), &
                                            inter(s, t)%rdm2ActState(:, :, :, :, root), p, q, u, v)
                end do
              end do
            end do
          end do
          pairE(s, t, root) = acc
        end do
      end do

      tot = vnn + sum(oneBody(:, :, root)) + sum(pairE(:, :, root))
      residual(root) = tot - evals(root)
    end do
    deallocate (kinMO, attMO)
  end subroutine gasscf_root_energy_terms

  subroutine gasscf_save_outputs(nSp, sp, inter, nRoots, targetRoot, weights, evals, eSA, virial, converged, nIter, &
                                 vnn, termOne, termPair, termResidual)
    implicit none
    integer, intent(in) :: nSp, nRoots, targetRoot, nIter
    type(GASSpeciesData), intent(in) :: sp(nSp)
    type(GASInterData), intent(in) :: inter(nSp, nSp)
    real(8), intent(in) :: weights(nRoots), evals(nRoots), eSA, virial
    logical, intent(in) :: converged
    real(8), intent(in) :: vnn, termOne(nSp, 3, nRoots), termPair(nSp, nSp, nRoots), termResidual(nRoots)

    integer :: s, t, root, nO, ciUnit, gasUnit, i, j, wfnUnit
    character(100) :: ciFile
    character(50) :: arguments(2), auxStr
    type(Matrix) :: densAO, noMat, rdmMat
    type(Vector) :: occVec, evalVec
    real(8), allocatable :: work(:), eig(:), vec(:, :)
    integer :: info

    !! 1. Write <input>Matrices.ci for CalcProp & OutputBuilder compatibility
    ciUnit = 29
    ciFile = trim(CONTROL_instance%INPUT_FILE)//"Matrices.ci"
    open (unit=ciUnit, file=trim(ciFile), status="replace", form="formatted")

    do s = 1, nSp
      nO = sp(s)%nOrb
      do root = 1, nRoots
        call Matrix_constructor(densAO, int(nO, 8), int(nO, 8), 0.0_8)
        densAO%values = matmul(sp(s)%C, matmul(sp(s)%rdm1State(:, :, root), transpose(sp(s)%C)))
        write (auxStr, *) root
        arguments(2) = sp(s)%name
        arguments(1) = "DENSITYMATRIX"//trim(adjustl(auxStr))
        call Matrix_writeToFile(densAO, ciUnit, arguments=arguments)
        call Matrix_destructor(densAO)
      end do
    end do

    do root = 1, nRoots
      do s = 1, nSp
        nO = sp(s)%nOrb
        allocate (eig(nO), vec(nO, nO), work(max(1, 3*nO - 1)))
        vec = sp(s)%rdm1State(:, :, root)
        call dsyev("V", "U", nO, vec, nO, eig, work, size(work), info)

        call Vector_constructor(occVec, int(nO, 8), 0.0_8)
        call Matrix_constructor(noMat, int(nO, 8), int(nO, 8), 0.0_8)
        do i = 1, nO
          occVec%values(i) = eig(nO - i + 1)
          noMat%values(:, i) = matmul(sp(s)%C, vec(:, nO - i + 1))
        end do
        write (auxStr, *) root
        arguments(2) = sp(s)%name
        arguments(1) = "NATURALORBITALS"//trim(adjustl(auxStr))
        call Matrix_writeToFile(noMat, ciUnit, arguments=arguments)
        arguments(1) = "OCCUPATIONS"//trim(adjustl(auxStr))
        call Vector_writeToFile(occVec, ciUnit, arguments=arguments)
        call Matrix_destructor(noMat)
        call Vector_destructor(occVec)
        deallocate (eig, vec, work)
      end do
    end do
    close (ciUnit)

    !! 2. Write structured checkpoint with legacy target-root blocks followed by
    !!    versioned root-resolved 1-/2-RDM data for AIM archive consumers.
    gasUnit = 31
    open (unit=gasUnit, file="lowdin.gasscf", status="replace", form="unformatted")
    write (gasUnit) nSp, nRoots, targetRoot, nIter, converged
    write (gasUnit) eSA, virial
    write (gasUnit) weights(1:nRoots)
    write (gasUnit) evals(1:nRoots)
    do s = 1, nSp
      write (gasUnit) sp(s)%speciesID, sp(s)%nOrb, sp(s)%nCore, sp(s)%nAct, sp(s)%nVirt, sp(s)%nGAS
      write (gasUnit) sp(s)%gasOrb(1:sp(s)%nGAS), sp(s)%minOcc(1:sp(s)%nGAS), sp(s)%maxOcc(1:sp(s)%nGAS)
      write (gasUnit) sp(s)%C
      write (gasUnit) sp(s)%rdm1SA
      write (gasUnit) sp(s)%rdm1State(:, :, targetRoot)
      if (sp(s)%nAct > 0) then
        write (gasUnit) sp(s)%rdm2ActR1
      end if
    end do
    do s = 1, nSp
      do t = s + 1, nSp
        if (sp(s)%nAct > 0 .and. sp(t)%nAct > 0) then
          write (gasUnit) inter(s, t)%rdm2ActSA
          write (gasUnit) inter(s, t)%rdm2ActR1
        end if
      end do
    end do
    write (gasUnit) "AIMRDM01"
    write (gasUnit) 1
    do s = 1, nSp
      write (gasUnit) sp(s)%rdm1State(:, :, 1:nRoots)
    end do
    do s = 1, nSp
      if (sp(s)%nAct > 0) write (gasUnit) sp(s)%rdm2ActState(:, :, :, :, 1:nRoots)
    end do
    do s = 1, nSp
      do t = s + 1, nSp
        if (sp(s)%nAct > 0 .and. sp(t)%nAct > 0) then
          write (gasUnit) inter(s, t)%rdm2ActState(:, :, :, :, 1:nRoots)
        end if
      end do
    end do
    !! Versioned appendix: decomposition of every root energy (classical repulsion, then per species the
    !! kinetic, fixed-charge attraction and remaining one-body energies, then the pair energies:
    !! (s,s) same species, (s,t) s<t mixed) and the residual of their sum against the root energy.
    write (gasUnit) "AIMTERM1"
    write (gasUnit) 1
    write (gasUnit) vnn
    write (gasUnit) termOne(:, :, 1:nRoots)
    write (gasUnit) termPair(:, :, 1:nRoots)
    write (gasUnit) termResidual(1:nRoots)
    close (gasUnit)
  end subroutine gasscf_save_outputs

  subroutine gasscf_cleanup(nSp, sp, inter)
    implicit none
    integer, intent(in) :: nSp
    type(GASSpeciesData), intent(inout) :: sp(nSp)
    type(GASInterData), intent(inout) :: inter(nSp, nSp)
    integer :: s, t

    do s = 1, nSp
      if (allocated(sp(s)%subspaceID)) deallocate (sp(s)%subspaceID)
      if (allocated(sp(s)%stringsOcc)) deallocate (sp(s)%stringsOcc)
      if (allocated(sp(s)%hAO)) deallocate (sp(s)%hAO)
      if (allocated(sp(s)%hMO)) deallocate (sp(s)%hMO)
      if (allocated(sp(s)%C0)) deallocate (sp(s)%C0)
      if (allocated(sp(s)%C)) deallocate (sp(s)%C)
      if (allocated(sp(s)%U)) deallocate (sp(s)%U)
      if (allocated(sp(s)%heffAct)) deallocate (sp(s)%heffAct)
      if (allocated(sp(s)%rdm1SA)) deallocate (sp(s)%rdm1SA)
      if (allocated(sp(s)%rdm1State)) deallocate (sp(s)%rdm1State)
      if (allocated(sp(s)%rdm2Act)) deallocate (sp(s)%rdm2Act)
      if (allocated(sp(s)%rdm2ActR1)) deallocate (sp(s)%rdm2ActR1)
      if (allocated(sp(s)%rdm2ActState)) deallocate (sp(s)%rdm2ActState)
      if (allocated(sp(s)%fockGen)) deallocate (sp(s)%fockGen)
      if (allocated(sp(s)%gradOrb)) deallocate (sp(s)%gradOrb)
      if (allocated(sp(s)%g4)) deallocate (sp(s)%g4)
      do t = s + 1, nSp
        if (allocated(inter(s, t)%g4)) deallocate (inter(s, t)%g4)
        if (allocated(inter(s, t)%rdm2ActSA)) deallocate (inter(s, t)%rdm2ActSA)
        if (allocated(inter(s, t)%rdm2ActR1)) deallocate (inter(s, t)%rdm2ActR1)
        if (allocated(inter(s, t)%rdm2ActState)) deallocate (inter(s, t)%rdm2ActState)
      end do
    end do
  end subroutine gasscf_cleanup

end module GASSCF_
