! Copyright (C) 2026 Eric C. Brown
! Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE).
!>
!! @brief Native energy ledger of an exported state (proposed layout AIM-MC-EXPORT-1).
!!
!! The ledger holds the total energy of the exported state at two grains:
!!   - components: the finest table the host evaluates, one entry per
!!     (class, species A, species B); electrons are the single aggregated
!!     operator species 1;
!!   - terms: the manifest in the DIRAC contract of AIM-WFX-3.0
!!     (<AIM Native Energy Terms>): `nuclear_repulsion`, `one_electron` and
!!     `two_electron` are the names `aim verify --audit` compares, every other
!!     name is a host term AIM does not evaluate and is reported by name.
!!
!! Two identities are checked before anything is written and a ledger that fails
!! either one is marked failed (the caller refuses the export, nothing is
!! rescaled):
!!   (1) the components sum to the native total energy;
!!   (2) the manifest terms sum to the components.
!!
module AimEnergyTerms_
  implicit none
  private

  !! Names are limited to 31 characters and a manifest to 32 terms by the
  !! manifest parser of AIM 4541497 (a longer one is dropped silently there).
  integer, parameter, public :: AIM_TERM_NAME_LEN = 31
  integer, parameter, public :: AIM_TERM_PARSER_CAP = 32

  !! Identity tolerances (hartree, scaled by max(1,|E|)).
  real(8), parameter, public :: AIM_TERM_TOL_TOTAL = 1.0D-10
  real(8), parameter, public :: AIM_TERM_TOL_TERMS = 1.0D-11

  type, public :: AimEnergyComponent
    character(24) :: class = ""
    integer :: speciesA = 0
    integer :: speciesB = 0
    real(8) :: value = 0.0_8
  end type AimEnergyComponent

  type, public :: AimEnergyTerm
    character(AIM_TERM_NAME_LEN) :: name = ""
    real(8) :: value = 0.0_8
  end type AimEnergyTerm

  type, public :: AimEnergyLedger
    logical :: present = .false.
    logical :: failed = .false.
    logical :: exceedsParserCap = .false.
    character(31) :: stateTag = "SCF"
    character(255) :: identity = ""
    character(256) :: status = "not evaluated"
    real(8) :: total = 0.0_8
    real(8) :: sumComponents = 0.0_8
    real(8) :: sumTerms = 0.0_8
    integer :: nComponents = 0
    type(AimEnergyComponent), allocatable :: components(:)
    integer :: nTerms = 0
    type(AimEnergyTerm), allocatable :: terms(:)
  end type AimEnergyLedger

  public :: &
    AimEnergyTerms_reset, &
    AimEnergyTerms_add, &
    AimEnergyTerms_finish

contains

  subroutine AimEnergyTerms_reset(ledger)
    implicit none
    type(AimEnergyLedger), intent(inout) :: ledger
    if (allocated(ledger%components)) deallocate (ledger%components)
    if (allocated(ledger%terms)) deallocate (ledger%terms)
    ledger%present = .false.
    ledger%failed = .false.
    ledger%exceedsParserCap = .false.
    ledger%stateTag = "SCF"
    ledger%identity = ""
    ledger%status = "not evaluated"
    ledger%total = 0.0_8
    ledger%sumComponents = 0.0_8
    ledger%sumTerms = 0.0_8
    ledger%nComponents = 0
    ledger%nTerms = 0
    allocate (ledger%components(16))
  end subroutine AimEnergyTerms_reset

  !> Accumulate one contribution; entries with the same (class, A, B) are summed.
  !! Pair classes are stored with A <= B.
  subroutine AimEnergyTerms_add(ledger, class, speciesA, speciesB, value)
    implicit none
    type(AimEnergyLedger), intent(inout) :: ledger
    character(*), intent(in) :: class
    integer, intent(in) :: speciesA, speciesB
    real(8), intent(in) :: value

    integer :: i, a, b
    type(AimEnergyComponent), allocatable :: grown(:)

    a = min(speciesA, speciesB)
    b = max(speciesA, speciesB)
    if (speciesA == 0 .or. speciesB == 0) then
      a = max(speciesA, speciesB)
      b = 0
    end if
    if (.not. allocated(ledger%components)) allocate (ledger%components(16))
    do i = 1, ledger%nComponents
      if (trim(ledger%components(i)%class) == trim(class) .and. &
          ledger%components(i)%speciesA == a .and. ledger%components(i)%speciesB == b) then
        ledger%components(i)%value = ledger%components(i)%value + value
        return
      end if
    end do
    if (ledger%nComponents == size(ledger%components)) then
      allocate (grown(2*size(ledger%components)))
      grown(1:ledger%nComponents) = ledger%components(1:ledger%nComponents)
      call move_alloc(grown, ledger%components)
    end if
    ledger%nComponents = ledger%nComponents + 1
    ledger%components(ledger%nComponents)%class = class
    ledger%components(ledger%nComponents)%speciesA = a
    ledger%components(ledger%nComponents)%speciesB = b
    ledger%components(ledger%nComponents)%value = value
  end subroutine AimEnergyTerms_add

  real(8) function component(ledger, class, a, b) result(v)
    implicit none
    type(AimEnergyLedger), intent(in) :: ledger
    character(*), intent(in) :: class
    integer, intent(in) :: a, b
    integer :: i, lo, hi
    v = 0.0_8
    lo = min(a, b)
    hi = max(a, b)
    if (a == 0 .or. b == 0) then
      lo = max(a, b)
      hi = 0
    end if
    do i = 1, ledger%nComponents
      if (trim(ledger%components(i)%class) == trim(class) .and. &
          ledger%components(i)%speciesA == lo .and. ledger%components(i)%speciesB == hi) then
        v = v + ledger%components(i)%value
      end if
    end do
  end function component

  subroutine addTerm(ledger, nameIn, value, ok)
    implicit none
    type(AimEnergyLedger), intent(inout) :: ledger
    character(*), intent(in) :: nameIn
    real(8), intent(in) :: value
    logical, intent(inout) :: ok

    if (value == 0.0_8) return
    if (len_trim(nameIn) > AIM_TERM_NAME_LEN) then
      ok = .false.
      write (ledger%status, '(A)') "term name longer than 31 characters: "//trim(nameIn)
      return
    end if
    ledger%nTerms = ledger%nTerms + 1
    ledger%terms(ledger%nTerms)%name = trim(nameIn)
    ledger%terms(ledger%nTerms)%value = value
  end subroutine addTerm

  character(8) function token(k) result(t)
    implicit none
    integer, intent(in) :: k
    write (t, '("s",I0)') k
  end function token

  !> Build the manifest from the components and run the two identities.
  !! opIsElectron(k): operator species k is the aggregated electron species.
  !! opParticles(k): particle count of species k.
  !! kineticModifier: a modifier of the kinetic operator is active, so the
  !!   electron kinetic and attraction are not reported under `one_electron`.
  subroutine AimEnergyTerms_finish(ledger, total, nOp, opIsElectron, opParticles, kineticModifier, stateTag)
    implicit none
    type(AimEnergyLedger), intent(inout) :: ledger
    real(8), intent(in) :: total
    integer, intent(in) :: nOp
    logical, intent(in) :: opIsElectron(nOp)
    real(8), intent(in) :: opParticles(nOp)
    logical, intent(in) :: kineticModifier
    character(*), intent(in) :: stateTag

    integer :: q, r, e, nMax
    real(8) :: v, vj, vk, scale
    logical :: ok, hasRemainderOnly
    character(64) :: nm

    ledger%present = .false.
    ledger%failed = .false.
    ledger%stateTag = stateTag
    ledger%total = total
    ledger%nTerms = 0
    if (allocated(ledger%terms)) deallocate (ledger%terms)

    scale = max(1.0_8, abs(total))
    ledger%sumComponents = sum(ledger%components(1:ledger%nComponents)%value)
    if (.not. (abs(ledger%sumComponents - total) <= AIM_TERM_TOL_TOTAL*scale)) then
      ledger%failed = .true.
      write (ledger%status, '(A,ES12.4,A,ES12.4,A,ES10.2,A)') &
        "named energy components sum to ", ledger%sumComponents, " but the native total is ", total, &
        " (difference ", ledger%sumComponents - total, "): an operator term is not accounted for"
      return
    end if

    nMax = 8 + 8*nOp + 4*nOp*nOp
    allocate (ledger%terms(nMax))
    ok = .true.
    e = 0
    do q = 1, nOp
      if (opIsElectron(q)) e = q
    end do

    call addTerm(ledger, "nuclear_repulsion", component(ledger, "CLASSICAL_REPULSION", 0, 0), ok)

    if (e > 0) then
      if (kineticModifier) then
        call addTerm(ledger, "kinetic_"//trim(token(e)), component(ledger, "KINETIC", e, 0), ok)
        call addTerm(ledger, "fixed_"//trim(token(e)), component(ledger, "FIXED_ATTRACTION", e, 0), ok)
      else
        call addTerm(ledger, "one_electron", component(ledger, "KINETIC", e, 0) + &
                     component(ledger, "FIXED_ATTRACTION", e, 0), ok)
      end if
      hasRemainderOnly = component(ledger, "TWO_BODY_REMAINDER", 0, 0) /= 0.0_8 .and. nOp == 1
      v = component(ledger, "COULOMB", e, e) + component(ledger, "EXCHANGE", e, 0) + &
          component(ledger, "PAIR", e, e)
      if (hasRemainderOnly) v = v + component(ledger, "TWO_BODY_REMAINDER", 0, 0)
      call addTerm(ledger, "two_electron", v, ok)
      call addTerm(ledger, "exchange_correlation", component(ledger, "XC", e, e), ok)
    end if

    do q = 1, nOp
      if (opIsElectron(q)) cycle
      call addTerm(ledger, "kinetic_"//trim(token(q)), component(ledger, "KINETIC", q, 0), ok)
      call addTerm(ledger, "fixed_"//trim(token(q)), component(ledger, "FIXED_ATTRACTION", q, 0), ok)
      vj = component(ledger, "COULOMB", q, q)
      vk = component(ledger, "EXCHANGE", q, 0)
      !! The same-species Hartree and exchange energies of a one-particle species cancel
      !! (self-interaction); they stay in the component table.
      if (.not. (opParticles(q) <= 1.5_8 .and. abs(vj + vk) <= 1.0D-12*max(1.0_8, abs(vj)))) then
        call addTerm(ledger, "coulomb_"//trim(token(q)), vj, ok)
        call addTerm(ledger, "exchange_"//trim(token(q)), vk, ok)
      end if
      call addTerm(ledger, "pair_"//trim(token(q)), component(ledger, "PAIR", q, q), ok)
      call addTerm(ledger, "xc_"//trim(token(q)), component(ledger, "XC", q, q), ok)
      if (e > 0) then
        nm = "coulomb_"//trim(token(e))//"_"//trim(token(q))
        call addTerm(ledger, nm, component(ledger, "COULOMB", e, q), ok)
        nm = "pair_"//trim(token(e))//"_"//trim(token(q))
        call addTerm(ledger, nm, component(ledger, "PAIR", e, q), ok)
        nm = "epc_"//trim(token(e))//"_"//trim(token(q))
        call addTerm(ledger, nm, component(ledger, "XC", e, q), ok)
      end if
      do r = q + 1, nOp
        if (opIsElectron(r)) cycle
        nm = "coulomb_"//trim(token(q))//"_"//trim(token(r))
        call addTerm(ledger, nm, component(ledger, "COULOMB", q, r), ok)
        nm = "pair_"//trim(token(q))//"_"//trim(token(r))
        call addTerm(ledger, nm, component(ledger, "PAIR", q, r), ok)
        nm = "epc_"//trim(token(q))//"_"//trim(token(r))
        call addTerm(ledger, nm, component(ledger, "XC", q, r), ok)
      end do
    end do

    v = 0.0_8
    do q = 1, nOp
      v = v + component(ledger, "EXTERNAL", q, 0)
    end do
    !! What is left of Hcore after kinetic energy and fixed-charge attraction. Without an
    !! external potential that is only rounding, which is not a term of the energy.
    if (abs(v) > AIM_TERM_TOL_TERMS*scale) call addTerm(ledger, "external_potential", v, ok)

    v = component(ledger, "COSMO3", 0, 0)
    do q = 1, nOp
      v = v + component(ledger, "COSMO", q, 0)
    end do
    call addTerm(ledger, "cosmo", v, ok)

    if (.not. (nOp == 1 .and. e == 1)) then
      call addTerm(ledger, "two_body_remainder", component(ledger, "TWO_BODY_REMAINDER", 0, 0), ok)
    end if

    if (.not. ok) then
      ledger%failed = .true.
      return
    end if

    ledger%sumTerms = 0.0_8
    do q = 1, ledger%nTerms
      ledger%sumTerms = ledger%sumTerms + ledger%terms(q)%value
    end do
    if (.not. (abs(ledger%sumTerms - ledger%sumComponents) <= AIM_TERM_TOL_TERMS*scale)) then
      ledger%failed = .true.
      write (ledger%status, '(A,ES12.4,A,ES12.4,A,ES10.2,A)') &
        "manifest terms sum to ", ledger%sumTerms, " but the component table sums to ", ledger%sumComponents, &
        " (difference ", ledger%sumTerms - ledger%sumComponents, ")"
      return
    end if

    ledger%nTerms = ledger%nTerms + 1
    ledger%terms(ledger%nTerms)%name = "total"
    ledger%terms(ledger%nTerms)%value = total
    ledger%exceedsParserCap = ledger%nTerms > AIM_TERM_PARSER_CAP
    !! at most 255 characters: the manifest parser of AIM keeps no more
    ledger%identity = "total = nuclear_repulsion + one_electron + two_electron + exchange_correlation + "// &
                      "kinetic_s<q> + fixed_s<q> + coulomb_* + exchange_s<q> + pair_* + xc_s<q> + epc_* + "// &
                      "external_potential + cosmo + two_body_remainder; s<k> = row k of the operator table"
    ledger%present = .true.
    if (ledger%exceedsParserCap) then
      write (ledger%status, '(A,I0,A,I0,A)') "complete; the manifest has ", ledger%nTerms, " terms, more than the ", &
        AIM_TERM_PARSER_CAP, " that the manifest parser of AIM 4541497 reads (it then drops the whole block)"
    else
      ledger%status = "complete"
    end if
  end subroutine AimEnergyTerms_finish

end module AimEnergyTerms_
