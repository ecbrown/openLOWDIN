! Copyright (C) 2026 Eric C. Brown
! Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE).
!
! Driver of OrbitalSet.AIM.py: fixed synthetic orbital sets through the common orbital set of
! the AIM export. One line per failed case, then the number of failures.
program OrbitalSetAimCheck
  use AimOrbitalSet_
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  integer, parameter :: nAO = 6, nA = 5, nB = 4
  real(8) :: S(nAO, nAO), Q(nAO, nAO), CA(nAO, nA), CB(nAO, nB), bad(nAO, nA), badB(nAO, nB)
  integer :: i, j, k, pass, failures

  failures = 0
  do j = 1, nAO
    do i = 1, nAO
      S(i, j) = 0.3_8**abs(i - j)
    end do
  end do
  !! S-orthonormal columns by Gram-Schmidt of the unit vectors
  do j = 1, nAO
    Q(:, j) = 0.0_8
    Q(j, j) = 1.0_8
    do pass = 1, 2
      do k = 1, j - 1
        Q(:, j) = Q(:, j) - Q(:, k)*dot_product(Q(:, k), matmul(S, Q(:, j)))
      end do
    end do
    Q(:, j) = Q(:, j)/sqrt(dot_product(Q(:, j), matmul(S, Q(:, j))))
  end do
  CA = Q(:, 1:nA)

  !! the fourth beta orbital leaves the alpha span by the angle given; 1.0 is the OH radical's case
  call accepted("closed shell", beta(0.0_8), nA)
  call accepted("spin polarised", beta(1.0_8), nA + 1)
  call accepted("weakly spin polarised", beta(1.0D-7), nA + 1)
  call accepted("polarisation below rounding", beta(1.0D-13), nA)

  badB = beta(1.0_8)
  badB(:, 2) = 1.001_8*badB(:, 2)
  call refused("beta orbital not normalised", CA, badB, "beta orbital set is not orthonormal")
  badB = beta(1.0_8)
  badB(:, 4) = badB(:, 3)
  call refused("beta orbital repeated", CA, badB, "beta orbital set is not orthonormal")
  bad = CA
  bad(:, 1) = bad(:, 1) + 1.0D-3*bad(:, 2)
  call refused("alpha orbitals not orthogonal", bad, beta(1.0_8), "alpha orbital set is not orthonormal")
  badB = beta(1.0_8)
  badB(1, 1) = ieee_value(1.0_8, ieee_quiet_nan)
  call refused("beta orbital not finite", CA, badB, "not finite")

  write (*, '(A,I0)') "failures ", failures

contains

  function beta(theta) result(C)
    real(8), intent(in) :: theta
    real(8) :: C(nAO, nB)
    C(:, 1) = cos(0.3_8)*Q(:, 1) + sin(0.3_8)*Q(:, 2)
    C(:, 2) = -sin(0.3_8)*Q(:, 1) + cos(0.3_8)*Q(:, 2)
    C(:, 3) = cos(1.1_8)*Q(:, 3) + sin(1.1_8)*Q(:, 5)
    C(:, 4) = cos(theta)*Q(:, 4) + sin(theta)*Q(:, 6)
  end function beta

  subroutine accepted(label, C, expected)
    character(*), intent(in) :: label
    real(8), intent(in) :: C(nAO, nB)
    integer, intent(in) :: expected
    real(8), allocatable :: U(:, :), occ(:), TA(:, :), TB(:, :), G(:, :)
    real(8) :: gram, projection, occA(nA), occB(nB), worst
    character(255) :: reason
    logical :: ok
    integer :: m, n

    occA = 1.0_8
    occB = 1.0_8
    call aim_common_orbital_set(nAO, S, nA, CA, occA, nB, C, occB, m, U, occ, TA, TB, gram, projection, ok, reason)
    if (.not. ok) then
      call fail(label, "refused: "//trim(reason))
      return
    end if
    if (m /= expected) then
      call fail(label, "wrong number of orbitals")
      return
    end if
    G = matmul(transpose(U), matmul(S, U))
    do n = 1, m
      G(n, n) = G(n, n) - 1.0_8
    end do
    worst = maxval(abs(G))
    worst = max(worst, maxval(abs(CA - matmul(U, TA))), maxval(abs(C - matmul(U, TB))))
    if (.not. worst <= 1.0D-10) call fail(label, "the exported set does not hold the spin sets")
    if (.not. abs(sum(occ) - real(nA + nB, 8)) <= 1.0D-10) call fail(label, "the electron number changed")
  end subroutine accepted

  subroutine refused(label, C1, C2, words)
    character(*), intent(in) :: label, words
    real(8), intent(in) :: C1(nAO, nA), C2(nAO, nB)
    real(8), allocatable :: U(:, :), occ(:), TA(:, :), TB(:, :)
    real(8) :: gram, projection, occA(nA), occB(nB)
    character(255) :: reason
    logical :: ok
    integer :: m

    occA = 1.0_8
    occB = 1.0_8
    call aim_common_orbital_set(nAO, S, nA, C1, occA, nB, C2, occB, m, U, occ, TA, TB, gram, projection, ok, reason)
    if (ok) then
      call fail(label, "accepted")
    else if (index(reason, words) == 0) then
      call fail(label, "refused for another reason: "//trim(reason))
    end if
  end subroutine refused

  subroutine fail(label, what)
    character(*), intent(in) :: label, what
    failures = failures + 1
    write (*, '(4A)') "FAIL ", label, ": ", what
  end subroutine fail

end program OrbitalSetAimCheck
