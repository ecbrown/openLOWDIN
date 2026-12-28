! Copyright (C) 2026 Eric C. Brown
! Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE).
!>
!! @brief One orthonormal spatial orbital set for spin-resolved electrons (AIM export).
!!
!! Only LAPACK is needed here, so test/OrbitalSet.AIM.py compiles this file on its own.
module AimOrbitalSet_
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  !> Largest deviation from S-orthonormality accepted in an input or exported orbital set
  real(8), parameter :: gramTolerance = 1.0D-8
  !> Largest part of the spin orbital sets that may fall outside the exported span
  real(8), parameter :: projectionTolerance = 1.0D-9
  !> S-norm below which what is left of a beta orbital counts as already inside the span.
  !! The residual vectors are known to about 1.0D-15, and the directions left out add at most
  !! sqrt(nB)*rankTolerance to the projection residual, far below projectionTolerance.
  real(8), parameter :: rankTolerance = 1.0D-11

  public :: aim_common_orbital_set

contains

  !> One S-orthonormal set of natural orbitals of the spin-summed density, spanning the closed
  !! span of the alpha and beta orbitals (alpha orbitals plus the S-orthogonalised residual of
  !! the beta orbitals; no occupation cutoff). TA/TB carry each spin block into that set
  !! (T_s = U^T S C_s), so the spin blocks of any RDM can be transformed exactly.
  !! Refused: a spin set that is not finite and S-orthonormal, or an exported set that fails
  !! to be orthonormal or to contain both spin sets.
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

    integer :: nExtra, maxExtra, i, j, k, info, m0, pass
    real(8), allocatable :: Tab(:, :), R(:, :), SR(:, :), E(:, :), U0(:, :), D0(:, :), W(:, :)
    real(8), allocatable :: T0A(:, :), T0B(:, :), work(:), SE(:, :), Gm(:, :), res(:, :), Sres(:, :), mu(:)
    real(8), allocatable :: v(:), Sv(:), overlapRow(:), norm2S(:)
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

    !! 0. a spin set that is not orthonormal cannot be carried over with its occupations,
    !! whatever span is chosen
    call check_orbital_set("alpha", nAO, S, nA, CA, reason)
    if (reason /= "") return
    call check_orbital_set("beta", nAO, S, nB, CB, reason)
    if (reason /= "") return

    !! 1. closed span: the alpha set plus the S-orthogonalised residual of the beta set, by
    !! Gram-Schmidt with column pivoting. The rank is read off the residual norms themselves:
    !! the Gram matrix of the residuals gives its eigenvalues only to about machine epsilon
    !! times the largest one, so no threshold on them separates a small direction from rounding.
    nExtra = 0
    maxExtra = max(0, min(nB, nAO - nA))
    allocate (E(nAO, max(1, maxExtra)))
    E = 0.0_8
    if (maxExtra > 0) then
      allocate (R(nAO, nB), SR(nAO, nB), v(nAO), Sv(nAO), overlapRow(nB), norm2S(nB))
      R = CB
      do pass = 1, 2
        if (nA > 0) then
          allocate (Tab(nA, nB))
          Tab = matmul(transpose(CA), matmul(S, R))
          R = R - matmul(CA, Tab)
          deallocate (Tab)
        end if
      end do
      SR = matmul(S, R)
      !! every pass empties one column of R, so there are at most nB passes
      do while (nExtra < maxExtra)
        norm2S = sum(R*SR, dim=1)
        j = maxloc(norm2S, dim=1)
        if (.not. norm2S(j) > rankTolerance**2) exit
        v = R(:, j)
        R(:, j) = 0.0_8
        SR(:, j) = 0.0_8
        do pass = 1, 2
          Sv = matmul(S, v)
          if (nA > 0) v = v - matmul(CA, matmul(Sv, CA))
          if (nExtra > 0) v = v - matmul(E(:, 1:nExtra), matmul(Sv, E(:, 1:nExtra)))
        end do
        Sv = matmul(S, v)
        d = sqrt(max(0.0_8, dot_product(v, Sv)))
        if (.not. d > rankTolerance) cycle
        nExtra = nExtra + 1
        E(:, nExtra) = v/d
        Sv = Sv/d
        do pass = 1, 2
          overlapRow = matmul(Sv, R)
          do k = 1, nB
            R(:, k) = R(:, k) - E(:, nExtra)*overlapRow(k)
            SR(:, k) = SR(:, k) - Sv*overlapRow(k)
          end do
        end do
      end do
      deallocate (R, SR, v, Sv, overlapRow, norm2S)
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
    if (gramDeviation > gramTolerance) then
      write (reason, '(A,ES10.2)') "Gram deviation of the exported orbital set is ", gramDeviation
      return
    end if
    if (projectionResidual > projectionTolerance) then
      write (reason, '(A,ES10.2)') "an alpha or beta orbital set is not contained in the exported span (residual ", &
        projectionResidual
      return
    end if
    ok = .true.
  end subroutine aim_common_orbital_set

  !> Leaves reason empty when the n columns of C are finite and S-orthonormal.
  subroutine check_orbital_set(label, nAO, S, n, C, reason)
    implicit none
    character(*), intent(in) :: label
    integer, intent(in) :: nAO, n
    real(8), intent(in) :: S(nAO, nAO), C(nAO, n)
    character(*), intent(inout) :: reason
    real(8), allocatable :: Gm(:, :)
    real(8) :: deviation
    integer :: i

    if (n <= 0) return
    if (.not. all(ieee_is_finite(S)) .or. .not. all(ieee_is_finite(C))) then
      reason = "the overlap matrix or the "//label//" orbitals hold numbers that are not finite"
      return
    end if
    allocate (Gm(n, n))
    Gm = matmul(transpose(C), matmul(S, C))
    do i = 1, n
      Gm(i, i) = Gm(i, i) - 1.0_8
    end do
    deviation = maxval(abs(Gm))
    if (.not. deviation <= gramTolerance) then
      write (reason, '(3A,ES10.2,A)') "the ", label, " orbital set is not orthonormal in the overlap metric (deviation ", &
        deviation, ")"
    end if
  end subroutine check_orbital_set

end module AimOrbitalSet_
