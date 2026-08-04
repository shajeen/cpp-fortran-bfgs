module linalg
  ! BLAS-style linear algebra operations for the BFGS optimizer.
  ! These are pure Fortran alternatives to calling an external BLAS,
  ! keeping the build dependency-free beyond a Fortran compiler.
  !
  ! Interoperability note:
  !   All arrays use real(8) = double precision = C double = c_double.
  !   This ensures binary compatibility with C++ callers.
  !   Indexing is 1-based (Fortran convention) since these routines
  !   are never called directly from C++.

  implicit none
  private

  public :: ddot, dnrm2, daxpy, dscal, dcopy, matvec, outer_product_update
  public :: matvec_sym_update

contains

  ! ----------------------------------------------------------------
  ! scalar = dot(x, y)
  ! ----------------------------------------------------------------
  pure real(8) function ddot(n, x, y)
    integer, intent(in)  :: n
    real(8), intent(in)  :: x(n), y(n)
    integer :: i
    ddot = 0.0d0
    do i = 1, n
       ddot = ddot + x(i) * y(i)
    end do
  end function ddot

  ! ----------------------------------------------------------------
  ! scalar = ||x||_2
  ! ----------------------------------------------------------------
  pure real(8) function dnrm2(n, x)
    integer, intent(in)  :: n
    real(8), intent(in)  :: x(n)
    dnrm2 = sqrt(ddot(n, x, x))
  end function dnrm2

  ! ----------------------------------------------------------------
  ! y = alpha * x + y   (axpy = "alpha x plus y")
  ! ----------------------------------------------------------------
  pure subroutine daxpy(n, alpha, x, y)
    integer, intent(in)    :: n
    real(8), intent(in)    :: alpha, x(n)
    real(8), intent(inout) :: y(n)
    integer :: i
    do i = 1, n
       y(i) = alpha * x(i) + y(i)
    end do
  end subroutine daxpy

  ! ----------------------------------------------------------------
  ! x = alpha * x
  ! ----------------------------------------------------------------
  pure subroutine dscal(n, alpha, x)
    integer, intent(in)    :: n
    real(8), intent(in)    :: alpha
    real(8), intent(inout) :: x(n)
    integer :: i
    do i = 1, n
       x(i) = alpha * x(i)
    end do
  end subroutine dscal

  ! ----------------------------------------------------------------
  ! y = x   (vector copy)
  ! ----------------------------------------------------------------
  pure subroutine dcopy(n, x, y)
    integer, intent(in)  :: n
    real(8), intent(in)  :: x(n)
    real(8), intent(out) :: y(n)
    integer :: i
    do i = 1, n
       y(i) = x(i)
    end do
  end subroutine dcopy

  ! ----------------------------------------------------------------
  ! y = A * x   where A is an n x n matrix stored column-major.
  !
  ! Fortran stores 2D arrays column-major, so A(i,j) is at
  ! offset (j-1)*n + i in memory.  This is the dual of C's
  ! row-major layout: memory[A(i,j)] != memory[A[i][j]].
  !
  ! Since this routine stays entirely in Fortran, we use the
  ! natural column-major indexing.  C++ never touches A.
  ! ----------------------------------------------------------------
  pure subroutine matvec(n, A, x, y)
    integer, intent(in)  :: n
    real(8), intent(in)  :: A(n, n)   ! column-major
    real(8), intent(in)  :: x(n)
    real(8), intent(out) :: y(n)
    integer :: i, j
    y(:) = 0.0d0
    do j = 1, n
       do i = 1, n
          y(i) = y(i) + A(i, j) * x(j)
       end do
    end do
  end subroutine matvec

  ! ----------------------------------------------------------------
  ! Outer-product rank-1 update:
  !   A = A + alpha * u * v^T
  ! A is n x n, stored column-major.
  ! Used in the BFGS inverse-Hessian update.
  ! ----------------------------------------------------------------
  pure subroutine outer_product_update(n, alpha, u, v, A)
    integer, intent(in)    :: n
    real(8), intent(in)    :: alpha
    real(8), intent(in)    :: u(n), v(n)
    real(8), intent(inout) :: A(n, n)
    integer :: i, j
    do j = 1, n
       do i = 1, n
          A(i, j) = A(i, j) + alpha * u(i) * v(j)
       end do
    end do
  end subroutine outer_product_update

  ! ----------------------------------------------------------------
  ! S y m m e t r i c   r a n k - 2   u p d a t e   f o r   B F G S .
  !
  ! Computes:
  !   H' = (I - rho * s * y^T) * H * (I - rho * y * s^T) + rho * s * s^T
  !
  ! Equivalent to five rank-1 updates.  We do it in two passes
  ! to reduce temporary storage.
  ! ----------------------------------------------------------------
  pure subroutine matvec_sym_update(n, rho, s, y, H, work)
    integer, intent(in)    :: n
    real(8), intent(in)    :: rho
    real(8), intent(in)    :: s(n), y(n)
    real(8), intent(inout) :: H(n, n)
    real(8), intent(out)   :: work(n)    ! scratch vector
    integer :: i, j

    ! work = H * y
    call matvec(n, H, y, work)

    ! H = H - rho * (work * s^T + s * work^T) + rho * s * s^T
    !    + (rho^2 * s^T * y) * s * s^T ?
    ! Worked out algebraically:
    !
    ! (I - rho*s*y^T) * H * (I - rho*y*s^T) + rho*s*s^T
    ! = H - rho * s * (H^T y)^T - rho * (H y) * s^T
    !   + rho^2 * s * (y^T H y) * s^T + rho * s * s^T
    !
    ! Let Hy = H*y, and yHy = y^T * Hy.
    ! Then:
    ! H = H - rho * (s * Hy^T + Hy * s^T) + rho * (1 + rho*yHy) * s * s^T
    !
    ! yHy = dot(y, work)
    block
      real(8) :: yHy
      yHy = ddot(n, y, work)

      ! H = H - rho * Hy * s^T - rho * s * Hy^T
      !    + rho * (1.0d0 + rho * yHy) * s * s^T
      do j = 1, n
         do i = 1, n
            H(i, j) = H(i, j) &
                 - rho * work(i) * s(j) &
                 - rho * s(i) * work(j) &
                 + rho * (1.0d0 + rho * yHy) * s(i) * s(j)
         end do
      end do
    end block
  end subroutine matvec_sym_update

end module linalg
