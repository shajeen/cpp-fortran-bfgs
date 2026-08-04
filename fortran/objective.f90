module objective
  ! Fortran-native implementation of the 2D Rosenbrock function
  ! and its analytical gradient.
  !
  ! This module is used ONLY for correctness verification and
  ! performance benchmarking (comparing Fortran-native vs C++ callbacks).
  ! The actual interop path calls the C++ `rosenbrock` function instead.
  !
  ! The Rosenbrock function:
  !   f(x) = Σ_{i=1}^{n-1} [ (1 - x_i)^2  +  100 * (x_{i+1} - x_i^2)^2 ]
  !
  ! Global minimum: f(1,1) = 0.

  use iso_c_binding, only: c_int, c_double
  implicit none
  private
  public :: rosenbrock_f, rosenbrock_fg

contains

  ! ----------------------------------------------------------------
  ! Rosenbrock value only.
  ! ----------------------------------------------------------------
  pure real(8) function rosenbrock_f(n, x)
    integer, intent(in) :: n
    real(8), intent(in) :: x(n)
    integer :: i
    rosenbrock_f = 0.0d0
    do i = 1, n - 1
       rosenbrock_f = rosenbrock_f &
            + (1.0d0 - x(i))**2 &
            + 100.0d0 * (x(i+1) - x(i)**2)**2
    end do
  end function rosenbrock_f

  ! ----------------------------------------------------------------
  ! Rosenbrock value + gradient.
  !
  ! ∂f/∂x_i for i in 2..n-1:
  !   = -2*(1 - x_i) + 200*(x_i - x_{i-1}^2) - 400*x_i*(x_{i+1} - x_i^2)
  !
  ! Boundary cases:
  !   ∂f/∂x_1    = -2*(1 - x_1) - 400*x_1*(x_2 - x_1^2)
  !   ∂f/∂x_n    = 200*(x_n - x_{n-1}^2)
  !
  ! This is provided as a `bind(c)` subroutine so it can also be
  ! called directly via a C function pointer for benchmarking.
  ! ----------------------------------------------------------------
  subroutine rosenbrock_fg(n, x, f, grad) bind(c, name="fortran_rosenbrock")
    integer(c_int), value, intent(in) :: n
    real(c_double), intent(in)        :: x(n)
    real(c_double), intent(out)       :: f
    real(c_double), intent(out)       :: grad(n)
    integer :: i

    ! Compute value.
    f = 0.0d0
    do i = 1, n - 1
       f = f + (1.0d0 - x(i))**2 + 100.0d0 * (x(i+1) - x(i)**2)**2
    end do

    ! Compute gradient.
    grad(:) = 0.0d0

    ! First component.
    if (n >= 1) then
       grad(1) = -2.0d0 * (1.0d0 - x(1)) &
            - 400.0d0 * x(1) * (x(2) - x(1)**2)
    end if

    ! Interior components.
    do i = 2, n - 1
       grad(i) = -2.0d0 * (1.0d0 - x(i)) &
            + 200.0d0 * (x(i) - x(i-1)**2) &
            - 400.0d0 * x(i) * (x(i+1) - x(i)**2)
    end do

    ! Last component.
    if (n >= 2) then
       grad(n) = 200.0d0 * (x(n) - x(n-1)**2)
    end if
  end subroutine rosenbrock_fg

end module objective
