module line_search
  ! Armijo backtracking line search.
  !
  ! Given a descent direction p, finds a step length alpha such that:
  !
  !   f(x + alpha*p) <= f(x) + c1 * alpha * grad^T * p
  !
  ! This is the Armijo (sufficient decrease) condition.
  ! We use the Wolfe curvature condition is NOT enforced here to keep
  ! things simple — Armijo alone works well for BFGS in practice
  ! when the initial Hessian is positive-definite.
  !
  ! The objective is provided as a C function pointer via ISO_C_BINDING
  ! so Fortran calls back into C++ for each function evaluation.

  use iso_c_binding, only: c_int, c_double, c_funptr, c_f_procpointer
  use linalg, only: ddot, dcopy, daxpy
  implicit none

  ! ------------------------------------------------------------
  ! Abstract interface matching the C callback signature:
  !   void fcn(int n, const double* x, double* f, double* grad)
  ! ------------------------------------------------------------
  abstract interface
     subroutine objective_cb(n, x, f, grad) bind(c)
       import :: c_int, c_double
       integer(c_int), value      :: n
       real(c_double), intent(in) :: x(n)
       real(c_double), intent(out) :: f
       real(c_double), intent(out) :: grad(n)
     end subroutine objective_cb
  end interface

contains

  ! ------------------------------------------------------------
  ! linesearch(fcn, n, x, f, grad, p, alpha, c1, max_bt, status)
  !
  ! Input:
  !   fcn       - C function pointer for objective
  !   n         - dimension
  !   x         - current point (not modified)
  !   f         - f(x) evaluated at current point
  !   grad      - gradient at current point
  !   p         - search direction (descent assumed)
  !   c1        - Armijo constant (typically 1e-4)
  !   max_bt    - maximum number of backtracking steps
  !
  ! Output:
  !   alpha     - accepted step length (initial guess 1.0, shrinks)
  !   status    - 0 = success, 1 = max backtracks exceeded
  !
  ! The initial alpha is 1.0 — this is the "full Newton step"
  ! expected by BFGS when the inverse Hessian is a good quadratic
  ! model.  Each backtrack halves alpha.
  ! ------------------------------------------------------------
  subroutine linesearch(fcn, n, x, f, grad, p, alpha, c1, max_bt, status)
    type(c_funptr), intent(in), value :: fcn
    integer,        intent(in)        :: n
    real(8),        intent(in)        :: x(n), f, grad(n), p(n)
    real(8),        intent(inout)     :: alpha
    real(8),        intent(in)        :: c1
    integer,        intent(in)        :: max_bt
    integer,        intent(out)       :: status

    procedure(objective_cb), pointer :: obj
    real(8) :: x_new(n), f_new, g_new(n), dphi0
    integer :: bt

    ! Convert the generic C function pointer to a Fortran procedure pointer.
    call c_f_procpointer(fcn, obj)

    ! Directional derivative: grad^T * p
    dphi0 = ddot(n, grad, p)

    ! If dphi0 >= 0, p is not a descent direction — something is wrong.
    ! We fall back to a tiny step.
    if (dphi0 >= 0.0d0) then
       alpha = 0.0d0
       status = -1
       return
    end if

    ! Backtracking loop.
    status = 0

    do bt = 1, max_bt
       ! x_new = x + alpha * p
       call dcopy(n, x, x_new)
       call daxpy(n, alpha, p, x_new)

       call obj(n, x_new, f_new, g_new)

       ! Armijo condition: f_new <= f + c1 * alpha * dphi0
       if (f_new <= f + c1 * alpha * dphi0) then
          status = 0
          return    ! sufficient decrease achieved
       end if

       ! Shrink alpha.
       alpha = 0.5d0 * alpha
    end do

    ! Ran out of backtracking steps.
    status = 1
  end subroutine linesearch

end module line_search
