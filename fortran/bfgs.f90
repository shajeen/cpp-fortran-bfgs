module bfgs
  ! ================================================================
  !  BFGS (Broyden-Fletcher-Goldfarb-Shanno) optimizer.
  !
  !  Interoperability layer:
  !    This module is callable from C/C++ via ISO_C_BINDING.
  !    The public entry point is:
  !
  !      bfgs_minimize(n, x0, f, grad_tol, max_iter, iter, converged, fcn)
  !
  !    where fcn is a type(c_funptr) pointing to a C function:
  !      void fcn(int n, const double* x, double* f, double* grad)
  !
  !  Data flow:
  !    C++  (caller)                          Fortran (this module)
  !    ─────────────────────────────────────────────────────────────
  !    bfgs_minimize(&n, x0.data(), &f, ...)
  !        │                                       │
  !        │    x0.data() ────── shared memory ────▶ x0(1:n)
  !        │                                       │
  !        │    &f ───────────── output ──────────▶ f_val
  !        │                                       │
  !        │                                       │  BFGS loop:
  !        │    fcn ◀────────── callback ──────────│─── call obj(n, x, &f, &g)
  !        │    (C++ function)                     │
  !        │                                       │
  !        │◀── x0(1:n) populated with solution ───│
  !        │                                       │
  ! ================================================================

  use iso_c_binding, only: c_int, c_double, c_funptr, c_f_procpointer
  use linalg, only: dnrm2, ddot, dcopy, daxpy, dscal, matvec, matvec_sym_update
  use line_search, only: linesearch
  implicit none

  private
  public :: bfgs_minimize

  ! ------------------------------------------------------------------
  ! Abstract interface for the C callback.
  ! This must match the C function signature EXACTLY:
  !   void callback(int n, const double* x, double* f, double* grad)
  !
  ! The `bind(c)` attribute ensures the calling convention matches C.
  ! Without it, Fortran would use its own convention (arguments pushed
  ! right-to-left, hidden string-length arguments, etc.).
  ! ------------------------------------------------------------------
  abstract interface
     subroutine bfgs_callback(n, x, f, grad) bind(c)
       import :: c_int, c_double
       integer(c_int), value      :: n
       real(c_double), intent(in) :: x(n)
       real(c_double), intent(out) :: f
       real(c_double), intent(out) :: grad(n)
     end subroutine bfgs_callback
  end interface

contains

  ! ==================================================================
  ! PUBLIC ENTRY POINT — callable from C/C++.
  !
  ! Parameters:
  !   n          (value)  Dimension of the problem.
  !   x0         (inout)  On entry: initial guess.
  !                       On exit:  minimizer.
  !   f          (out)    Final objective value.
  !   grad_tol   (value)  Convergence tolerance on ||grad||.
  !   max_iter   (value)  Maximum number of iterations.
  !   iter       (out)    Actual number of iterations performed.
  !   converged  (out)    1 = converged, 0 = did not converge.
  !   fcn        (value)  C function pointer for objective.
  ! ==================================================================
  subroutine bfgs_minimize(n, x0, f, grad_tol, max_iter, iter, converged, verbose, fcn) &
       bind(c, name="bfgs_minimize")

    integer(c_int), value, intent(in)    :: n
    real(c_double), intent(inout)        :: x0(n)
    real(c_double), intent(out)          :: f
    real(c_double), value, intent(in)    :: grad_tol
    integer(c_int), value, intent(in)    :: max_iter
    integer(c_int), intent(out)          :: iter
    integer(c_int), intent(out)          :: converged
    integer(c_int), value, intent(in)    :: verbose
    type(c_funptr), value, intent(in)    :: fcn

    ! ---- locals ---------------------------------------------------
    procedure(bfgs_callback), pointer :: obj
    real(c_double) :: x(n), grad(n)
    real(c_double) :: H(n, n)          ! inverse Hessian approximation (dense)
    real(c_double) :: p(n)             ! search direction
    real(c_double) :: x_new(n), grad_new(n)
    real(c_double) :: s(n), y(n)       ! BFGS step and gradient difference
    real(c_double) :: g_norm, alpha, rho, sy
    real(c_double) :: f_val
    integer :: k

    ! BFGS hyperparameters
    real(c_double), parameter :: c1     = 1.0d-4   ! Armijo constant
    integer,        parameter :: max_bt = 30        ! max backtracks
    real(c_double), parameter :: eps_denom = 1.0d-12 ! denom floor for rho

    integer :: line_status

    ! ---- convert C function pointer to Fortran procedure pointer ---
    call c_f_procpointer(fcn, obj)

    ! ---- initialise -------------------------------------------------
    converged = 0_c_int
    x(:) = x0(:)

    ! Evaluate at initial point.
    call obj(n, x, f_val, grad)
    g_norm = dnrm2(n, grad)

    if (verbose /= 0) then
       write(*,'(A)') "========================================================="
       write(*,'(A)') "  BFGS (Fortran) — Rosenbrock Minimisation"
       write(*,'(A,I2)') "  Dimension: ", n
       write(*,'(A)') "========================================================="
       write(*,'(A6,A14,A14,A10)') "Iter", "  f(x)", "  ||grad||", "  Step"
    end if

    ! Set initial inverse Hessian to identity.
    H(:,:) = 0.0d0
    do k = 1, n
       H(k, k) = 1.0d0
    end do

    ! ---- BFGS main loop --------------------------------------------
    do k = 1, max_iter

       ! Print iteration progress.
       if (verbose /= 0) write(*,'(I6,2ES14.5)') k-1, f_val, g_norm

       ! Check convergence: ||grad|| < tol.
       if (g_norm < grad_tol) then
          converged = 1_c_int
          iter = k - 1   ! count the converged iteration (0-based)
          exit
       end if

       ! Compute search direction: p = -H * grad.
       ! Note: H is column-major (Fortran convention).  matvec does
       ! p = H * grad, and then we negate.
       call matvec(n, H, grad, p)
       call dscal(n, -1.0d0, p)

       ! Line search along p.
       alpha = 1.0d0
       call linesearch(fcn, n, x, f_val, grad, p, alpha, c1, max_bt, line_status)

       if (line_status /= 0 .or. alpha < 1.0d-14) then
          if (verbose /= 0) write(*,'(A,I0,A,ES9.2)') "Line search failed at iter ", k-1, " alpha=", alpha
          converged = 0_c_int
          iter = k - 1
          exit
       end if

       ! Update: x_new = x + alpha * p.
       call dcopy(n, x, x_new)
       call daxpy(n, alpha, p, x_new)

       ! Evaluate at new point.
       call obj(n, x_new, f_val, grad_new)

       ! Compute s and y.
       ! s = x_new - x = alpha * p
       ! y = grad_new - grad
       call dcopy(n, x_new, s)
       call daxpy(n, -1.0d0, x, s)     ! s = x_new - x
       call dcopy(n, grad_new, y)
       call daxpy(n, -1.0d0, grad, y)   ! y = grad_new - grad

       ! BFGS update for the inverse Hessian.
       ! rho = 1 / (s^T y)
       sy = ddot(n, s, y)

       if (abs(sy) < eps_denom) then
          if (verbose /= 0) write(*,'(A)') "  [BFGS] skip update (small s^T y)"
       else
          rho = 1.0d0 / sy

          ! H = (I - rho*s*y^T) * H * (I - rho*y*s^T) + rho*s*s^T
          call matvec_sym_update(n, rho, s, y, H, grad)  ! grad used as scratch
       end if

       ! Advance.
       call dcopy(n, x_new, x)
       call dcopy(n, grad_new, grad)
       f_val = f_val   ! already correct
       g_norm = dnrm2(n, grad)

    end do

    ! If we exited the loop without converging, set iter = max_iter.
    if (converged == 0_c_int) iter = max_iter

    ! ---- final output -----------------------------------------------
    if (verbose /= 0) then
       write(*,'(I6,2ES14.5)') iter, f_val, g_norm
       write(*,'(A)') "========================================================="

       if (converged == 1_c_int) then
          write(*,'(A,I0,A)') "  Converged in ", iter, " iterations."
       else
          write(*,'(A,I0,A)') "  Stopped after ", iter, " iterations (max or line-search)."
       end if

       write(*,'(A,ES12.4)') "  Final ||grad|| = ", g_norm
       write(*,'(A,ES14.6)') "  Final f(x)     = ", f_val
    end if

    ! Copy solution back to C++'s buffer.
    x0(:) = x(:)

    ! Clang-Tidy / Fortran note:
    !   x0 is `intent(inout)` and receives the minimizer.
    !   f is `intent(out)` and receives the final objective value.
    !   iter and converged are `intent(out)` — the C++ side reads
    !   them to report convergence statistics.
    f = f_val
  end subroutine bfgs_minimize

end module bfgs
