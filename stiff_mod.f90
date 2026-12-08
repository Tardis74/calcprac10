module stiff_mod
    use precision_mod
    use problem_mod
    use integrators_mod
    implicit none
    private
    public :: integrate_rosenbrock, integrate_precor

    real(dp), parameter :: sqrt3 = 1.7320508075688772935_dp
    real(dp), parameter :: alpha = 0.5_dp + 1.0_dp / sqrt3
    real(dp), parameter :: beta = -(1.0_dp + 2.0_dp * sqrt3) / 12.0_dp
    real(dp), parameter :: gamma = -1.0_dp / sqrt3

contains

    subroutine rosenbrock_step(X, X_next)
        real(dp), intent(in) :: X(dim)
        real(dp), intent(out) :: X_next(dim)
        real(dp) :: Jac(dim, dim), Jac2(dim, dim), M(dim, dim)
        real(dp) :: fX(dim), fArg(dim), arg(dim), rhs(dim), dX(dim)
        integer :: i, j, k

        call jacobian(X, Jac)

        ! Jac2 = Jac * Jac
        do i = 1, dim
            do j = 1, dim
                Jac2(i, j) = 0.0_dp
                do k = 1, dim
                    Jac2(i, j) = Jac2(i, j) + Jac(i, k) * Jac(k, j)
                end do
            end do
        end do

        ! M = E - alpha*h*Jac - beta*h^2*Jac2
        M = 0.0_dp
        do i = 1, dim
            M(i, i) = 1.0_dp
            do j = 1, dim
                M(i, j) = M(i, j) - alpha * h * Jac(i, j) - beta * h * h * Jac2(i, j)
            end do
        end do

        call f(X, fX)
        arg = X + gamma * h * fX
        call f(arg, fArg)
        rhs = h * fArg

        call solve_linear(M, rhs, dX)
        X_next = X + dX
    end subroutine rosenbrock_step

    subroutine integrate_rosenbrock(filename)
        character(len=*), intent(in) :: filename
        integer :: n_steps, i, unit
        real(dp) :: X(dim), X_next(dim)

        n_steps = nint(t_end / h)

        open(newunit=unit, file=filename, status='replace', action='write')
        X = x0
        write(unit, '(*(ES25.16,1X))') 0.0_dp, X

        do i = 1, n_steps
            call rosenbrock_step(X, X_next)
            X = X_next
            write(unit, '(*(ES25.16,1X))') real(i, dp) * h, X
        end do

        close(unit)
    end subroutine integrate_rosenbrock

    subroutine integrate_precor(filename)
        character(len=*), intent(in) :: filename
        integer :: n_steps, i, j, unit
        real(dp), allocatable :: X_hist(:, :), F_hist(:, :)
        real(dp) :: A(0:n_order-1), B(0:n_order-1)
        real(dp) :: X_pred(dim), sum_known(dim)
        logical :: ok

        n_steps = nint(t_end / h)
        call adams_extrap_coeffs(n_order, A)
        call adams_interp_coeffs(n_order, B)

        allocate(X_hist(0:n_steps, dim), F_hist(0:n_steps, dim))

        X_hist(0, :) = x0
        call f(x0, F_hist(0, :))

        ! Метод Розенброка
        do i = 1, n_order - 1
            call rosenbrock_step(X_hist(i - 1, :), X_hist(i, :))
            call f(X_hist(i, :), F_hist(i, :))
        end do

        do i = n_order - 1, n_steps - 1
            ! AB-предиктор
            X_pred = X_hist(i, :)
            do j = 0, n_order - 1
                X_pred = X_pred + h * A(j) * F_hist(i - j, :)
            end do

            ! AM-корректор
            sum_known = 0.0_dp
            do j = 1, n_order - 1
                sum_known = sum_known + B(j) * F_hist(i - (j - 1), :)
            end do

            call am_corrector(X_hist(i, :), sum_known, B(0), X_pred, X_hist(i + 1, :), ok)
            if (.not. ok) then
                write(*, '(A,I0)') 'Внимание: корректор не сошёлся на шаге ', i
            end if
            call f(X_hist(i + 1, :), F_hist(i + 1, :))
        end do

        open(newunit=unit, file=filename, status='replace', action='write')
        do i = 0, n_steps
            write(unit, '(*(ES25.16,1X))') real(i, dp) * h, X_hist(i, :)
        end do
        close(unit)

        deallocate(X_hist, F_hist)
    end subroutine integrate_precor

    subroutine am_corrector(X_i, sum_known, B0, X_guess, X_out, ok)
        real(dp), intent(in)  :: X_i(dim), sum_known(dim), B0, X_guess(dim)
        real(dp), intent(out) :: X_out(dim)
        logical, intent(out) :: ok
        real(dp) :: X(dim), fX(dim), G(dim), Jac(dim, dim), JG(dim, dim)
        real(dp) :: rhs(dim), dX(dim)
        real(dp), parameter :: tol = 1.0e-10_dp
        integer, parameter :: max_iter = 10
        integer :: iter, i

        X = X_guess
        ok = .false.

        do iter = 1, max_iter
            call f(X, fX)
            G = X - X_i - h * (B0 * fX + sum_known)
            if (maxval(abs(G)) < tol * max(1.0_dp, maxval(abs(X)))) then
                ok = .true.
                exit
            end if
            call jacobian(X, Jac)
            JG = -h * B0 * Jac
            do i = 1, dim
                JG(i, i) = JG(i, i) + 1.0_dp
            end do
            rhs = -G
            call solve_linear(JG, rhs, dX)
            X = X + dX
        end do

        X_out = X
    end subroutine am_corrector

end module stiff_mod
