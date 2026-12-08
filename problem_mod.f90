module problem_mod
    use precision_mod
    implicit none
    private
    public :: dim, n_order, t_end, h, x0, f, jacobian

    integer, parameter :: dim = 3
    ! Порядок методов Адамса для предикторно-корректорного метода.
    integer, parameter :: n_order = 2

    real(dp), parameter :: t_end = 100.0_dp
    real(dp), parameter :: h = 0.01_dp
    real(dp), parameter :: x0(dim) = [1.0_dp, 0.0_dp, 0.0_dp]

contains

    ! Правая часть системы
    pure subroutine f(X, dXdt)
        real(dp), intent(in) :: X(dim)
        real(dp), intent(out) :: dXdt(dim)

        dXdt(1) = -0.05_dp * X(1) + 1.0e4_dp * X(2) * X(3)
        dXdt(2) = 0.05_dp * X(1) - 1.0e4_dp * X(2) * X(3) - 1.0e7_dp * X(2)
        dXdt(3) = 1.0e7_dp * X(2)
    end subroutine f

    ! Аналитический якобиан J
    pure subroutine jacobian(X, J)
        real(dp), intent(in)  :: X(dim)
        real(dp), intent(out) :: J(dim, dim)

        J(1, 1) = -0.05_dp
        J(1, 2) = 1.0e4_dp * X(3)
        J(1, 3) = 1.0e4_dp * X(2)
        J(2, 1) = 0.05_dp
        J(2, 2) = -1.0e4_dp * X(3) - 1.0e7_dp
        J(2, 3) = -1.0e4_dp * X(2)
        J(3, 1) = 0.0_dp
        J(3, 2) = 1.0e7_dp
        J(3, 3) = 0.0_dp
    end subroutine jacobian

end module problem_mod
