module integrators_mod
    use precision_mod
    use problem_mod
    implicit none
    private
    public :: rk4_step, adams_extrap_coeffs, adams_interp_coeffs, solve_linear

contains

    ! Один шаг RK4
    subroutine rk4_step(X, X_next)
        real(dp), intent(in) :: X(dim)
        real(dp), intent(out) :: X_next(dim)
        real(dp) :: k1(dim), k2(dim), k3(dim), k4(dim)

        call f(X, k1); k1 = h * k1
        call f(X + 0.5_dp * k1, k2); k2 = h * k2
        call f(X + 0.5_dp * k2, k3); k3 = h * k3
        call f(X + k3, k4); k4 = h * k4

        X_next = X + (k1 + 2.0_dp * k2 + 2.0_dp * k3 + k4) / 6.0_dp
    end subroutine rk4_step

    ! Коэффициенты Адамса

    subroutine adams_extrap_coeffs(n, A)
        integer, intent(in) :: n
        real(dp), intent(out) :: A(0:n-1)
        real(dp), allocatable :: poly(:), quot(:)
        real(dp) :: integral, rem, sign
        integer :: j, k, idx

        allocate(poly(0:n), quot(0:n-1))

        do j = 0, n - 1
            poly = 0.0_dp; poly(0) = 1.0_dp
            do idx = 0, n - 1
                call poly_mul_linear(poly, idx, real(idx, dp))
            end do
            call poly_div_linear(poly, n, real(j, dp), quot, rem)
            integral = 0.0_dp
            do k = 0, n - 1
                integral = integral + quot(k) / real(k + 1, dp)
            end do
            sign = merge(-1.0_dp, 1.0_dp, modulo(j, 2) == 1)
            A(j) = sign * integral / (factorial_int(j) * factorial_int(n - 1 - j))
        end do

        deallocate(poly, quot)
    end subroutine adams_extrap_coeffs

    subroutine adams_interp_coeffs(n, B)
        integer, intent(in)  :: n
        real(dp), intent(out) :: B(0:n-1)   ! B(0)=B_{n,-1}, B(k)=B_{n,k-1}
        real(dp), allocatable :: poly(:), quot(:)
        real(dp) :: integral, rem, sign
        integer :: j, k, idx

        allocate(poly(0:n), quot(0:n-1))

        do j = -1, n - 2
            poly = 0.0_dp; poly(0) = 1.0_dp
            do idx = 0, n - 1
                call poly_mul_linear(poly, idx, real(idx - 1, dp))
            end do
            call poly_div_linear(poly, n, real(j, dp), quot, rem)
            integral = 0.0_dp
            do k = 0, n - 1
                integral = integral + quot(k) / real(k + 1, dp)
            end do
            sign = merge(1.0_dp, -1.0_dp, modulo(j, 2) == 1)
            if (j == -1) then
                B(0) = sign * integral / (factorial_int(0) * factorial_int(n - 1))
            else
                B(j + 1) = sign * integral / (factorial_int(j + 1) * factorial_int(n - 2 - j))
            end if
        end do

        deallocate(poly, quot)
    end subroutine adams_interp_coeffs

    subroutine poly_mul_linear(poly, deg, a)
        integer, intent(in) :: deg
        real(dp), intent(inout) :: poly(0:)
        real(dp), intent(in) :: a
        real(dp) :: tmp(0:deg+1)
        integer :: i
        tmp = 0.0_dp
        do i = 0, deg
            tmp(i)   = tmp(i)   + poly(i) * a
            tmp(i+1) = tmp(i+1) + poly(i)
        end do
        poly(0:deg+1) = tmp
    end subroutine poly_mul_linear

    subroutine poly_div_linear(poly_in, deg, a, quot, rem)
        integer, intent(in)  :: deg
        real(dp), intent(in)  :: poly_in(0:deg), a
        real(dp), intent(out) :: quot(0:deg-1), rem
        real(dp) :: carry
        integer :: k
        carry = poly_in(deg); quot(deg-1) = carry
        do k = deg - 1, 1, -1
            carry = poly_in(k) - a * carry
            quot(k-1) = carry
        end do
        rem = poly_in(0) - a * carry
    end subroutine poly_div_linear

    pure real(dp) function factorial_int(n) result(f)
        integer, intent(in) :: n
        integer :: i
        f = 1.0_dp
        do i = 2, n
            f = f * real(i, dp)
        end do
    end function factorial_int

    ! Решение A*x = b методом Гаусса
    subroutine solve_linear(A, b, x)
        real(dp), intent(inout) :: A(dim, dim), b(dim)
        real(dp), intent(out)   :: x(dim)
        integer :: i, j, k, piv
        real(dp) :: factor, tmp

        do k = 1, dim - 1
            piv = k
            do i = k + 1, dim
                if (abs(A(i, k)) > abs(A(piv, k))) piv = i
            end do
            if (piv /= k) then
                do j = k, dim
                    tmp = A(k, j); A(k, j) = A(piv, j); A(piv, j) = tmp
                end do
                tmp = b(k); b(k) = b(piv); b(piv) = tmp
            end if
            do i = k + 1, dim
                factor = A(i, k) / A(k, k)
                do j = k, dim
                    A(i, j) = A(i, j) - factor * A(k, j)
                end do
                b(i) = b(i) - factor * b(k)
            end do
        end do

        do i = dim, 1, -1
            tmp = b(i)
            do j = i + 1, dim
                tmp = tmp - A(i, j) * x(j)
            end do
            x(i) = tmp / A(i, i)
        end do
    end subroutine solve_linear

end module integrators_mod
