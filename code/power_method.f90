! ------------------------------------------------------------------
!  Степенной метод и метод обратных итераций со сдвигом
!  для нахождения собственных значений и собственных векторов
!  матрицы B (n x n).
! ------------------------------------------------------------------
program power_method_demo
    implicit none

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: n  = 4
    real(dp) :: B(n,n), A_sym(n,n), x(n), y(n), res(n)
    real(dp) :: lam, lam_old, eps, norm_y, mu
    real(dp) :: shifts(3)
    integer  :: i, iter, maxit, s_idx

    B = reshape([ 1.0_dp,  2.0_dp,   1.0_dp,   1.0_dp, &
                  2.0_dp,  3.0_dp,   4.0_dp,   0.0_dp, &
                  1.0_dp,  4.0_dp,   5.0_dp,   0.0_dp, &
                -27.0_dp, -50.0_dp, -69.0_dp,  0.0_dp ], [n,n], order=[2,1])

    ! 1. Прямой степенной метод для максимального по модулю lambda
    write (*, '(a)') '=== 1. Прямой степенной метод для матрицы B ==='
    x = [ 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp ]
    x = x / sqrt(sum(x**2))
    lam_old = 0.0_dp
    eps     = 1.0e-6_dp
    maxit   = 200

    write (*, '(a)') '  iter      lambda_k        |lam_k - lam_{k-1}|    ||B x - lam x||_2'
    do iter = 1, maxit
        y = matmul(B, x)
        norm_y = sqrt(sum(y**2))
        x = y / norm_y
        lam = dot_product(x, matmul(B, x))
        res = matmul(B, x) - lam * x
        if (iter <= 5 .or. iter == 10 .or. iter == 25 .or. iter == 50 .or. &
            iter == 100 .or. iter == 200 .or. abs(lam - lam_old) < eps) then
            write (*, '(i6, f16.8, 2es20.6)') iter, lam, abs(lam - lam_old), sqrt(sum(res**2))
        end if
        if (abs(lam - lam_old) < eps .and. sqrt(sum(res**2)) < eps) exit
        lam_old = lam
    end do

    write (*, '(a, f14.8)') 'Приближение lambda_max = ', lam
    write (*, '(a, 4f12.6)') 'Собственный вектор x   = ', (x(i), i = 1, n)

    ! 2. Метод обратных итераций со сдвигом (B - mu I) y = x
    write (*, '(a)') ''
    write (*, '(a)') '=== 2. Метод обратных итераций со сдвигом ==='
    shifts = [ 0.8_dp, 1.8_dp, 3.2_dp ]

    do s_idx = 1, 3
        mu = shifts(s_idx)
        x = [ 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp ]
        x = x / sqrt(sum(x**2))
        lam_old = mu
        write (*, '(a, f6.2, a)') '--- Сдвиг mu = ', mu, ' ---'
        do iter = 1, 50
            call solve_linear(B - mu * eye(n), x, y)
            norm_y = sqrt(sum(y**2))
            x = y / norm_y
            lam = dot_product(x, matmul(B, x))
            res = matmul(B, x) - lam * x
            if (iter <= 5 .or. abs(lam - lam_old) < 1.0e-10_dp) then
                write (*, '(a, i3, a, f14.8, a, es12.4)') &
                    '  iter ', iter, ': lambda = ', lam, ', ||B x - lam x|| = ', sqrt(sum(res**2))
            end if
            if (abs(lam - lam_old) < 1.0e-10_dp .and. sqrt(sum(res**2)) < 1.0e-10_dp) exit
            lam_old = lam
        end do
        write (*, '(a, 4f12.6)') '  Вектор x = ', (x(i), i = 1, n)
    end do

    ! 3. Степенной метод для симметризованной матрицы A = (B + B^T)/2
    write (*, '(a)') ''
    write (*, '(a)') '=== 3. Прямой степенной метод для симметризованной матрицы A ==='
    A_sym = 0.5_dp * (B + transpose(B))
    x = [ 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp ]
    x = x / sqrt(sum(x**2))
    lam_old = 0.0_dp
    do iter = 1, 100
        y = matmul(A_sym, x)
        norm_y = sqrt(sum(y**2))
        x = y / norm_y
        lam = dot_product(x, matmul(A_sym, x))
        res = matmul(A_sym, x) - lam * x
        if (iter <= 5 .or. mod(iter, 10) == 0 .or. sqrt(sum(res**2)) < 1.0e-8_dp) then
            write (*, '(i6, f16.8, 2es20.6)') iter, lam, abs(lam - lam_old), sqrt(sum(res**2))
        end if
        if (abs(lam - lam_old) < 1.0e-10_dp .and. sqrt(sum(res**2)) < 1.0e-8_dp) exit
        lam_old = lam
    end do
    write (*, '(a, f14.8)') 'Приближение lambda_max(A) = ', lam
    write (*, '(a, 4f12.6)') 'Собственный вектор x(A)   = ', (x(i), i = 1, n)

contains

    function eye(m) result(I_mat)
        integer, intent(in) :: m
        real(dp) :: I_mat(m, m)
        integer :: k
        I_mat = 0.0_dp
        do k = 1, m
            I_mat(k, k) = 1.0_dp
        end do
    end function eye

    subroutine solve_linear(A_in, b_in, x_out)
        real(dp), intent(in)  :: A_in(:,:), b_in(:)
        real(dp), intent(out) :: x_out(:)
        real(dp), allocatable :: A(:,:), b(:), tmp(:)
        real(dp) :: factor, maxval_col, tmp_b
        integer  :: m, i, k, piv

        m = size(A_in, 1)
        allocate(A(m, m), b(m), tmp(m))
        A = A_in
        b = b_in

        ! Метод Гаусса с выбором главного элемента по столбцу
        do k = 1, m - 1
            piv = k
            maxval_col = abs(A(k, k))
            do i = k + 1, m
                if (abs(A(i, k)) > maxval_col) then
                    maxval_col = abs(A(i, k))
                    piv = i
                end if
            end do
            if (piv /= k) then
                tmp = A(k, :)
                A(k, :) = A(piv, :)
                A(piv, :) = tmp
                tmp_b = b(k)
                b(k) = b(piv)
                b(piv) = tmp_b
            end if
            do i = k + 1, m
                factor = A(i, k) / A(k, k)
                A(i, k:m) = A(i, k:m) - factor * A(k, k:m)
                b(i) = b(i) - factor * b(k)
            end do
        end do

        ! Обратный ход
        x_out(m) = b(m) / A(m, m)
        do i = m - 1, 1, -1
            x_out(i) = (b(i) - dot_product(A(i, i+1:m), x_out(i+1:m))) / A(i, i)
        end do
        deallocate(A, b, tmp)
    end subroutine solve_linear

end program power_method_demo
