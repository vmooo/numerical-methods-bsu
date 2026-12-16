! ------------------------------------------------------------------
!  Метод Данилевского приведения матрицы B (n x n) к канонической
!  форме Фробениуса F = S^{-1} B S.
!  Программа выводит промежуточные матрицы A^(1), A^(2), F,
!  коэффициенты характеристического многочлена и невязку ||B S - S F||_F.
! ------------------------------------------------------------------
program danilevsky_demo
    implicit none

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: n  = 4
    real(dp) :: B(n,n), A(n,n), M(n,n), Minv(n,n), S(n,n)
    real(dp) :: pivot, coeffs(n), lam_test(3), pval
    integer  :: i, j, k

    B = reshape([ 1.0_dp,  2.0_dp,   1.0_dp,   1.0_dp, &
                  2.0_dp,  3.0_dp,   4.0_dp,   0.0_dp, &
                  1.0_dp,  4.0_dp,   5.0_dp,   0.0_dp, &
                -27.0_dp, -50.0_dp, -69.0_dp,  0.0_dp ], [n,n], order=[2,1])

    A = B
    S = 0.0_dp
    do i = 1, n
        S(i,i) = 1.0_dp
    end do

    write (*, '(a)') 'Исходная матрица B:'
    call print_matrix(B)

    do k = n, 2, -1
        pivot = A(k, k - 1)
        if (abs(pivot) < 1.0e-12_dp) then
            write (*, '(a, i0)') 'Нулевой ведущий элемент на шаге k = ', k
            stop 1
        end if

        ! Построение M и M^{-1}
        M    = 0.0_dp
        Minv = 0.0_dp
        do i = 1, n
            M(i,i)    = 1.0_dp
            Minv(i,i) = 1.0_dp
        end do

        do j = 1, n
            if (j == k - 1) then
                M(k - 1, j) = 1.0_dp / pivot
            else
                M(k - 1, j) = -A(k, j) / pivot
            end if
            Minv(k - 1, j) = A(k, j)
        end do

        ! Преобразование подобия A := M^{-1} A M
        A = matmul(Minv, matmul(A, M))
        S = matmul(S, M)

        write (*, '(a, i0, a, i0, a)') 'Шаг k = ', k, ', матрица A^(', n - k + 1, '):'
        call print_matrix(A)
    end do

    ! Коэффициенты характеристического многочлена:
    ! chi(lam) = lam^4 + a3*lam^3 + a2*lam^2 + a1*lam + a0
    ! где первая строка матрицы Фробениуса равна (-a3, -a2, -a1, -a0)
    do i = 1, n
        coeffs(i) = -A(1, n - i + 1)
    end do

    write (*, '(a)') 'Коэффициенты характеристического многочлена (a0, a1, a2, a3):'
    write (*, '(4f12.6)') (coeffs(i), i = 1, n)

    write (*, '(a, es12.4)') '||B S - S F||_F = ', frob_norm(matmul(B, S) - matmul(S, A))

    lam_test = [ 1.0_dp, 2.0_dp, 3.0_dp ]
    write (*, '(a)') 'Проверка корней chi_B(lam):'
    do i = 1, 3
        pval = lam_test(i)**4 + coeffs(4)*lam_test(i)**3 + coeffs(3)*lam_test(i)**2 + &
               coeffs(2)*lam_test(i) + coeffs(1)
        write (*, '(a, f5.1, a, es12.4)') '  chi_B(', lam_test(i), ') = ', pval
    end do

contains

    subroutine print_matrix(mat)
        real(dp), intent(in) :: mat(:,:)
        integer :: r, c
        do r = 1, size(mat, 1)
            write (*, '(4f14.6)') (mat(r, c), c = 1, size(mat, 2))
        end do
        write (*, '(a)') ''
    end subroutine print_matrix

    pure function frob_norm(mat) result(res)
        real(dp), intent(in) :: mat(:,:)
        real(dp) :: res
        res = sqrt(sum(mat**2))
    end function frob_norm

end program danilevsky_demo
