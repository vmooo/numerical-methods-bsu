! ------------------------------------------------------------------
!  QR-алгоритм решения полной проблемы собственных значений
!  для вещественной матрицы B (n x n).
!  1. Приведение к верхней форме Хессенберга H = Q0^T B Q0
!     отражениями Хаусхолдера.
!  2. Базовый QR-алгоритм (без сдвига) для демонстрации сходимости.
!  3. QR-алгоритм со сдвигом Рэлея и дефляцией.
! ------------------------------------------------------------------
program qr_algorithm_demo
    implicit none

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: n  = 4
    real(dp) :: B(n,n), H0(n,n), Q0(n,n), H(n,n), Q(n,n), R(n,n)
    real(dp) :: eigs(n), mu, eps, sub_norm
    real(dp) :: tr_b, tr_eigs
    integer  :: i, iter, m, total_iter

    B = reshape([ 1.0_dp,  2.0_dp,   1.0_dp,   1.0_dp, &
                  2.0_dp,  3.0_dp,   4.0_dp,   0.0_dp, &
                  1.0_dp,  4.0_dp,   5.0_dp,   0.0_dp, &
                -27.0_dp, -50.0_dp, -69.0_dp,  0.0_dp ], [n,n], order=[2,1])

    write (*, '(a)') 'Исходная матрица B:'
    call print_matrix(B)

    ! 1. Приведение к верхней форме Хессенберга
    call to_hessenberg(B, H0, Q0)
    write (*, '(a)') 'Верхняя форма Хессенберга H0 = Q0^T B Q0:'
    call print_matrix(H0)
    write (*, '(a, es12.4)') '||Q0^T B Q0 - H0||_F = ', &
        sqrt(sum((matmul(transpose(Q0), matmul(B, Q0)) - H0)**2))
    write (*, '(a, es12.4)') '||Q0^T Q0 - I||_F    = ', &
        sqrt(sum((matmul(transpose(Q0), Q0) - eye(n))**2))

    ! 2. Базовый QR-алгоритм без сдвига (первые 25 итераций)
    H = H0
    write (*, '(a)') ''
    write (*, '(a)') 'Базовый QR-алгоритм (без сдвига):'
    write (*, '(a)') '  iter        h_21        h_32        h_43     diag: h_11, h_22, h_33, h_44'
    do iter = 1, 25
        call qr_factor_givens(H, n, Q, R)
        H = matmul(R, Q)
        if (iter <= 5 .or. mod(iter, 5) == 0) then
            write (*, '(i6, 3es12.3, 4f9.4)') iter, abs(H(2,1)), abs(H(3,2)), &
                abs(H(4,3)), (H(i,i), i = 1, n)
        end if
    end do

    ! 3. QR-алгоритм со сдвигом Рэлея и дефляцией
    H = H0
    eps = 1.0e-10_dp
    total_iter = 0
    write (*, '(a)') ''
    write (*, '(a)') 'QR-алгоритм со сдвигом Рэлея и дефляцией:'
    do m = n, 2, -1
        do iter = 1, 200
            if (abs(H(m, m - 1)) < eps * (abs(H(m - 1, m - 1)) + abs(H(m, m)) + 1.0_dp)) then
                eigs(m) = H(m, m)
                write (*, '(a, i0, a, f14.8, a, i0, a)') &
                    '  Отщепление m = ', m, ': lambda = ', eigs(m), &
                    ' (итераций на блоке: ', iter - 1, ')'
                exit
            end if
            mu = H(m, m)
            H(1:m, 1:m) = H(1:m, 1:m) - mu * eye(m)
            call qr_factor_givens(H(1:m, 1:m), m, Q(1:m, 1:m), R(1:m, 1:m))
            H(1:m, 1:m) = matmul(R(1:m, 1:m), Q(1:m, 1:m)) + mu * eye(m)
            total_iter = total_iter + 1
        end do
    end do
    eigs(1) = H(1, 1)
    write (*, '(a, f14.8)') '  Последнее значение m = 1: lambda = ', eigs(1)
    write (*, '(a, i0)') 'Всего QR-шагов со сдвигом: ', total_iter

    tr_b = 0.0_dp
    tr_eigs = 0.0_dp
    do i = 1, n
        tr_b = tr_b + B(i,i)
        tr_eigs = tr_eigs + eigs(i)
    end do
    sub_norm = abs(H(2,1)) + abs(H(3,2)) + abs(H(4,3))
    write (*, '(a, f14.8, a, f14.8)') 'tr(B) = ', tr_b, ', sum(eigs) = ', tr_eigs
    write (*, '(a, es12.4)') 'Сумма модулей поддиагональных элементов = ', sub_norm

contains

    subroutine to_hessenberg(A_in, H_out, Q_out)
        real(dp), intent(in)  :: A_in(:,:)
        real(dp), intent(out) :: H_out(:,:), Q_out(:,:)
        real(dp), allocatable :: v(:), w(:)
        real(dp) :: alpha, beta, s
        integer  :: m, j, k

        m = size(A_in, 1)
        H_out = A_in
        Q_out = eye(m)
        allocate(v(m), w(m))

        do k = 1, m - 2
            v = 0.0_dp
            s = sqrt(sum(H_out(k+1:m, k)**2))
            if (s < 1.0e-15_dp) cycle
            alpha = -sign(s, H_out(k+1, k))
            v(k+1:m) = H_out(k+1:m, k)
            v(k+1) = v(k+1) - alpha
            beta = sum(v(k+1:m)**2)
            if (beta < 1.0e-30_dp) cycle

            ! H := (I - 2 v v^T / beta) H
            do j = k, m
                w(j) = 2.0_dp * dot_product(v(k+1:m), H_out(k+1:m, j)) / beta
                H_out(k+1:m, j) = H_out(k+1:m, j) - w(j) * v(k+1:m)
            end do
            ! H := H (I - 2 v v^T / beta)
            do j = 1, m
                w(j) = 2.0_dp * dot_product(H_out(j, k+1:m), v(k+1:m)) / beta
                H_out(j, k+1:m) = H_out(j, k+1:m) - w(j) * v(k+1:m)
            end do
            ! Q := Q (I - 2 v v^T / beta)
            do j = 1, m
                w(j) = 2.0_dp * dot_product(Q_out(j, k+1:m), v(k+1:m)) / beta
                Q_out(j, k+1:m) = Q_out(j, k+1:m) - w(j) * v(k+1:m)
            end do
        end do
        deallocate(v, w)
    end subroutine to_hessenberg

    subroutine qr_factor_givens(A_in, m, Q_out, R_out)
        integer,  intent(in)  :: m
        real(dp), intent(in)  :: A_in(m, m)
        real(dp), intent(out) :: Q_out(m, m), R_out(m, m)
        real(dp) :: r_len, c, s, t1, t2
        integer  :: k, j

        R_out = A_in
        Q_out = eye(m)

        do k = 1, m - 1
            r_len = hypot(R_out(k, k), R_out(k + 1, k))
            if (r_len < 1.0e-30_dp) cycle
            c = R_out(k, k) / r_len
            s = R_out(k + 1, k) / r_len

            ! Умножение R слева на G^T
            do j = k, m
                t1 =  c * R_out(k, j) + s * R_out(k + 1, j)
                t2 = -s * R_out(k, j) + c * R_out(k + 1, j)
                R_out(k, j)     = t1
                R_out(k + 1, j) = t2
            end do
            R_out(k + 1, k) = 0.0_dp

            ! Накопление Q := Q G
            do j = 1, m
                t1 =  c * Q_out(j, k) + s * Q_out(j, k + 1)
                t2 = -s * Q_out(j, k) + c * Q_out(j, k + 1)
                Q_out(j, k)     = t1
                Q_out(j, k + 1) = t2
            end do
        end do
    end subroutine qr_factor_givens

    function eye(m) result(I_mat)
        integer, intent(in) :: m
        real(dp) :: I_mat(m, m)
        integer :: k
        I_mat = 0.0_dp
        do k = 1, m
            I_mat(k, k) = 1.0_dp
        end do
    end function eye

    subroutine print_matrix(mat)
        real(dp), intent(in) :: mat(:,:)
        integer :: r, c
        do r = 1, size(mat, 1)
            write (*, '(4f14.6)') (mat(r, c), c = 1, size(mat, 2))
        end do
        write (*, '(a)') ''
    end subroutine print_matrix

end program qr_algorithm_demo
