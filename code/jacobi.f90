! ------------------------------------------------------------------
!  Метод вращений Якоби для симметричной матрицы A (n x n).
!  Выбор ведущего элемента --- максимальный по модулю внедиагональный.
!  Программа выводит итерации, собственные значения, собственные
!  векторы и невязки.
! ------------------------------------------------------------------
program jacobi_demo
    implicit none

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: n  = 4
    real(dp) :: B(n,n), A(n,n), V(n,n)
    real(dp) :: eps, off, t, c, s, phi
    real(dp) :: app, aqq, apq, aip, aiq, vip, viq
    integer  :: i, j, k, p, q, iter, maxit
    logical  :: converged

    ! Демонстрационная матрица B из первого отчёта
    B = reshape([ 1.0_dp,  2.0_dp,   1.0_dp,   1.0_dp, &
                  2.0_dp,  3.0_dp,   4.0_dp,   0.0_dp, &
                  1.0_dp,  4.0_dp,   5.0_dp,   0.0_dp, &
                -27.0_dp, -50.0_dp, -69.0_dp,  0.0_dp ], [n,n], order=[2,1])

    ! Симметризация: A = (B + B^T)/2
    A = 0.5_dp * (B + transpose(B))

    write (*, '(a)') 'Исходная симметризованная матрица A = (B + B^T)/2:'
    do i = 1, n
        write (*, '(4f12.5)') (A(i,j), j = 1, n)
    end do

    t = offdiag_norm2(A)
    write (*, '(a, f12.5)') 't(A) = ', t
    write (*, '(a, f12.5)') 'sqrt(t(A)) = ', sqrt(t)

    ! Матрица собственных векторов
    V = 0.0_dp
    do i = 1, n
        V(i,i) = 1.0_dp
    end do

    eps   = 1.0e-6_dp
    maxit = 1000000
    iter  = 0
    converged = .false.

    write (*, '(a)') ''
    write (*, '(a)') '  k    p  q       max|a_pq|        sqrt(t(A))'
    write (*, '(a)') ' -------------------------------------------------'

    do while (iter < maxit)
        ! Поиск максимального по модулю внедиагонального элемента
        off = -1.0_dp
        p = 1
        q = 2
        do j = 2, n
            do i = 1, j - 1
                if (abs(A(i,j)) > off) then
                    off = abs(A(i,j))
                    p = i
                    q = j
                end if
            end do
        end do

        if (off < eps) then
            converged = .true.
            exit
        end if

        iter = iter + 1

        ! Угол вращения
        app = A(p,p)
        aqq = A(q,q)
        apq = A(p,q)
        if (abs(app - aqq) < 1.0e-300_dp) then
            phi = 0.25_dp * acos(-1.0_dp)
            c = cos(phi)
            s = sin(phi)
        else
            phi = 0.5_dp * atan(2.0_dp * apq / (app - aqq))
            c = cos(phi)
            s = sin(phi)
        end if

        ! Пересчёт матрицы A := U^T A U
        A(p,p) = c*c*app + 2.0_dp*c*s*apq + s*s*aqq
        A(q,q) = s*s*app - 2.0_dp*c*s*apq + c*c*aqq
        A(p,q) = 0.0_dp
        A(q,p) = 0.0_dp
        do i = 1, n
            if (i /= p .and. i /= q) then
                aip = A(i,p)
                aiq = A(i,q)
                A(i,p) = c*aip + s*aiq
                A(p,i) = A(i,p)
                A(i,q) = -s*aip + c*aiq
                A(q,i) = A(i,q)
            end if
        end do

        ! Накопление матрицы собственных векторов V := V U
        do i = 1, n
            vip = V(i,p)
            viq = V(i,q)
            V(i,p) = c*vip + s*viq
            V(i,q) = -s*vip + c*viq
        end do

        t = offdiag_norm2(A)
        write (*, '(i5, 2i3, 2f16.8)') iter, p, q, off, sqrt(t)
    end do

    write (*, '(a)') ''
    if (converged) then
        write (*, '(a, i0, a, es10.2)') 'Сходимость достигнута за ', iter, &
            ' итераций, eps = ', eps
    else
        write (*, '(a)') 'Сходимость не достигнута!'
    end if

    write (*, '(a)') ''
    write (*, '(a)') 'Собственные значения (диагональ A):'
    do i = 1, n
        write (*, '(f16.10)') A(i,i)
    end do

    write (*, '(a)') ''
    write (*, '(a)') 'Матрица собственных векторов V:'
    do i = 1, n
        write (*, '(4f16.10)') (V(i,j), j = 1, n)
    end do

    ! Проверки точности
    write (*, '(a)') ''
    write (*, '(a, es12.4)') '||A V - V diag(A)||_F = ', residual_norm(A, V)
    write (*, '(a, es12.4)') '||V^T V - I||_F       = ', orthogonality(V)

contains

    pure function offdiag_norm2(M) result(res)
        real(dp), intent(in) :: M(:,:)
        real(dp) :: res
        integer :: ii, jj
        res = 0.0_dp
        do jj = 2, size(M,1)
            do ii = 1, jj - 1
                res = res + 2.0_dp * M(ii,jj)**2
            end do
        end do
    end function offdiag_norm2

    pure function residual_norm(M, W) result(res)
        real(dp), intent(in) :: M(:,:), W(:,:)
        real(dp) :: res, sum2
        integer :: ii, jj, kk
        sum2 = 0.0_dp
        do jj = 1, size(M,1)
            do ii = 1, size(M,1)
                do kk = 1, size(M,1)
                    sum2 = sum2 + (M(ii,kk)*W(kk,jj) - W(ii,jj)*M(jj,jj))**2
                end do
            end do
        end do
        res = sqrt(sum2)
    end function residual_norm

    pure function orthogonality(W) result(res)
        real(dp), intent(in) :: W(:,:)
        real(dp) :: res, sum2, delta
        integer :: ii, jj, kk
        sum2 = 0.0_dp
        do jj = 1, size(W,1)
            do ii = 1, size(W,1)
                delta = -merge(1.0_dp, 0.0_dp, ii == jj)
                do kk = 1, size(W,1)
                    delta = delta + W(kk,ii)*W(kk,jj)
                end do
                sum2 = sum2 + delta**2
            end do
        end do
        res = sqrt(sum2)
    end function orthogonality

end program jacobi_demo
