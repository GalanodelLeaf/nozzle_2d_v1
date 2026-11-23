module mesh_spline3

    use mesh_general

    implicit none

    ! 自然三次样条的二阶导数和区间长度，供 spline3_y 求值使用
    real(8), allocatable::spl_m(:), spl_h(:)

contains

    ! 三次样条曲线插值
    subroutine spline3_interpolat
        integer::i, j
        real(8)::x, t
        real(8), dimension(:), allocatable::du, dm, dl, b
        type(Point)::new_p
        integer::n

        n = size(dp)

        ! 构造样条线（与 ni 无关，始终构造，供 spline3_y 使用）
        if (allocated(spl_m)) deallocate(spl_m)
        if (allocated(spl_h)) deallocate(spl_h)
        allocate(spl_m(n), spl_h(n - 1))
        do i = 1, n - 1
            spl_h(i) = dp(i+1)%x - dp(i)%x
        enddo
        if (any(spl_h <= 0.0)) then
            write(*, '(a, 1x, a)') '[error]', '型面设计点的 x 坐标必须严格递增'
            stop 1
        endif

        ! 构造三对角矩阵方程
        ! 自然边界m1=0, mn=0
        allocate(du(n), dm(n), dl(n), b(n))
        du(1) = 0.0
        dl(1) = 0.0
        dm(1) = 1.0
        do i = 2, n - 1
            du(i) = spl_h(i)
            dl(i) = spl_h(i - 1)
            dm(i) = 2 * (spl_h(i - 1) + spl_h(i))
        enddo
        dm(n) = 1.0
        du(n) = 0.0
        dl(n) = 0.0

        b(1) = 0.0
        b(n) = 0.0
        do i = 2, n - 1
            b(i) = 6.0 * ((dp(i + 1)%y - dp(i)%y) / spl_h(i) - (dp(i)%y - dp(i - 1)%y) / spl_h(i - 1))
        enddo
        call mat_solve_diag3_thomas(n, du, dm, dl, b, spl_m)
        deallocate(du, dm, dl, b)

        if (ni == 0) then
            allocate(dpp(n))
            dpp = dp
            return
        endif

        allocate(dpp(n + ni * (n - 1)))
        ! 插值
        do i = 1, n - 1 
            dpp((i - 1) * (ni + 1) + 1) = dp(i)
            do j = 1, ni
                t = real(j) / real(ni + 1)                              ! 局部参数 0~1
                x = dp(i)%x + (dp(i+1)%x - dp(i)%x) * t                 ! 物理 x
                new_p%x = x
                new_p%y = spl_m(i)   * (dp(i+1)%x - x)**3 / 6.0 / spl_h(i) &
                        + spl_m(i+1) * (x - dp(i)%x)**3   / 6.0 / spl_h(i) &
                        + (dp(i)%y   - spl_m(i)   * spl_h(i)**2 / 6.0) * (dp(i+1)%x - x) / spl_h(i) &
                        + (dp(i+1)%y - spl_m(i+1) * spl_h(i)**2 / 6.0) * (x - dp(i)%x)   / spl_h(i)
                dpp((i - 1) * (ni + 1) + 1 + j) = new_p
            enddo
        enddo
        dpp((n - 1) * (ni + 1) + 1) = dp(n)
    end subroutine spline3_interpolat

    ! 在给定 x 处求样条值 y = S(x)
    ! 网格壁面半径必须由同一个 x 求出来，不能按点号取 dpp(i)%y，
    ! 否则设计点的疏密与网格 g1/g2 的分布不一致时，型面会被拉伸变形。
    function spline3_y(x) result(y)
        real(8), intent(in)::x
        real(8)::y
        real(8)::a, b, h
        integer::i, k, k_hi, k_mid, n

        n = size(dp)
        if (x <= dp(1)%x) then
            y = dp(1)%y
            return
        else if (x >= dp(n)%x) then
            y = dp(n)%y
            return
        endif

        ! 二分查找区间 i，使 dp(i)%x <= x <= dp(i+1)%x
        k = 1
        k_hi = n
        do while (k_hi - k > 1)
            k_mid = (k + k_hi) / 2
            if (dp(k_mid)%x <= x) then
                k = k_mid
            else
                k_hi = k_mid
            endif
        enddo
        i = k

        h = spl_h(i)
        a = (dp(i+1)%x - x) / h
        b = (x - dp(i)%x) / h
        y = a * dp(i)%y + b * dp(i+1)%y &
            + ((a**3 - a) * spl_m(i) + (b**3 - b) * spl_m(i+1)) * h * h / 6.0
    end function spline3_y

    ! 使用Thomas方法求解三对角矩阵
    ! 要求主对角元素占优
    subroutine mat_solve_diag3_thomas(n, du, dm, dl, b, x)
        integer, intent(in)::n
        real(8), intent(in)::du(:), dm(:), dl(:), b(:)
        real(8), dimension(n), intent(out)::x

        real(8), dimension(n)::c
        real(8), dimension(n)::d
        integer::i

        ! 除法速度慢，不过可以使用编译器优化，先不管了
        c(1) = du(1) / dm(1)
        d(1) = b(1) / dm(1)
        do i = 2, n
            c(i) = du(i) / (dm(i) - dl(i) * c(i - 1))
            d(i) = (b(i) - dl(i) * d(i - 1)) / (dm(i) - dl(i) * c(i - 1))
        enddo
        x(n) = d(n)
        do i = n - 1, 1, -1
            x(i) = d(i) - c(i) * x(i + 1)
        enddo

    end subroutine mat_solve_diag3_thomas

    ! 检查三对角矩阵是否主对角占优
    ! 单独写，调试用，避免影响实际计算性能
    subroutine mat_check_diag3(n, du, dm, dl)
        integer, intent(in)::n
        real(8), intent(in)::du(:), dm(:), dl(:)

        logical::is_dm_prior = .true.
        integer::i
        
        if (abs(dm(1)) <= abs(dl(1))) is_dm_prior = .false.
        if (abs(dm(n)) <= abs(du(n))) is_dm_prior = .false.
        if (is_dm_prior) then
            do i = 2, n - 1
                if (abs(dm(i)) <= abs(dl(i)) + abs(du(i))) then
                    is_dm_prior = .false.
                    exit
                endif
            enddo
        endif
        if (.not.is_dm_prior) then
            write(*, '(a, 1x, a)') "[warn]", "三对角矩阵不是主对角占优，可能导致求解结果有误"
        endif
    end subroutine mat_check_diag3

    ! 调试用，导出插值完成后的点集
    subroutine spline3_output(name)
        character(len=*), intent(in)::name

        integer::i

        open(12, file=name, status='replace', action='write')
        write(12, *) 'x,y'
        do i = 1, n_xt
            write(12, '(f7.3, a, f7.3)') dpp(i)%x, ',', dpp(i)%y
        enddo
        close(12)
    end subroutine spline3_output
    
end module mesh_spline3
