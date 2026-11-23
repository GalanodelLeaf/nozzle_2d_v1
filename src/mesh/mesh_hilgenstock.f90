module mesh_hilgenstock

    use mesh_spline3
    use mesh_general

    implicit none

    type(MeshPoint), allocatable::mf(:)      ! mesh_field
    real(8)::max_dtheta = 10000
    real(8)::x_throat = 0.0                  ! 喉部在设计点坐标中的 x（网格坐标约定喉部为 x=0）

contains

    ! 加载设计点并插值
    subroutine mesh_load_design_points(path)
        character(len=*), intent(in)::path

        integer::i, ios = 1
        integer::i_throat
        character(len=256) line

        open(11, file=path, status='old', action='read')

        do
            read(11, '(a)', iostat=ios) line
            if (ios /= 0) exit
            n_xt = n_xt + 1
        enddo
        n_xt = n_xt - 1
        rewind(11)

        allocate(dp(n_xt))
        read(11, '(a)') line
        do i = 1, n_xt
            read(11, *, iostat=ios) dp(i)%x, dp(i)%y
            if (ios /= 0) exit
        enddo

        close(11)

        write(*, '(a,1x,a)') '[info]', '正在进行三次样条曲线插值'
        call spline3_interpolat

        ! 网格坐标约定喉部为 x=0，喉部取型面点中半径最小者
        i_throat = minloc(dp(:)%y, 1)
        x_throat = dp(i_throat)%x

        n_xt = n_xt + ni * (n_xt - 1)
        nL = nL + ni * (nL - 1)
        ! nR 是喉部到出口的网格区间数：每个设计点区间被插值成 ni+1 段
        nR = (ni + 1) * nR
        write(*, '(a, 1x, a, 1x, i0, 1x, a, 1x, i0, 1x, a, 1x, f10.6)') &
            '[info]', 'nL =', nL, ' nR =', nR, ' x_throat =', x_throat
        if (n_xt /= nL + nR) then
            write(*, '(a, 1x, a, 1x, i0, 1x, a, 1x, i0, 1x, a)') &
                '[error]', 'nozzle.conf 中 nL + nR =', nL + nR, '与型面点数 n =', n_xt, '不一致'
            write(*, '(a, 1x, a)') '[error]', '要求 nL + nR = 型面点数：nL 含喉部点，nR 是喉部之后到出口的区间数'
            stop 1
        endif
    end subroutine mesh_load_design_points

    ! 使用代数方法初始化网格，作为初始猜测值
    subroutine mesh_init
        implicit none

        type(MeshPoint)::temp_mesh
        integer::i, j
        real(8)::y_wall

        write(*, '(a, 1x, a)') "[info]", "网格代数初始化"
        n_yt = nY
        allocate(mf(n_xt * n_yt))
        temp_mesh%P = 0.0
        temp_mesh%Q = 0.0
        do i = 1, n_xt
            if (i <= nL) then
                temp_mesh%pt%x = -LL * g2(1d0 * (nL - i) / nL)
            else
                temp_mesh%pt%x = LR * g1(1d0 * (i - nL) / nR)
            endif
            temp_mesh%xi = 1.0 * i
            ! 壁面半径由样条在同一个 x 处求得，而不是按点号取 dpp(i)%y，
            ! 否则设计点的疏密与 g1/g2 不一致时，型面会被拉伸变形
            y_wall = spline3_y(temp_mesh%pt%x + x_throat)
            do j = 1, n_yt
                temp_mesh%pt%y = y_wall * g3(1d0 * (j - 1d0) / (n_yt - 1d0))
                temp_mesh%eta = 1.0 * j
                temp_mesh%P = 0
                temp_mesh%Q = 0
                mf((i - 1) * n_yt + j) = temp_mesh
            enddo
        enddo
    end subroutine mesh_init

    ! 求解椭圆方程，迭代修正网格
    ! omega 物理域坐标修正欠松弛因子
    ! sigma 源项修正阻尼因子
    subroutine mesh_fix
        implicit none

        real(8)::x_xi, x_xixi, x_eta, x_etaeta
        real(8)::y_xi, y_xixi, y_eta, y_etaeta
        real(8)::x_xieta, y_xieta
        real(8)::a, b, c, J2
        real(8)::x_new, y_new
        integer::idx_u, idx_d, idx_l, idx_r, idx
        integer::i, j, t = 1

        do while (abs(max_dtheta) > limit)
            do i = 2, n_xt - 1
                ! Gauss-Seidel方法
                do j = 2, n_yt - 1
                    idx = (i - 1) * n_yt + j
                    idx_u = idx + 1
                    idx_d = idx - 1
                    idx_l = (i - 2) * n_yt + j
                    idx_r = i * n_yt + j
                    call d_x_y_to_xi_eta(idx, idx_u, idx_d, idx_l, idx_r, x_xi, x_xixi, x_eta, x_etaeta, x_xieta, y_xi, y_xixi, y_eta, y_etaeta, y_xieta)
                    a = x_eta**2 + y_eta**2
                    b = x_xi * x_eta + y_xi * y_eta
                    c = x_xi**2 + y_xi**2
                    J2 = (x_xi * y_eta - y_xi * x_eta)**2
                    x_new = (a * (mf(idx_l)%pt%x + mf(idx_r)%pt%x) + c * (mf(idx_u)%pt%x + mf(idx_d)%pt%x) - &
                            b * 0.5 * (mf(idx_r+1)%pt%x - mf(idx_r-1)%pt%x + mf(idx_l-1)%pt%x - mf(idx_l+1)%pt%x) + &
                            J2 * 0.5 * (mf(idx)%P * x_xi + mf(idx)%Q * x_eta)) / 2.0 / (a + c)
                    y_new = (a * (mf(idx_l)%pt%y + mf(idx_r)%pt%y) + c * (mf(idx_u)%pt%y + mf(idx_d)%pt%y) - &
                            b * 0.5 * (mf(idx_r+1)%pt%y - mf(idx_r-1)%pt%y + mf(idx_l-1)%pt%y - mf(idx_l+1)%pt%y) + &
                            J2 * 0.5 * (mf(idx)%P * y_xi + mf(idx)%Q * y_eta)) / 2.0 / (a + c)
                    ! SOR 逐次超松弛
                    mf(idx)%pt%x = (1.0 - omega) * mf(idx)%pt%x + omega * x_new
                    mf(idx)%pt%y = (1.0 - omega) * mf(idx)%pt%y + omega * y_new
                enddo
            enddo
            ! 根据边界正交性更新源项P和Q，理论上应该更新所有为壁面的
            ! 修正完壁面后插值到内部
            max_dtheta = 0.0
            call update_all_boundary_sources
            call interpolate_source_to_interior
            max_dtheta = max_dtheta * 180.0 / 3.1415926
            if (mod(t, 100) == 0) then
                write(*, '(a, 1x, a, 1x, i8, $)') '[info]','迭代步数', t
                write(*, '(8x, a, 1x, f8.1, 1x, a)') '边界单元最大偏差角度', abs(max_dtheta), 'deg'
            endif
            t = t + 1
        enddo
        write(*, '(a, 1x, a, 1x, f7.2, 1x, a, 1x, i8)') '[info]', '最大偏差角度', abs(max_dtheta), 'deg 更新完成，迭代总步数：', t
    end subroutine mesh_fix

    subroutine update_all_boundary_sources
        call update_eta_const_boundary(n_yt, .true.)     ! 上壁面
        call update_eta_const_boundary(1, .false.)       ! 下轴线
        call update_xi_const_boundary (1, .true.)        ! 左入口
        call update_xi_const_boundary (n_xt, .false.)    ! 右出口
    end subroutine

    ! j_fix: 固定的 j 索引（上边界 n_yt，下边界 1）
    ! is_upper: .true. 表示上边界（内部在 -η 方向）
    subroutine update_eta_const_boundary(j_fix, is_upper)
        integer, intent(in)::j_fix
        logical, intent(in)::is_upper

        integer::i, idx, idx_l, idx_r, idx_in
        real(8)::r_t(2), r_n(2), cos_th, theta, dtheta

        do i = 1, n_xt
            idx = (i - 1) * n_yt + j_fix

            ! --- 切向 r_t（沿 ξ 方向）---
            if (i == 1) then
                ! 左端点：前向差分
                idx_r = i * n_yt + j_fix
                r_t = [mf(idx_r)%pt%x - mf(idx)%pt%x, &
                    mf(idx_r)%pt%y - mf(idx)%pt%y]
            else if (i == n_xt) then
                ! 右端点：后向差分
                idx_l = (i - 2) * n_yt + j_fix
                r_t = [mf(idx)%pt%x - mf(idx_l)%pt%x, &
                    mf(idx)%pt%y - mf(idx_l)%pt%y]
            else
                ! 内部：中心差分
                idx_r = i * n_yt + j_fix
                idx_l = (i - 2) * n_yt + j_fix
                r_t = 0.5 * [mf(idx_r)%pt%x - mf(idx_l)%pt%x, &
                            mf(idx_r)%pt%y - mf(idx_l)%pt%y]
            end if

            ! --- 法向 r_n（指向内部）---
            if (is_upper) then
                idx_in = idx - 1                                ! j_fix - 1
                r_n = [mf(idx)%pt%x - mf(idx_in)%pt%x, &
                    mf(idx)%pt%y - mf(idx_in)%pt%y]
            else
                idx_in = idx + 1                                ! j_fix + 1
                r_n = [mf(idx_in)%pt%x - mf(idx)%pt%x, &
                    mf(idx_in)%pt%y - mf(idx)%pt%y]
            end if

            ! --- 夹角偏差 ---
            cos_th = dot_product(r_t, r_n) / (norm2(r_t) * norm2(r_n))
            cos_th = max(-1.0, min(1.0, cos_th))                 ! 防溢出
            theta  = acos(cos_th)
            dtheta = 0.5*3.1415926 - theta                       ! 目标 90°
            if (abs(dtheta) > abs(max_dtheta) .and. i /= 1 .and. i /= n_xt) max_dtheta = dtheta

            ! --- 修正 P
            if (is_upper) then
                mf(idx)%P = mf(idx)%P + sigma * tanh(dtheta)
            else
                mf(idx)%P = mf(idx)%P - sigma * tanh(dtheta)
            end if
        end do
    end subroutine

    subroutine update_xi_const_boundary(i_fix, is_left)
        integer, intent(in)::i_fix
        logical, intent(in)::is_left

        integer::j, idx, idx_u, idx_d, idx_in
        real(8)::r_t(2), r_n(2), cos_th, theta, dtheta

        do j = 1, n_yt
            idx = (i_fix-1)*n_yt + j

            ! --- 切向 r_t（沿 η 方向）---
            if (j == 1) then
                idx_u = idx + 1
                r_t = [mf(idx_u)%pt%x - mf(idx)%pt%x, &
                    mf(idx_u)%pt%y - mf(idx)%pt%y]
            else if (j == n_yt) then
                idx_d = idx - 1
                r_t = [mf(idx)%pt%x - mf(idx_d)%pt%x, &
                    mf(idx)%pt%y - mf(idx_d)%pt%y]
            else
                idx_u = idx + 1
                idx_d = idx - 1
                r_t = 0.5 * [mf(idx_u)%pt%x - mf(idx_d)%pt%x, &
                            mf(idx_u)%pt%y - mf(idx_d)%pt%y]
            end if

            ! --- 法向 r_n（指向内部）---
            if (is_left) then
                idx_in = i_fix * n_yt + j                   ! i_fix + 1
                r_n = [mf(idx_in)%pt%x - mf(idx)%pt%x, &
                    mf(idx_in)%pt%y - mf(idx)%pt%y]
            else
                idx_in = (i_fix - 2) * n_yt + j             ! i_fix - 1
                r_n = [mf(idx)%pt%x - mf(idx_in)%pt%x, &
                    mf(idx)%pt%y - mf(idx_in)%pt%y]
            end if

            cos_th = dot_product(r_t, r_n) / (norm2(r_t) * norm2(r_n))
            cos_th = max(-1.0, min(1.0, cos_th))
            theta  = acos(cos_th)
            dtheta = 0.5*3.1415926 - theta
            if (abs(dtheta) > abs(max_dtheta) .and. j /= 1 .and. j /= n_yt) max_dtheta = dtheta

            ! --- 修正 Q
            if (is_left) then
                mf(idx)%Q = mf(idx)%Q - sigma * tanh(dtheta)
            else
                mf(idx)%Q = mf(idx)%Q + sigma * tanh(dtheta)
            end if
        end do
    end subroutine

    !=============================================================================
    ! 将四条边界上的 P、Q 插值到内部点
    !   decay : 指数衰减系数，典型 0.1 ~ 0.5
    !           大 => 边界影响范围窄；小 => 边界影响范围宽
    !   规则 : 内部点 (i,j) 的 P、Q 由四条边界的值按 exp(-decay*d) 归一化加权
    !=============================================================================
    subroutine interpolate_source_to_interior
        integer::i, j, idx
        integer::idx_d, idx_u, idx_l, idx_r
        real(8)::d_d, d_u, d_l, d_r
        real(8)::w_d, w_u, w_l, w_r, w_sum
        real(8), parameter::eps = 1.0e-10

        do i = 2, n_xt - 1
            do j = 2, n_yt - 1
                idx = (i - 1) * n_yt + j

                ! --- 到四条边界的索引距离 ---
                d_d = real(j - 1)          ! 到下边界 j=1
                d_u = real(n_yt - j)       ! 到上边界 j=n_yt
                d_l = real(i - 1)          ! 到左边界 i=1
                d_r = real(n_xt - i)       ! 到右边界 i=nTot

                ! --- 指数衰减权重 ---
                ! w_d = exp(-decay * d_d)
                ! w_u = exp(-decay * d_u)
                ! w_l = exp(-decay * d_l)
                ! w_r = exp(-decay * d_r)
                w_l = d_r / (d_l + d_r)
                w_r = d_l / (d_l + d_r)
                w_u = d_d / (d_d + d_u)
                w_d = d_u / (d_d + d_u)
                w_sum = w_d + w_u + w_l + w_r + eps

                ! --- 四条边界上的对应索引 ---
                idx_d = (i - 1) * n_yt + 1              ! 下边界 (j=1)
                idx_u = (i - 1) * n_yt + n_yt           ! 上边界 (j=n_yt)
                idx_l = j                               ! 左边界 (i=1)
                idx_r = (n_xt - 1) * n_yt + j           ! 右边界 (i=nTot)

                ! --- 归一化加权平均 ---
                mf(idx)%P = ( w_d * mf(idx_d)%P + w_u * mf(idx_u)%P &
                            + w_l * mf(idx_l)%P + w_r * mf(idx_r)%P ) / w_sum
                mf(idx)%Q = ( w_d * mf(idx_d)%Q + w_u * mf(idx_u)%Q &
                            + w_l * mf(idx_l)%Q + w_r * mf(idx_r)%Q ) / w_sum
            end do
        end do
    end subroutine interpolate_source_to_interior

    ! 物理域到计算域的导数，基于中心差分计算
    subroutine d_x_y_to_xi_eta(idx, idx_u, idx_d, idx_l, idx_r, x_xi, x_xixi, x_eta, x_etaeta, x_xieta, y_xi, y_xixi, y_eta, y_etaeta, y_xieta)
        integer, intent(in)::idx, idx_u, idx_d, idx_l, idx_r
        real(8), intent(inout)::x_xi, x_xixi, x_eta, x_etaeta, x_xieta, y_xi, y_xixi, y_eta, y_etaeta, y_xieta

        ! 中心差分，计算导数
        x_xi = (mf(idx_r)%pt%x - mf(idx_l)%pt%x) / 2.0
        x_eta = (mf(idx_u)%pt%x - mf(idx_d)%pt%x) / 2.0
        x_xixi = mf(idx_r)%pt%x + mf(idx_l)%pt%x - 2.0 * mf(idx)%pt%x
        x_etaeta = mf(idx_u)%pt%x + mf(idx_d)%pt%x - 2.0 * mf(idx)%pt%x

        y_xi = (mf(idx_r)%pt%y - mf(idx_l)%pt%y) / 2.0
        y_eta = (mf(idx_u)%pt%y - mf(idx_d)%pt%y) / 2.0
        y_xixi = mf(idx_r)%pt%y + mf(idx_l)%pt%y - 2.0 * mf(idx)%pt%y
        y_etaeta = mf(idx_u)%pt%y + mf(idx_d)%pt%y - 2.0 * mf(idx)%pt%y

        x_xieta = (mf(idx_r+1)%pt%x - mf(idx_r-1)%pt%x + mf(idx_l-1)%pt%x - mf(idx_l+1)%pt%x) / 4.0
        y_xieta = (mf(idx_r+1)%pt%y - mf(idx_r-1)%pt%y + mf(idx_l-1)%pt%y - mf(idx_l+1)%pt%y) / 4.0

    end subroutine d_x_y_to_xi_eta

        ! VTK格式，用于paraview可视化
    subroutine mesh_output_vtk3(path)
        character(len=*), intent(in)::path

        integer::i, j, idx

        write(*, '(a, 1x, a, 1x, a)') '[info]', '导出网格至VTK格式文件', path

        open(11, file=path, status='replace', action='write', form='formatted', access='sequential')
        write(11, '(a)')'# vtk DataFile Version 3.0'
        write(11, '(a)')'nozzle_mesh'
        write(11, '(a)')'ASCII'
        write(11, '(a)')'DATASET STRUCTURED_GRID'
        write(11, '(a, 1x, i5, i5, i5)') 'DIMENSIONS', n_xt, n_yt, 1
        write(11, '(a, 1x, i10, 1x, a)') 'POINTS', n_xt * n_yt, 'float'
        ! vtk格式要求，先变化x后变化yz
        do j = 1, n_yt
            do i = 1, n_xt
                idx = (i - 1) * n_yt + j
                write(11, '(f15.8, 1x, f15.8, 1x, f15.8)')mf(idx)%pt%x, mf(idx)%pt%y, 0.0
            enddo
        enddo
        close(11)
        
    end subroutine mesh_output_vtk3

    ! PLOT3D格式，用于商用求解器
    subroutine mesh_output_plot3d(path)
        character(len=*)::path

        integer::i, j, idx

        write(*, '(a, 1x, a, 1x, a)') '[info]', '导出网格至PLOT3D格式文件', path

        open(11, file=path, status='replace', form='formatted')
        write(11, *) n_xt, n_yt, 1
        ! 分别按照Z-Y-X的嵌套循环顺序写入x,y,z坐标值即可
        do j = 1, n_yt
            do i = 1, n_xt
                idx = (i - 1) * n_yt + j
                write(11, '(f10.3)') mf(idx)%pt%x
            end do
        end do
        do j = 1, n_yt
            do i = 1, n_xt
                idx = (i - 1) * n_yt + j
                write(11, '(f10.3)') mf(idx)%pt%y
            end do
        end do
        do j = 1, n_yt
            do i = 1, n_xt
                write(11, '(f10.3)') 0.0
            end do
        end do
        close(11)

    end subroutine mesh_output_plot3d

    ! 清理动态变量
    subroutine mesh_clean()
        deallocate(mf)
        deallocate(dp)
        deallocate(dpp)
    end subroutine mesh_clean

    ! 调节收敛段x方向疏密
    function g1(x) result(y)
        real(8), intent(in)::x
        real(8)::y
        y = (exp(3.0 * x) - 1.0) / (exp(3.0) - 1.0)
    end function g1

    ! 调节扩张段x方向疏密
    function g2(x) result(y)
        real(8), intent(in)::x
        real(8)::y
        y = (exp(2.0 * x) - 1.0) / (exp(2.0) - 1.0)
    end function g2

    ! 调节y方向疏密，加密边界层
    function g3(x) result(y)
        real(8), intent(in)::x
        real(8)::y
        y = tanh(2.0 * x) / tanh(2.0)
    end function g3
    
end module mesh_hilgenstock
