! 黏性通量：中心差分计算速度/温度梯度，进而得到黏性应力与热传导通量
!
! 控制方程（轴对称，x 轴向、r 径向）：
!   dU/dt + d(F_i - F_v)/dx + (1/r) d[r(G_i - G_v)]/dr = S_i + S_v
! 其中黏性通量为
!   F_v = [0, tau_xx, tau_xr, u*tau_xx + v*tau_xr + k*dT/dx]
!   G_v = [0, tau_xr, tau_rr, u*tau_xr + v*tau_rr + k*dT/dr]
! 径向动量还有一个几何源项 S_v(3) = -tau_theta_theta/r。
!
! 面梯度采用中心差分：法向导数由面两侧单元中心值之差得到，切向导数取两侧
! 单元中心梯度的平均；边界面上没有对侧单元，退化为单侧差分（壁面用无滑移、
! 绝热条件，轴线取零黏性通量）。
!
! 物性：mu 可为常数、Sutherland 公式或 mu(T) 数据表插值（solver_props），
! 导热系数 k = mu*cp(T)/Pr，cp、cv 由热物性模型给出（常数 gamma 或 cp 表）。

module solver_visc

    use solver_general
    use solver_bc
    use solver_props

    implicit none

    integer, parameter :: VISC_OFF = 0
    integer, parameter :: VISC_CONST = 1
    integer, parameter :: VISC_SUTHERLAND = 2
    integer, parameter :: VISC_TABLE = 3      ! mu(T) 由数据表插值

    ! 由 solver.conf 设置的控制参数
    integer :: visc_model = VISC_OFF
    real(8) :: mu_const = 1.0d-4       ! 常数动力黏度 [Pa s]
    real(8) :: Re_ref = 0.0d0          ! >0 时用 mu = rho_ref*a_ref*L_ref/Re 覆盖 mu_const
    real(8) :: Pr = 0.72d0             ! Prandtl 数
    real(8) :: Twall = -1.0d0          ! 壁面温度 [K]，<=0 表示绝热壁
    logical :: visc_wall_slip = .false. ! 真：黏性壁面按滑移处理（无壁面剪切的数值验证）
    real(8) :: suth_mu0 = 1.716d-5     ! Sutherland 参考黏度 [Pa s]
    real(8) :: suth_T0 = 273.15d0      ! Sutherland 参考温度 [K]
    real(8) :: suth_S = 110.4d0        ! Sutherland 常数 [K]

    logical :: visc_ready = .false.

    ! 单元中心原始量与梯度，在 visc_prepare 中每步更新一次
    real(8), allocatable :: rho_cell(:,:), u_cell(:,:), v_cell(:,:)
    real(8), allocatable :: p_cell(:,:), T_cell(:,:)
    real(8), allocatable :: mu_cell(:,:), k_cell(:,:), tau_tt_cell(:,:)
    real(8), allocatable :: grad_uvT(:,:,:,:)   ! (x,y,3,2)，3 = u,v,T

contains

    ! 读配置文件并分配存储。path 不存在时保持默认（黏性关闭）。
    subroutine visc_config(path)
        character(len=*), intent(in) :: path
        integer :: ios, ios2, unit
        character(len=256) :: line
        character(len=256) :: key, val
        logical :: exists, handled

        inquire(file=path, exist=exists)
        if (.not. exists) then
            call print_info("No solver config found, viscosity disabled")
            return
        end if

        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call print_error("Failed to open solver config: "//trim(path))
            return
        end if

        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '#' .or. line(1:1) == '!') cycle
            key = ''
            val = ''
            call visc_split_line(line, key, val)
            if (len_trim(key) == 0) cycle
            select case (trim(key))
            case ('viscosity', 'visc', 'model')
                select case (trim(val))
                case ('off', 'none', '0')
                    visc_model = VISC_OFF
                case ('const', 'constant', '1')
                    visc_model = VISC_CONST
                case ('sutherland', 'suth', '2')
                    visc_model = VISC_SUTHERLAND
                case ('table', 'tab', 'data', '3')
                    visc_model = VISC_TABLE
                case default
                    call print_error("Unknown viscosity model: "//trim(val))
                end select
            case ('mu')
                read(val, *, iostat=ios2) mu_const
                if (ios2 /= 0) call print_error("Bad mu value: "//trim(val))
            case ('Re', 're')
                read(val, *, iostat=ios2) Re_ref
                if (ios2 /= 0) call print_error("Bad Re value: "//trim(val))
            case ('Pr', 'pr')
                read(val, *, iostat=ios2) Pr
                if (ios2 /= 0) call print_error("Bad Pr value: "//trim(val))
            case ('Tw', 'tw')
                read(val, *, iostat=ios2) Twall
                if (ios2 /= 0) call print_error("Bad Tw value: "//trim(val))
            case ('cfl', 'CFL')
                read(val, *, iostat=ios2) cfl
                if (ios2 /= 0) call print_error("Bad cfl value: "//trim(val))
            case ('cfl_max', 'CFL_MAX')
                read(val, *, iostat=ios2) cfl_max
                if (ios2 /= 0) call print_error("Bad cfl_max value: "//trim(val))
            case ('max_steps')
                read(val, *, iostat=ios2) max_steps
                if (ios2 /= 0) call print_error("Bad max_steps value: "//trim(val))
            case ('eps_abs')
                read(val, *, iostat=ios2) eps_abs
                if (ios2 /= 0) call print_error("Bad eps_abs value: "//trim(val))
            case ('conv_norm', 'residual_norm')
                select case (trim(val))
                case ('max', 'linf', 'l_inf')
                    conv_norm = 'max'
                case ('l2', 'l_2')
                    conv_norm = 'l2'
                case default
                    call print_error("Unknown conv_norm: "//trim(val))
                end select
            case ('pa', 'Pa')
                read(val, *, iostat=ios2) pa
                if (ios2 /= 0) call print_error("Bad pa value: "//trim(val))
            case ('wall_bc', 'wall')
                select case (trim(val))
                case ('noslip', 'no-slip', 'no_slip')
                    visc_wall_slip = .false.
                case ('slip')
                    visc_wall_slip = .true.
                case default
                    call print_error("Unknown wall_bc: "//trim(val))
                end select
            case ('init_wall_tangent', 'wall_tangent')
                call visc_parse_logical(val, init_wall_tangent)
            case ('init_radial_equilibrium', 'radial_equilibrium')
                call visc_parse_logical(val, init_radial_equilibrium)
            case default
                ! 热物性相关键（thermo/table_*/gamma 等）由 solver_props 解析
                call prop_parse_config(key, val, handled)
                if (.not. handled) call print_info("Ignored config key: "//trim(key))
            end select
        end do
        close(unit)

        ! Re 数只对常数黏度模型有意义；Sutherland 与 table 模型直接由温度给黏度
        if (Re_ref > 0.0d0 .and. visc_model == VISC_CONST) then
            mu_const = rho_ref * a_ref * 1.0d0 / Re_ref   ! L_ref = 1 m
        end if
        if (Pr <= 0.0d0) then
            call print_error("Pr must be positive, reset to 0.72")
            Pr = 0.72d0
        end if
    end subroutine

    ! 拆分 "key value"。
    !
    ! 不用列表输入（read(line,*) key, val）：列表输入把 '/' 当作值结束符，
    ! 于是 "table_dir ./data/input" 会被截成 "."，路径类配置就错了。
    ! 这里手动扫描：第一个空白前的部分为键，其余（去掉行尾注释与成对引号）为值。
    subroutine visc_split_line(line, key, val)
        character(len=*), intent(in) :: line
        character(len=*), intent(out) :: key, val
        character(len=256) :: buf
        integer :: i, n, nend, k

        buf = adjustl(line)
        n = len_trim(buf)
        key = ''
        val = ''
        if (n == 0) return

        i = 1
        do while (i <= n .and. (buf(i:i) == ' ' .or. buf(i:i) == achar(9)))
            i = i + 1
        end do
        if (i > n) return
        nend = i
        do while (nend <= n .and. buf(nend:nend) /= ' ' .and. buf(nend:nend) /= achar(9))
            nend = nend + 1
        end do
        key = buf(i:nend-1)

        ! 值的起点：跳过键后面的空白
        i = nend
        do while (i <= n .and. (buf(i:i) == ' ' .or. buf(i:i) == achar(9)))
            i = i + 1
        end do
        if (i > n) return

        ! 去掉行尾注释：'#' 或 '!' 且其前一字符为空白
        do k = i, n
            if ((buf(k:k) == '#' .or. buf(k:k) == '!') .and. &
                (k == i .or. buf(k-1:k-1) == ' ' .or. buf(k-1:k-1) == achar(9))) then
                n = k - 1
                exit
            end if
        end do
        do while (n >= i .and. (buf(n:n) == ' ' .or. buf(n:n) == achar(9)))
            n = n - 1
        end do
        if (n < i) return
        val = buf(i:n)

        ! 去掉成对引号，兼容 table_dir "./data/input" 这类写法
        k = len_trim(val)
        if (k >= 2) then
            if ((val(1:1) == '"' .and. val(k:k) == '"') .or. &
                (val(1:1) == "'" .and. val(k:k) == "'")) then
                if (k == 2) then
                    val = ''
                else
                    val = val(2:k-1)
                end if
            end if
        end if
    end subroutine visc_split_line

    subroutine visc_parse_logical(val, flag)
        character(len=*), intent(in) :: val
        logical, intent(inout) :: flag
        integer :: ios
        select case (trim(val))
        case ('on', 'true', '.true.', '1', 'yes')
            flag = .true.
        case ('off', 'false', '.false.', '0', 'no')
            flag = .false.
        case default
            read(val, *, iostat=ios) flag
            if (ios /= 0) call print_error("Bad logical value: "//trim(val))
        end select
    end subroutine

    subroutine visc_init()
        if (visc_ready) return
        allocate(rho_cell(total_x,total_y), u_cell(total_x,total_y), v_cell(total_x,total_y))
        allocate(p_cell(total_x,total_y), T_cell(total_x,total_y))
        allocate(mu_cell(total_x,total_y), k_cell(total_x,total_y), tau_tt_cell(total_x,total_y))
        allocate(grad_uvT(total_x,total_y,3,2))
        visc_ready = .true.
        call visc_print_model()
    end subroutine

    subroutine visc_print_model()
        character(len=160) :: msg
        if (visc_model == VISC_OFF) then
            call print_log("Viscosity: OFF (Euler)")
        else if (visc_model == VISC_CONST) then
            write(msg, '(a,es12.4,a,f8.4)') &
                "Viscosity: CONST mu = ", mu_const, " Pa s, Pr = ", Pr
            call print_log(trim(msg))
        else if (visc_model == VISC_TABLE) then
            write(msg, '(a,f8.4)') &
                "Viscosity: TABLE mu(T) interpolation, Pr = ", Pr
            call print_log(trim(msg))
        else
            write(msg, '(a,es12.4,a,f8.4,a,f8.4)') &
                "Viscosity: Sutherland mu0 = ", suth_mu0, " Pa s, T0 = ", suth_T0, ", S = ", suth_S
            call print_log(trim(msg))
        end if
        if (visc_wall_slip) then
            call print_info("Viscous wall: SLIP (zero wall viscous flux)")
            return
        end if
        if (Twall > 0.0d0) then
            write(msg, '(a,f8.2,a)') "Isothermal wall Tw = ", Twall, " K"
        else
            write(msg, '(a)') "Adiabatic no-slip wall (viscous flux only)"
        end if
        call print_info(trim(msg))
    end subroutine

    ! 每步推进前更新单元中心原始量、黏性系数和中心差分梯度
    subroutine visc_prepare()
        integer :: x, y
        real(8) :: rho, u, v, p, T, mu, divv, grad(2)

        if (visc_model == VISC_OFF) return
        if (.not. visc_ready) call visc_init()

        do x = 1, total_x
            do y = 1, total_y
                call visc_prim_cell(x, y, rho, u, v, p, T)
                rho_cell(x,y) = rho
                u_cell(x,y) = u
                v_cell(x,y) = v
                p_cell(x,y) = p
                T_cell(x,y) = T
                mu = visc_mu(T)
                mu_cell(x,y) = mu
                ! 导热系数 k = mu cp(T)/Pr，cp 由热物性表（或常数 gamma）给出
                k_cell(x,y) = mu * prop_cp(T) / Pr
            end do
        end do

        do x = 1, total_x
            do y = 1, total_y
                call visc_lsq_grad(x, y, u_cell, grad)
                grad_uvT(x,y,1,:) = grad
                call visc_lsq_grad(x, y, v_cell, grad)
                grad_uvT(x,y,2,:) = grad
                call visc_lsq_grad(x, y, T_cell, grad)
                grad_uvT(x,y,3,:) = grad
                ! 轴对称 θθ 应力分量，用于径向动量几何源项
                divv = grad_uvT(x,y,1,1) + grad_uvT(x,y,2,2) &
                     + v_cell(x,y) / max(meshes(x,y)%center(2), 1.0d-12)
                tau_tt_cell(x,y) = 2.0d0 * mu_cell(x,y) * v_cell(x,y) &
                     / max(meshes(x,y)%center(2), 1.0d-12) &
                     - (2.0d0/3.0d0) * mu_cell(x,y) * divv
            end do
        end do
    end subroutine

    ! 黏性通量 F_v·n（调用者用 对流通量 - 黏性通量）
    function visc_flux(x, y, e) result(fv)
        integer, intent(in) :: x, y, e
        real(8) :: fv(4)
        real(8) :: n(2), d(2), dn
        real(8) :: gL(3,2), gR(3,2), gavg(3,2), gface(3,2)
        real(8) :: phiL(3), phiR(3)
        real(8) :: uR, vR, TR
        real(8) :: Ubc(4), rho_b, u_b, v_b, p_b, T_b
        real(8) :: mu_f, k_f, rf, uf, vf, divv
        real(8) :: tau_xx, tau_rr, tau_xr
        real(8) :: qx, qr
        integer :: nx, ny, i

        fv = 0.0d0
        if (visc_model == VISC_OFF) return

        n = meshes(x,y)%ne(:,e)
        nx = x + nb(1,e)
        ny = y + nb(2,e)

        phiL(1) = u_cell(x,y)
        phiL(2) = v_cell(x,y)
        phiL(3) = T_cell(x,y)
        gL = grad_uvT(x,y,:,:)

        if (nx < 1 .or. nx > total_x .or. ny < 1 .or. ny > total_y) then
            ! ---- 边界边 ----
            select case (e)
            case (1)
                ! 轴线：对称，且 r_edge = 0，黏性通量取零
                return
            case (3)
                ! 滑移壁面：黏性通量为零（用于隔离壁面边界层影响的数值验证）
                if (visc_wall_slip) return
                ! 壁面：无滑移、绝热（或给定壁温）
                uR = 0.0d0
                vR = 0.0d0
                if (Twall > 0.0d0) then
                    TR = prop_clamp_T(Twall)
                else
                    TR = T_cell(x,y)
                end if
                rho_b = rho_cell(x,y)
                u_b = uR
                v_b = vR
                p_b = p_cell(x,y)
                T_b = TR
                phiR(1) = uR
                phiR(2) = vR
                phiR(3) = TR
                gR = gL
                d = meshes(x,y)%face_center(:,e)
            case default
                ! 入口/出口：用原边界条件给出的面状态
                call bc_interpolat_face(x, y, e, Ubc)
                call visc_prim_from_U(Ubc, rho_b, u_b, v_b, p_b, T_b)
                phiR(1) = u_b
                phiR(2) = v_b
                phiR(3) = T_b
                gR = gL
                d = meshes(x,y)%face_center(:,e)
            end select
            dn = dot_product(d, n)
            if (abs(dn) < 1.0d-14) return
            gavg = gL
            do i = 1, 3
                gface(i,:) = gavg(i,:) + ((phiR(i) - phiL(i)) / dn - dot_product(gavg(i,:), n)) * n
            end do
            mu_f = visc_mu(0.5d0*(T_cell(x,y) + T_b))
            k_f = visc_k(mu_f, 0.5d0*(T_cell(x,y) + T_b))
            if (e == 3) then
                ! 壁面速度取无滑移值，黏性功在壁面上为零
                uf = 0.0d0
                vf = 0.0d0
            else
                uf = u_b
                vf = v_b
            end if
            rf = meshes(x,y)%r_edge(e)
            if (rf < 1.0d-12) return
        else
            ! ---- 内部边：中心差分 ----
            uR = u_cell(nx,ny)
            vR = v_cell(nx,ny)
            TR = T_cell(nx,ny)
            phiR(1) = uR
            phiR(2) = vR
            phiR(3) = TR
            gR = grad_uvT(nx,ny,:,:)
            d = meshes(nx,ny)%center - meshes(x,y)%center
            dn = dot_product(d, n)
            if (abs(dn) < 1.0d-14) return
            gavg = 0.5d0 * (gL + gR)
            do i = 1, 3
                gface(i,:) = gavg(i,:) + ((phiR(i) - phiL(i)) / dn - dot_product(gavg(i,:), n)) * n
            end do
            mu_f = 0.5d0 * (mu_cell(x,y) + mu_cell(nx,ny))
            k_f = 0.5d0 * (k_cell(x,y) + k_cell(nx,ny))
            uf = 0.5d0 * (u_cell(x,y) + u_cell(nx,ny))
            vf = 0.5d0 * (v_cell(x,y) + v_cell(nx,ny))
            rf = meshes(x,y)%r_edge(e)
            if (rf < 1.0d-12) return
        end if

        divv = gface(1,1) + gface(2,2) + vf / rf
        tau_xx = 2.0d0 * mu_f * gface(1,1) - (2.0d0/3.0d0) * mu_f * divv
        tau_rr = 2.0d0 * mu_f * gface(2,2) - (2.0d0/3.0d0) * mu_f * divv
        tau_xr = mu_f * (gface(1,2) + gface(2,1))
        qx = -k_f * gface(3,1)
        qr = -k_f * gface(3,2)

        ! F_v·n = Fv*nx + Gv*nr
        fv(1) = 0.0d0
        fv(2) = tau_xx * n(1) + tau_xr * n(2)
        fv(3) = tau_xr * n(1) + tau_rr * n(2)
        fv(4) = (uf * tau_xx + vf * tau_xr - qx) * n(1) &
              + (uf * tau_xr + vf * tau_rr - qr) * n(2)
    end function

    ! 径向动量黏性几何源项：S_v = [0,0,-tau_tt/r,0]
    function visc_source(x, y) result(sv)
        integer, intent(in) :: x, y
        real(8) :: sv(4)
        sv = 0.0d0
        if (visc_model == VISC_OFF) return
        sv(3) = -tau_tt_cell(x,y) / max(meshes(x,y)%center(2), 1.0d-12)
    end function

    ! 显式推进的黏性扩散系数（用于时间步长限制）
    function visc_diffusivity(x, y) result(nu_eff)
        integer, intent(in) :: x, y
        real(8) :: nu_eff, nu, alpha
        nu_eff = 0.0d0
        if (visc_model == VISC_OFF) return
        nu = mu_cell(x,y) / max(rho_cell(x,y), 1.0d-12)
        ! 热扩散率 alpha = k/(rho cv)，cv = cp - R
        alpha = k_cell(x,y) / max(rho_cell(x,y) * prop_cv(T_cell(x,y)), 1.0d-30)
        nu_eff = max(4.0d0/3.0d0 * nu, alpha)
    end function

    ! 动力黏度：const / sutherland / table（mu(T) 表插值）
    function visc_mu(T) result(mu)
        real(8), intent(in) :: T
        real(8) :: mu, Ts
        Ts = max(T, 1.0d-6)
        if (visc_model == VISC_CONST) then
            mu = mu_const
        else if (visc_model == VISC_SUTHERLAND) then
            mu = suth_mu0 * (Ts/suth_T0)**1.5d0 * (suth_T0 + suth_S) / (Ts + suth_S)
        else if (visc_model == VISC_TABLE) then
            mu = prop_mu(Ts)
        else
            mu = 0.0d0
        end if
    end function

    ! 导热系数 k = mu cp(T)/Pr
    function visc_k(mu, T) result(k)
        real(8), intent(in) :: mu, T
        real(8) :: k
        k = mu * prop_cp(T) / Pr
    end function

    subroutine visc_prim_cell(x, y, rho, u, v, p, T)
        integer, intent(in) :: x, y
        real(8), intent(out) :: rho, u, v, p, T
        call visc_prim_from_U(meshes(x,y)%U, rho, u, v, p, T)
    end subroutine

    subroutine visc_prim_from_U(Ucons, rho, u, v, p, T)
        real(8), intent(in) :: Ucons(4)
        real(8), intent(out) :: rho, u, v, p, T
        real(8) :: a, H
        call prop_prim(Ucons, rho, u, v, p, T, a, H)
    end subroutine

    ! 单元中心最小二乘梯度（与 MUSCL 的 LSQ 相同，但不加限制器）
    subroutine visc_lsq_grad(x, y, phi, grad)
        integer, intent(in) :: x, y
        real(8), intent(in) :: phi(:,:)
        real(8), intent(out) :: grad(2)
        real(8) :: b(2), d(2), den

        b = 0.0d0
        if (x > 1) then
            d = meshes(x-1,y)%center - meshes(x,y)%center
            den = max(dot_product(d,d), 1.0d-30)
            b = b + d * (phi(x-1,y) - phi(x,y)) / den
        end if
        if (x < total_x) then
            d = meshes(x+1,y)%center - meshes(x,y)%center
            den = max(dot_product(d,d), 1.0d-30)
            b = b + d * (phi(x+1,y) - phi(x,y)) / den
        end if
        if (y > 1) then
            d = meshes(x,y-1)%center - meshes(x,y)%center
            den = max(dot_product(d,d), 1.0d-30)
            b = b + d * (phi(x,y-1) - phi(x,y)) / den
        end if
        if (y < total_y) then
            d = meshes(x,y+1)%center - meshes(x,y)%center
            den = max(dot_product(d,d), 1.0d-30)
            b = b + d * (phi(x,y+1) - phi(x,y)) / den
        end if
        grad = matmul(meshes(x,y)%Minv, b)
    end subroutine

end module solver_visc
