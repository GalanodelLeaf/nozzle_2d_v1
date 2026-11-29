! ============================================================
! 热物性参数表模块
!
! 职责：
!   1. 读取“温度-物性”两列数据表（组员生成的 mu(T)、cp(T)、gamma(T) 表），
!      文件允许有空行、注释行（# ! %）和文本表头；
!   2. 提供线性插值 / 对数-对数插值（黏度用），超出表范围时按端点值截断
!      （clamp），并统计截断次数；
!   3. 以统一接口向求解器提供热物性，供对流通量、黏性通量、边界条件、
!      时间步长和隐式推进调用。
!
! 两种热力学模型（由 solver.conf 的 thermo 键选择）：
!   THERMO_CONST : 量热完全气体
!       gamma = gam_const，cp = gamma R/(gamma-1)，cv = cp - R，
!       e = cv T，h = cp T，a² = gamma R T。
!       与改造前完全一致，作为回归基准。
!   THERMO_TABLE : 变比热（热完全气体），物性由表插值
!       cp = cp_tab(T)，cv = cp - R（R 为常数），
!       e(T) = ∫ cv dT（梯形积分，参考点 e(Tmin) = cv(Tmin)*Tmin），
!       h = e + R T，p = rho R T，a² = gamma_tab(T) R T。
!
! 守恒量到原始量的换算（prop_prim）：
!   由 U 求比内能 e = E/rho - |V|²/2，再反查 T = T(e)（表单调，二分查找），
!   最后 p = rho R T、a = a(T)。常数比热模型下 T = e/cv，与原来的
!   p = (gamma-1)(E - rho|V|²/2) 完全等价。
!
! 说明：cp 表与 gamma 表由不同拟合得到，二者隐含的 R 略有差异（约 0.2%）。
! 本模块用 cp 表确定能量/焓并取 cv = cp - R，用 gamma 表确定声速
! （a² = gamma R T），两者各自用在最需要的位置。
!
! 依赖：只 use solver_general 中的 R 与打印接口，避免模块循环依赖。
! ============================================================
module solver_props

    use solver_general, only: R, print_info, print_log, print_error
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

    implicit none

    ! ---------------- 模型开关 ----------------
    integer, parameter :: THERMO_CONST = 0
    integer, parameter :: THERMO_TABLE = 1

    integer, parameter :: INTERP_LINEAR = 0
    integer, parameter :: INTERP_LOGLOG = 1

    integer :: thermo_model = THERMO_CONST
    real(8) :: gam_const = 1.16d0    ! 常数比热模型的比热比（可由 gamma 键覆盖）
    real(8) :: gam_init = 1.16d0     ! 一维等熵初场用的比热比（表模式下也给初场）

    ! ---------------- 表配置 ----------------
    character(len=256) :: table_dir = './data/input'
    character(len=256) :: mu_table_file = 'transportData_fr_mu.txt'
    character(len=256) :: cp_table_file = 'transportData_fr_cp.txt'
    character(len=256) :: gam_table_file = 'transportData_fr_gamma.txt'
    integer :: mu_interp = INTERP_LOGLOG

    ! ---------------- 一维物性表 ----------------
    type :: PropTable
        integer :: n = 0                 ! 节点数
        real(8), allocatable :: x(:)     ! 节点温度 [K]
        real(8), allocatable :: f(:)     ! 节点物性值
        real(8) :: xmin = 0.0d0          ! 自变量下界
        real(8) :: xmax = 0.0d0          ! 自变量上界
        integer :: interp = INTERP_LINEAR
        integer :: n_clamp = 0           ! 超出表范围被截断的调用次数
        logical :: warned = .false.
        character(len=64) :: label = ''
    end type PropTable

    type(PropTable) :: mu_tab      ! mu(T)   [Pa s]，仅在黏性模型为 table 时加载
    type(PropTable) :: cp_tab      ! cp(T)   [J/(kg K)]
    type(PropTable) :: gam_tab     ! gamma(T)
    type(PropTable) :: e_tab       ! e(T)，由 cp 表积分得到（自变量仍为 T）
    type(PropTable) :: h_tab       ! h(T) = e + R T

    real(8) :: Tab_Tmin = 0.0d0    ! 已加载物性表的温度下界
    real(8) :: Tab_Tmax = 0.0d0    ! 已加载物性表的温度上界
    logical :: props_ready = .false.
    logical :: mu_ready = .false.

contains

    ! ========================================================
    ! 配置解析：由 solver.conf 的解析器在遇到未知键时调用，
    ! handled 返回 .true. 表示该键属于热物性模块。
    ! ========================================================
    subroutine prop_parse_config(key, val, handled)
        character(len=*), intent(in) :: key, val
        logical, intent(out) :: handled
        integer :: ios

        handled = .true.
        select case (trim(key))
        case ('thermo', 'thermo_model', 'property', 'properties')
            select case (trim(val))
            case ('const', 'constant', 'caloric', 'perfect', '0')
                thermo_model = THERMO_CONST
            case ('table', 'tab', 'variable', 'real', '1')
                thermo_model = THERMO_TABLE
            case default
                handled = .false.
                call print_error("Unknown thermo model: "//trim(val))
            end select
        case ('gamma', 'gam')
            read(val, *, iostat=ios) gam_const
            if (ios /= 0) call print_error("Bad gamma value: "//trim(val))
            if (gam_const <= 1.0d0) then
                call print_error("gamma must be > 1, reset to 1.16")
                gam_const = 1.16d0
            end if
        case ('gamma_init', 'gam_init')
            read(val, *, iostat=ios) gam_init
            if (ios /= 0) call print_error("Bad gamma_init value: "//trim(val))
            if (gam_init <= 1.0d0) then
                call print_error("gamma_init must be > 1, reset to 1.16")
                gam_init = 1.16d0
            end if
        case ('table_dir', 'table_path')
            table_dir = val
        case ('mu_table', 'mu_file')
            mu_table_file = val
        case ('cp_table', 'cp_file')
            cp_table_file = val
        case ('gamma_table', 'gam_table', 'gamma_file')
            gam_table_file = val
        case ('mu_interp', 'table_interp')
            select case (trim(val))
            case ('linear', 'lin', '0')
                mu_interp = INTERP_LINEAR
            case ('loglog', 'log-log', 'log', '1')
                mu_interp = INTERP_LOGLOG
            case default
                call print_error("Unknown mu_interp: "//trim(val))
            end select
        case default
            handled = .false.
        end select
    end subroutine prop_parse_config

    ! ========================================================
    ! 加载物性表。need_mu_table 表示黏性模型选了 table，需要 mu(T) 表。
    ! 表文件缺失或格式错误时终止计算（物性错误无法靠迭代修正）。
    ! ========================================================
    subroutine prop_init(need_mu_table)
        logical, intent(in), optional :: need_mu_table
        logical :: need_mu, ok

        need_mu = .false.
        if (present(need_mu_table)) need_mu = need_mu_table
        if (props_ready) return

        if (thermo_model == THERMO_TABLE) then
            call table_load(cp_tab, prop_table_path(cp_table_file), 'cp(T) [J/(kg K)]', &
                            INTERP_LINEAR, ok)
            if (.not. ok) call props_fatal(cp_table_file)
            call table_load(gam_tab, prop_table_path(gam_table_file), 'gamma(T)', &
                            INTERP_LINEAR, ok)
            if (.not. ok) call props_fatal(gam_table_file)
            call props_build_energy_tables()
            Tab_Tmin = cp_tab%xmin
            Tab_Tmax = cp_tab%xmax
            call props_check_consistency()
        end if

        if (need_mu) then
            call table_load(mu_tab, prop_table_path(mu_table_file), 'mu(T) [Pa s]', &
                            mu_interp, ok)
            if (.not. ok) call props_fatal(mu_table_file)
            mu_ready = .true.
            if (Tab_Tmax <= Tab_Tmin) then
                Tab_Tmin = mu_tab%xmin
                Tab_Tmax = mu_tab%xmax
            end if
        end if

        props_ready = .true.
        call prop_print_summary()
    end subroutine prop_init

    subroutine props_fatal(name)
        character(len=*), intent(in) :: name
        call print_error("Failed to load property table: "//trim(name))
        call print_error("Check table_dir / *_table keys in solver.conf")
        error stop 1
    end subroutine props_fatal

    ! 由 cp 表积分得到 e(T)、h(T)。
    ! cp 在节点间线性，因此 cv = cp - R 也线性，e 的积分可写成解析式：
    !   e(T) = e_i + cv_i*dT + 0.5*s*dT²，s = (cv_{i+1} - cv_i)/(T_{i+1} - T_i)
    ! 节点值 e_i 用梯形积分给出，区间内用上式精确求值（de/dT = cv 严格成立）。
    subroutine props_build_energy_tables()
        integer :: i, n
        real(8) :: dT, cvi, cvi1

        if (cp_tab%n < 2) return
        n = cp_tab%n
        allocate(e_tab%x(n), e_tab%f(n))
        allocate(h_tab%x(n), h_tab%f(n))
        e_tab%n = n
        h_tab%n = n
        e_tab%x = cp_tab%x
        h_tab%x = cp_tab%x
        e_tab%interp = INTERP_LINEAR
        h_tab%interp = INTERP_LINEAR
        e_tab%label = 'e(T)'
        h_tab%label = 'h(T)'

        ! 参考点：e(Tmin) = cv(Tmin)*Tmin，使表模式与常数比热模型在表下端一致
        e_tab%f(1) = (cp_tab%f(1) - R) * cp_tab%x(1)
        do i = 1, n - 1
            dT = cp_tab%x(i+1) - cp_tab%x(i)
            cvi = cp_tab%f(i) - R
            cvi1 = cp_tab%f(i+1) - R
            if (cvi <= 0.0d0 .or. cvi1 <= 0.0d0) then
                call print_error("cp table gives non-positive cv = cp - R")
                call print_error("Check the units of cp (expect J/(kg K)) and R = 409.56")
                error stop 1
            end if
            ! 梯形积分（cp 线性）
            e_tab%f(i+1) = e_tab%f(i) + 0.5d0*(cvi + cvi1)*dT
        end do
        h_tab%f = e_tab%f + R*e_tab%x

        e_tab%xmin = e_tab%x(1)
        e_tab%xmax = e_tab%x(n)
        h_tab%xmin = h_tab%x(1)
        h_tab%xmax = h_tab%x(n)
    end subroutine props_build_energy_tables

    ! 检查 cp 表与 gamma 表的隐含气体常数是否一致（只提示，不中断）
    subroutine props_check_consistency()
        real(8) :: R_cp, R_mid, R_mid2
        character(len=200) :: msg
        integer :: n

        if (cp_tab%n < 2 .or. gam_tab%n < 2) return
        n = gam_tab%n
        R_cp = cp_tab%f(n)*(gam_tab%f(n) - 1.0d0)/gam_tab%f(n)
        R_mid = cp_tab%f(1)*(gam_tab%f(1) - 1.0d0)/gam_tab%f(1)
        R_mid2 = 0.5d0*(R_cp + R_mid)
        if (abs(R_mid2 - R) > 0.02d0*R) then
            write(msg, '(a,f10.3,a,f10.3,a)') "cp/gamma tables imply R = ", R_mid2, &
                ", but code R = ", R, " (check units)"
            call print_info(trim(msg))
        end if
    end subroutine props_check_consistency

    subroutine prop_print_summary()
        character(len=220) :: msg

        if (thermo_model == THERMO_TABLE) then
            write(msg, '(a,f8.4,a,es12.4,a,es12.4)') "Thermo: VARIABLE cp table, T = ", &
                Tab_Tmin, " .. ", Tab_Tmax, " K, gam(T) from table"
            call print_log(trim(msg))
            write(msg, '(a,i5,a,es12.4,a,es12.4,a)') "cp: ", cp_tab%n, " nodes, cp = ", &
                cp_tab%f(1), " .. ", cp_tab%f(cp_tab%n), " J/(kg K)"
            call print_info(trim(msg))
            write(msg, '(a,i5,a,f8.5,a,f8.5)') "gam: ", gam_tab%n, " nodes, gamma = ", &
                gam_tab%f(1), " .. ", gam_tab%f(gam_tab%n)
            call print_info(trim(msg))
        else
            write(msg, '(a,f8.5,a)') "Thermo: CALORICALLY PERFECT gas, gamma = ", gam_const, &
                " (activate tables with: thermo table)"
            call print_log(trim(msg))
        end if
        if (mu_ready) then
            write(msg, '(a,i5,a,es12.4,a,es12.4,a)') "mu: ", mu_tab%n, " nodes, mu = ", &
                mu_tab%f(1), " .. ", mu_tab%f(mu_tab%n), " Pa s"
            call print_info(trim(msg))
        end if
    end subroutine prop_print_summary

    ! ========================================================
    ! 物性接口
    ! ========================================================

    ! 动力黏度（仅在黏性模型为 table 时由 solver_visc 调用）
    function prop_mu(T) result(mu)
        real(8), intent(in) :: T
        real(8) :: mu
        if (mu_tab%n > 0) then
            mu = table_eval(mu_tab, T)
        else
            mu = 0.0d0
        end if
    end function prop_mu

    ! 定压比热
    function prop_cp(T) result(cp)
        real(8), intent(in) :: T
        real(8) :: cp
        if (thermo_model == THERMO_TABLE .and. cp_tab%n > 0) then
            cp = table_eval(cp_tab, T)
        else
            cp = gam_const * R / (gam_const - 1.0d0)
        end if
    end function prop_cp

    ! 定容比热：cv = cp - R
    function prop_cv(T) result(cv)
        real(8), intent(in) :: T
        real(8) :: cv
        cv = prop_cp(T) - R
    end function prop_cv

    ! 比热比（用于声速，来自 gamma 表）
    function prop_gam(T) result(g)
        real(8), intent(in) :: T
        real(8) :: g
        if (thermo_model == THERMO_TABLE .and. gam_tab%n > 0) then
            g = table_eval(gam_tab, T)
        else
            g = gam_const
        end if
    end function prop_gam

    ! 比热比（由 cp/cv 得到，用于 p = (gam-1) rho e 形式的雅可比和扩散系数）
    function prop_gam_cv(T) result(g)
        real(8), intent(in) :: T
        real(8) :: g, cp
        if (thermo_model == THERMO_TABLE .and. cp_tab%n > 0) then
            cp = table_eval(cp_tab, T)
            g = cp / max(cp - R, 1.0d-12)
        else
            g = gam_const
        end if
    end function prop_gam_cv

    ! 比内能 e(T)，含参考零点（表模式：对 cp 表解析积分）
    function prop_e(T) result(e)
        real(8), intent(in) :: T
        real(8) :: e, Ts, dt, s
        integer :: i
        if (thermo_model == THERMO_TABLE .and. cp_tab%n > 1) then
            Ts = min(max(T, cp_tab%xmin), cp_tab%xmax)
            i = table_locate(cp_tab%x, cp_tab%n, Ts)
            dt = Ts - cp_tab%x(i)
            s = (cp_tab%f(i+1) - cp_tab%f(i)) / (cp_tab%x(i+1) - cp_tab%x(i))
            e = e_tab%f(i) + (cp_tab%f(i) - R)*dt + 0.5d0*s*dt*dt
        else
            e = R / (gam_const - 1.0d0) * max(T, 0.0d0)
        end if
    end function prop_e

    ! 比焓 h = e + p/rho = e + R T
    function prop_h(T) result(h)
        real(8), intent(in) :: T
        real(8) :: h
        h = prop_e(T) + R*max(T, 0.0d0)
    end function prop_h

    ! 声速 a = sqrt(gamma R T)
    function prop_a(T) result(a)
        real(8), intent(in) :: T
        real(8) :: a
        a = sqrt(max(prop_gam(T) * R * max(T, 0.0d0), 1.0d-30))
    end function prop_a

    ! 由比内能反查温度（对 e(T) 的解析二次式求根）
    function prop_T_from_e(e) result(T)
        real(8), intent(in) :: e
        real(8) :: T
        if (thermo_model == THERMO_TABLE .and. e_tab%n > 1) then
            T = table_invert_quad(e_tab, e, .false.)
        else
            T = max(e, 0.0d0) * (gam_const - 1.0d0) / R
        end if
    end function prop_T_from_e

    ! 由比焓反查温度
    function prop_T_from_h(h) result(T)
        real(8), intent(in) :: h
        real(8) :: T
        if (thermo_model == THERMO_TABLE .and. h_tab%n > 1) then
            T = table_invert_quad(h_tab, h, .true.)
        else
            T = max(h, 0.0d0) * (gam_const - 1.0d0) / (gam_const * R)
        end if
    end function prop_T_from_h

    ! 对 ∫ f dT 形式的表反查温度：
    !   区间内 f(T) = f_i + s dT，累计量 = F_i + f_i dT + 0.5 s dT²
    ! 求解 dT 用数值稳定的形式 dT = 2 dF /(f_i + sqrt(f_i² + 2 s dF))
    function table_invert_quad(tab, val, use_cp) result(T)
        type(PropTable), intent(in) :: tab
        real(8), intent(in) :: val
        logical, intent(in) :: use_cp
        real(8) :: T, df, f0, s
        integer :: i

        if (val <= tab%f(1)) then
            T = tab%x(1)
            return
        end if
        if (val >= tab%f(tab%n)) then
            T = tab%x(tab%n)
            return
        end if
        i = table_locate(tab%f, tab%n, val)
        df = val - tab%f(i)
        if (use_cp) then
            ! h 的导数就是 cp
            f0 = cp_tab%f(i)
            s = (cp_tab%f(i+1) - cp_tab%f(i)) / (cp_tab%x(i+1) - cp_tab%x(i))
        else
            ! e 的导数就是 cv = cp - R
            f0 = cp_tab%f(i) - R
            s = (cp_tab%f(i+1) - cp_tab%f(i)) / (cp_tab%x(i+1) - cp_tab%x(i))
        end if
        T = tab%x(i) + 2.0d0*df / (f0 + sqrt(max(f0*f0 + 2.0d0*s*df, 1.0d-30)))
    end function table_invert_quad

    ! 把温度限制到物性表范围内（表模式）；常数模型只做非负保护
    function prop_clamp_T(T) result(Tc)
        real(8), intent(in) :: T
        real(8) :: Tc
        Tc = T
        if (thermo_model == THERMO_TABLE .and. cp_tab%n > 1) then
            Tc = min(max(T, cp_tab%xmin), cp_tab%xmax)
        else
            Tc = max(T, 0.0d0)
        end if
    end function prop_clamp_T

    ! 一维等熵初场用的比热比
    function prop_gam_init() result(g)
        real(8) :: g
        g = gam_init
    end function prop_gam_init

    ! 由 (rho, T, u, v) 组装总能量 E = rho(e(T) + |V|^2/2)
    function prop_total_energy(rho, T, u, v) result(Etot)
        real(8), intent(in) :: rho, T, u, v
        real(8) :: Etot
        Etot = rho * (prop_e(T) + 0.5d0*(u*u + v*v))
    end function prop_total_energy

    ! ========================================================
    ! 守恒量 -> 原始量（全求解器统一入口）
    !   U = [rho, rho u, rho v, E]
    !   H 为比总焓 (E+p)/rho，用于 Roe 平均
    ! ========================================================
    subroutine prop_prim(Ucons, rho, u, v, p, T, a, H)
        real(8), intent(in) :: Ucons(4)
        real(8), intent(out) :: rho, u, v, p, T, a, H
        real(8) :: eint

        rho = max(Ucons(1), 1.0d-12)
        u = Ucons(2) / rho
        v = Ucons(3) / rho
        eint = Ucons(4)/rho - 0.5d0*(u*u + v*v)
        T = prop_T_from_e(eint)
        p = max(rho * R * T, 1.0d-12)
        a = prop_a(T)
        H = (Ucons(4) + p) / rho
    end subroutine prop_prim

    ! 只取压力（比 prop_prim 略省一次声速计算）
    function prop_p_from_U(Ucons) result(p)
        real(8), intent(in) :: Ucons(4)
        real(8) :: p, rho, u, v, eint
        rho = max(Ucons(1), 1.0d-12)
        u = Ucons(2) / rho
        v = Ucons(3) / rho
        eint = Ucons(4)/rho - 0.5d0*(u*u + v*v)
        p = max(rho * R * prop_T_from_e(eint), 1.0d-12)
    end function prop_p_from_U

    ! ========================================================
    ! 表读取与插值（通用，可单独用于测试）
    ! ========================================================

    ! 读取两列数据表；注释/空行/非数值表头自动跳过
    subroutine table_load(tab, path, label, interp_mode, ok)
        type(PropTable), intent(inout) :: tab
        character(len=*), intent(in) :: path, label
        integer, intent(in) :: interp_mode
        logical, intent(out) :: ok
        integer :: unit, ios, i, n, nskip
        real(8) :: xv, fv
        character(len=512) :: line
        logical :: good, exists

        ok = .false.
        tab%label = label
        tab%interp = interp_mode
        tab%n = 0
        tab%n_clamp = 0
        tab%warned = .false.

        inquire(file=trim(path), exist=exists)
        if (.not. exists) then
            call print_error("Property table not found: "//trim(path))
            return
        end if

        open(newunit=unit, file=trim(path), status='old', action='read', iostat=ios)
        if (ios /= 0) then
            call print_error("Cannot open property table: "//trim(path))
            return
        end if

        ! 第一遍：统计有效数据行
        n = 0
        nskip = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            call table_parse_line(line, good, xv, fv)
            if (good) then
                n = n + 1
            else if (len_trim(line) > 0) then
                nskip = nskip + 1
            end if
        end do
        if (n < 2) then
            close(unit)
            call print_error("Property table has fewer than 2 data rows: "//trim(path))
            return
        end if

        ! 第二遍：读入数据
        if (allocated(tab%x)) deallocate(tab%x)
        if (allocated(tab%f)) deallocate(tab%f)
        allocate(tab%x(n), tab%f(n))
        rewind(unit)
        i = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            call table_parse_line(line, good, xv, fv)
            if (.not. good) cycle
            i = i + 1
            tab%x(i) = xv
            tab%f(i) = fv
        end do
        close(unit)
        tab%n = n

        ! 自变量必须严格单调递增，否则插值无意义
        do i = 1, n - 1
            if (tab%x(i+1) <= tab%x(i)) then
                call print_error("Property table x is not increasing at row: "//trim(path))
                call print_error("Check the first column (temperature) of the table")
                tab%n = 0
                return
            end if
        end do
        tab%xmin = tab%x(1)
        tab%xmax = tab%x(n)
        if (nskip > 0) then
            write(*, '(a,a,a,i4,a)') '[INFO] table ', trim(label), &
                ': skipped non-numeric rows = ', nskip, ''
        end if
        ok = .true.
    end subroutine table_load

    ! 解析一行两列数据；失败返回 good=.false.（注释/表头）
    subroutine table_parse_line(line, good, xv, fv)
        character(len=*), intent(in) :: line
        logical, intent(out) :: good
        real(8), intent(out) :: xv, fv
        character(len=512) :: buf
        integer :: ios, k

        good = .false.
        xv = 0.0d0
        fv = 0.0d0
        if (len_trim(line) == 0) return
        buf = adjustl(line)
        if (buf(1:1) == '#' .or. buf(1:1) == '!' .or. buf(1:1) == '%') return
        ! 逗号、分号、制表符统一成空格，兼容 CSV 风格
        do k = 1, len_trim(buf)
            if (buf(k:k) == ',' .or. buf(k:k) == ';' .or. buf(k:k) == achar(9)) buf(k:k) = ' '
        end do
        read(buf, *, iostat=ios) xv, fv
        if (ios /= 0) return
        if (ieee_is_nan(xv) .or. ieee_is_nan(fv)) return
        good = .true.
    end subroutine table_parse_line

    ! 二分查找区间下标 i：x(i) <= xv < x(i+1)，调用前需保证 xmin < xv < xmax
    integer function table_locate(x, n, xv) result(i)
        integer, intent(in) :: n
        real(8), intent(in) :: x(:), xv
        integer :: lo, hi, mid

        lo = 1
        hi = n
        do while (hi - lo > 1)
            mid = (lo + hi) / 2
            if (xv < x(mid)) then
                hi = mid
            else
                lo = mid
            end if
        end do
        i = lo
    end function table_locate

    ! 插值求值；超出范围按端点值截断
    function table_eval(tab, x) result(y)
        type(PropTable), intent(inout) :: tab
        real(8), intent(in) :: x
        real(8) :: y, t
        integer :: i

        if (tab%n < 1) then
            y = 0.0d0
            return
        end if
        if (tab%n == 1) then
            y = tab%f(1)
            return
        end if
        if (x < tab%xmin) then
            call table_count_clamp(tab, x)
            y = tab%f(1)
            return
        end if
        if (x > tab%xmax) then
            call table_count_clamp(tab, x)
            y = tab%f(tab%n)
            return
        end if

        i = table_locate(tab%x, tab%n, x)
        if (tab%interp == INTERP_LOGLOG .and. x > 0.0d0 .and. &
            tab%f(i) > 0.0d0 .and. tab%f(i+1) > 0.0d0) then
            t = (log(x) - log(tab%x(i))) / (log(tab%x(i+1)) - log(tab%x(i)))
            y = exp(log(tab%f(i)) + t*(log(tab%f(i+1)) - log(tab%f(i))))
        else
            t = (x - tab%x(i)) / (tab%x(i+1) - tab%x(i))
            y = tab%f(i) + t*(tab%f(i+1) - tab%f(i))
        end if
    end function table_eval

    ! 对单调递增的表反查自变量：已知 y 求 x
    function table_invert(tab, y) result(x)
        type(PropTable), intent(inout) :: tab
        real(8), intent(in) :: y
        real(8) :: x, t
        integer :: i

        if (tab%n < 1) then
            x = 0.0d0
            return
        end if
        if (tab%n == 1) then
            x = tab%x(1)
            return
        end if
        if (y < tab%f(1)) then
            x = tab%x(1)
            return
        end if
        if (y > tab%f(tab%n)) then
            x = tab%x(tab%n)
            return
        end if
        i = table_locate(tab%f, tab%n, y)
        t = (y - tab%f(i)) / (tab%f(i+1) - tab%f(i))
        x = tab%x(i) + t*(tab%x(i+1) - tab%x(i))
    end function table_invert

    ! 统计超范围调用，首次（或累计 10 万次）时提示
    subroutine table_count_clamp(tab, x)
        type(PropTable), intent(inout) :: tab
        real(8), intent(in) :: x
        tab%n_clamp = tab%n_clamp + 1
        if (.not. tab%warned) then
            tab%warned = .true.
            write(*, '(a,a,a,es12.4,a,es12.4,a)') '[INFO] table ', trim(tab%label), &
                ': x out of range, clamped. First x = ', x, ', valid = [', tab%xmin, ', ...]'
        end if
    end subroutine table_count_clamp

    ! 拼接表文件路径：已含目录分隔符或盘符时原样返回
    function prop_table_path(name) result(path)
        character(len=*), intent(in) :: name
        character(len=256) :: path
        integer :: k

        path = trim(adjustl(name))
        if (index(path, '/') > 0 .or. index(path, '\') > 0 .or. index(path, ':') > 0) return
        if (len_trim(table_dir) == 0) return
        k = len_trim(table_dir)
        if (table_dir(k:k) /= '/' .and. table_dir(k:k) /= '\') then
            path = trim(adjustl(table_dir))//'/'//trim(path)
        else
            path = trim(adjustl(table_dir))//trim(path)
        end if
    end function prop_table_path

end module solver_props
