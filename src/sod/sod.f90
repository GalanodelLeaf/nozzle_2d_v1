!=======================================================================
! 一维 Sod 激波管测试程序
!
! 目的：用有精确解的 Sod 问题检验现有二维求解器中的两个核心算法
!       1) Roe 近似 Riemann 通量（含熵修正）
!       2) MUSCL 重构（最小二乘梯度 + Barth-Jespersen 限制器）
!
! 做法：把 src/solver/solver_roe.f90 与 src/solver/solver.muscl.f90 的
!       公式逐项搬到一维 Cartesian 网格上（见 sod_roe.f90 / sod_muscl.f90），
!       在 x=0.5 处放置初始间断，推进到 t=0.2，与 sod_exact.f90 的精确解
!       逐单元比较，输出 L1/L2/Linf 误差、总变差和守恒误差。
!
! 用法示例：
!   sod1d                                  ! 200 单元、二阶 MUSCL、RK3
!   sod1d --n 100 --order 1                ! 一阶迎风（Roe）对照
!   sod1d --n 200 --no-limiter             ! 关闭限制器，观察振荡
!   sod1d --n 200 --roe-density standard   ! 标准 Roe 平均密度
!   sod1d --selftest                       ! 运行内置单元测试
!=======================================================================

program sod1d

    use sod_general
    use sod_muscl
    use sod_roe
    use sod_exact
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

    implicit none

    ! 鬼单元层数：二阶重构 + 限制器最多用到相邻两层
    integer, parameter :: ng = 2

    ! ---------------- 运行参数 ----------------
    integer :: n = 200                 ! 单元数
    real(8) :: t_end = 0.2d0           ! 结束时刻
    real(8) :: cfl = 0.4d0             ! CFL 数
    integer :: order = 2               ! 1 = 一阶，2 = MUSCL 二阶
    logical :: use_limiter = .true.    ! 是否使用 Barth-Jespersen 限制器
    integer :: dens_mode = ROE_DENSITY_PROJECT
    integer :: ent_mode = ENTROPY_PROJECT
    integer :: time_mode = 3           ! 1 = 前向 Euler，3 = SSP-RK3
    real(8) :: trans_p_ratio = 0.1d0   ! transonic 算例的下游/上游压力比
    logical :: selftest = .false.
    logical :: quiet = .false.
    character(len=256) :: outdir = "data/output/sod"
    character(len=64) :: tag = ""
    character(len=32) :: case_name = "sod"   ! sod | transonic

    ! ---------------- 物理量与网格 ----------------
    real(8) :: gam
    real(8) :: dx
    type(prim) :: wl, wr                 ! 初始左右状态
    type(prim) :: ps_state
    real(8) :: ps, us                    ! 星区压力、接触面速度
    integer :: i_grid

    ! ---------------- 数值解数组 ----------------
    real(8), allocatable :: xc(:)
    real(8), allocatable :: U(:, :), U0(:, :), U1(:, :), U2(:, :)
    real(8), allocatable :: K1(:, :), K2(:, :), K3(:, :)
    real(8), allocatable :: grad(:, :)
    real(8), allocatable :: face_flux(:, :)
    real(8), allocatable :: rho_ex(:), u_ex(:), p_ex(:), e_ex(:)
    real(8), allocatable :: rho_num(:), u_num(:), p_num(:)

    ! ---------------- 时间推进与统计 ----------------
    real(8) :: t, dt
    integer :: step
    integer :: n_fallback = 0
    logical :: ok
    character(len=256) :: path
    character(len=80) :: lim_name, dens_name, ent_name, time_name
    integer :: ios

    gam = gam_default
    call parse_args()
    call setup_case()

    if (selftest) then
        call run_selftest()
        stop
    end if

    ! 输出目录：目录已存在时 mkdir 会返回非零，忽略即可
    call execute_command_line('mkdir "'//trim(outdir)//'" 2>nul', exitstat=ios)

    dx = (x_domain_right - x_domain_left) / real(n, 8)
    allocate(xc(1 - ng:n + ng))
    allocate(U(3, 1 - ng:n + ng), U0(3, 1 - ng:n + ng))
    allocate(U1(3, 1 - ng:n + ng), U2(3, 1 - ng:n + ng))
    allocate(K1(3, 1 - ng:n + ng), K2(3, 1 - ng:n + ng), K3(3, 1 - ng:n + ng))
    allocate(grad(3, 1 - ng:n + ng), face_flux(3, 0:n))
    allocate(rho_ex(n), u_ex(n), p_ex(n), e_ex(n))
    allocate(rho_num(n), u_num(n), p_num(n))
    grad = 0.0d0

    do i_grid = 1 - ng, n + ng
        xc(i_grid) = x_domain_left + (real(i_grid, 8) - 0.5d0) * dx
    end do

    ! 初始条件：x < 0.5 为高压区，x > 0.5 为低压区
    do i_grid = 1, n
        if (xc(i_grid) < x_diaphragm) then
            call prim_to_cons(wl, gam, U(:, i_grid))
        else
            call prim_to_cons(wr, gam, U(:, i_grid))
        end if
    end do
    call fill_ghost(U)

    call exact_star(wl, wr, gam, ps, us)

    ! 名称用于输出文件和报告
    if (use_limiter) then
        lim_name = "bj"
    else
        lim_name = "nolim"
    end if
    if (dens_mode == ROE_DENSITY_STANDARD) then
        dens_name = "std"
    else
        dens_name = "proj"
    end if
    select case (ent_mode)
    case (ENTROPY_HARTEN)
        ent_name = "harten"
    case (ENTROPY_PROJECT)
        ent_name = "proj"
    case default
        ent_name = "none"
    end select
    if (time_mode == 1) then
        time_name = "euler"
    else
        time_name = "rk3"
    end if
    if (len_trim(tag) == 0) then
        write(tag, '(a,"_n",i0,"_o",i0,"_",a,"_",a,"_",a,"_",a)') &
            trim(case_name), n, order, trim(lim_name), trim(dens_name), trim(ent_name), trim(time_name)
    end if

    if (.not. quiet) then
        write(*, '(a)') ""
        call sod_log("==================================================")
        call sod_log("1D Riemann test: Roe flux + MUSCL reconstruction")
        write(*, '(a,a)') "  case           = ", trim(case_name)
        write(*, '(a,i0)') "  cells n        = ", n
        write(*, '(a,f10.4)') "  final time     = ", t_end
        write(*, '(a,f8.3)') "  CFL            = ", cfl
        write(*, '(a,i0)') "  spatial order  = ", order
        write(*, '(a,a)') "  limiter        = ", trim(lim_name)
        write(*, '(a,a)') "  Roe density    = ", trim(dens_name)
        write(*, '(a,a)') "  entropy fix    = ", trim(ent_name)
        write(*, '(a,a)') "  time marching  = ", trim(time_name)
        call sod_log("==================================================")
    end if

    ! ---------------- 时间推进 ----------------
    call roe_reset_diagnostics()
    t = 0.0d0
    step = 0
    do while (t < t_end - 1.0d-14)
        call compute_dt(U, dt)
        if (t + dt > t_end) dt = t_end - t
        if (dt <= 0.0d0) exit

        if (time_mode == 1) then
            ! 前向 Euler，与现有二维求解器一致
            call compute_rhs(U, K1)
            U0 = U + dt * K1
            U = U0
        else
            ! SSP-RK3 (Shu-Osher)
            call compute_rhs(U, K1)
            U1 = U + dt * K1
            call fill_ghost(U1)

            call compute_rhs(U1, K2)
            U2 = 0.75d0 * U + 0.25d0 * (U1 + dt * K2)
            call fill_ghost(U2)

            call compute_rhs(U2, K3)
            U = (1.0d0 / 3.0d0) * U + (2.0d0 / 3.0d0) * (U2 + dt * K3)
        end if
        call fill_ghost(U)

        t = t + dt
        step = step + 1

        call check_state(U, ok)
        if (.not. ok) then
            call sod_error("non-positive density/pressure or NaN detected")
            write(*, '(a,i0,a,es12.4)') "  at step ", step, ", t = ", t
            error stop 1
        end if
    end do

    ! ---------------- 与精确解比较 ----------------
    call exact_star(wl, wr, gam, ps, us)
    do i_grid = 1, n
        call exact_sample(xc(i_grid), t_end, wl, wr, gam, ps, us, ps_state)
        rho_ex(i_grid) = ps_state%rho
        u_ex(i_grid) = ps_state%u
        p_ex(i_grid) = ps_state%p
        e_ex(i_grid) = specific_internal_energy(ps_state, gam)
    end do

    call write_outputs()

    if (.not. quiet) then
        call sod_log("Calculation complete")
    end if

contains

    !-------------------------------------------------------------------
    ! 命令行解析
    !-------------------------------------------------------------------
    subroutine parse_args()
        integer :: narg, iarg, ios2
        character(len=256) :: arg, val

        narg = command_argument_count()
        iarg = 1
        do while (iarg <= narg)
            call get_command_argument(iarg, arg)
            iarg = iarg + 1
            select case (trim(arg))
            case ("--help", "-h")
                call print_help()
                stop
            case ("--selftest")
                selftest = .true.
            case ("--quiet")
                quiet = .true.
            case ("--no-limiter")
                use_limiter = .false.
            case ("--n")
                call next_value(iarg, narg, val)
                read(val, *, iostat=ios2) n
                if (ios2 /= 0) call fatal("invalid value for --n: "//trim(val))
            case ("--case")
                call next_value(iarg, narg, val)
                case_name = trim(val)
            case ("--t")
                call next_value(iarg, narg, val)
                read(val, *, iostat=ios2) t_end
                if (ios2 /= 0) call fatal("invalid value for --t: "//trim(val))
            case ("--cfl")
                call next_value(iarg, narg, val)
                read(val, *, iostat=ios2) cfl
                if (ios2 /= 0) call fatal("invalid value for --cfl: "//trim(val))
            case ("--p-ratio")
                call next_value(iarg, narg, val)
                read(val, *, iostat=ios2) trans_p_ratio
                if (ios2 /= 0) call fatal("invalid value for --p-ratio: "//trim(val))
            case ("--order")
                call next_value(iarg, narg, val)
                read(val, *, iostat=ios2) order
                if (ios2 /= 0) call fatal("invalid value for --order: "//trim(val))
            case ("--roe-density")
                call next_value(iarg, narg, val)
                select case (trim(val))
                case ("project")
                    dens_mode = ROE_DENSITY_PROJECT
                case ("standard")
                    dens_mode = ROE_DENSITY_STANDARD
                case default
                    call fatal("--roe-density must be project or standard")
                end select
            case ("--entropy")
                call next_value(iarg, narg, val)
                select case (trim(val))
                case ("project")
                    ent_mode = ENTROPY_PROJECT
                case ("harten")
                    ent_mode = ENTROPY_HARTEN
                case ("none")
                    ent_mode = ENTROPY_NONE
                case default
                    call fatal("--entropy must be project, harten or none")
                end select
            case ("--time")
                call next_value(iarg, narg, val)
                select case (trim(val))
                case ("rk3")
                    time_mode = 3
                case ("euler")
                    time_mode = 1
                case default
                    call fatal("--time must be rk3 or euler")
                end select
            case ("--out")
                call next_value(iarg, narg, outdir)
            case ("--tag")
                call next_value(iarg, narg, tag)
            case default
                call fatal("unknown argument: "//trim(arg))
            end select
        end do

        if (n < 8) call fatal("--n must be >= 8")
        if (order /= 1 .and. order /= 2) call fatal("--order must be 1 or 2")
        if (cfl <= 0.0d0 .or. cfl > 1.0d0) call fatal("--cfl must be in (0,1]")
        if (t_end <= 0.0d0) call fatal("--t must be positive")
    end subroutine

    ! 根据 --case 设置左右初始状态
    subroutine setup_case()
        real(8) :: p_ratio, rho_r, a_l, a_r, u_r

        select case (trim(case_name))
        case ("sod")
            ! 标准 Sod：左高压静止，右低压静止
            wl = prim(1.0d0, 0.0d0, 1.0d0)
            wr = prim(0.125d0, 0.0d0, 0.1d0)
        case ("transonic")
            ! 纯左行跨声速稀疏波：左右状态在同一条等熵线上，
            ! 右状态是稀疏波扇的下游（尾部）状态，满足 u_R - a_R > 0。
            ! 这样 u-a 在扇区内由负变正，Roe 熵修正条件
            ! lambda_L < 0 < lambda_R 会被真正触发。
            wl = prim(1.0d0, 0.0d0, 1.0d0)
            if (trans_p_ratio <= 0.0d0 .or. trans_p_ratio >= 1.0d0) then
                call fatal("--p-ratio must be in (0,1) for the transonic case")
            end if
            p_ratio = trans_p_ratio
            rho_r = wl%rho * p_ratio**(1.0d0 / gam)
            a_l = sound_speed(wl, gam)
            a_r = sqrt(gam * p_ratio * wl%p / rho_r)
            u_r = wl%u + 2.0d0 * (a_l - a_r) / (gam - 1.0d0)
            wr = prim(rho_r, u_r, p_ratio * wl%p)
            if (u_r - a_r <= 0.0d0) then
                call fatal("transonic case: right state is not supersonic")
            end if
        case default
            call fatal("unknown case: "//trim(case_name)//" (use sod or transonic)")
        end select
    end subroutine

    subroutine next_value(iarg, narg, val)
        integer, intent(inout) :: iarg
        integer, intent(in) :: narg
        character(len=*), intent(out) :: val

        if (iarg > narg) call fatal("missing value for option")
        call get_command_argument(iarg, val)
        iarg = iarg + 1
    end subroutine

    subroutine fatal(msg)
        character(len=*), intent(in) :: msg
        call sod_error(msg)
        error stop 1
    end subroutine

    subroutine print_help()
        write(*, '(a)') "Usage: sod1d [options]"
        write(*, '(a)') ""
        write(*, '(a)') "  --n <int>              number of cells (default 200)"
        write(*, '(a)') "  --case <name>          sod | transonic (default sod)"
        write(*, '(a)') "  --t <real>             final time (default 0.2)"
        write(*, '(a)') "  --cfl <real>           CFL number (default 0.4)"
        write(*, '(a)') "  --p-ratio <real>       transonic case pressure ratio pR/pL (default 0.1)"
        write(*, '(a)') "  --order <1|2>          spatial order (default 2)"
        write(*, '(a)') "  --no-limiter           disable Barth-Jespersen limiter"
        write(*, '(a)') "  --roe-density <mode>   project | standard (default project)"
        write(*, '(a)') "  --entropy <mode>       project | harten | none (default project)"
        write(*, '(a)') "  --time <mode>          rk3 | euler (default rk3)"
        write(*, '(a)') "  --out <dir>            output directory (default data/output/sod)"
        write(*, '(a)') "  --tag <name>           output file tag"
        write(*, '(a)') "  --selftest             run built-in unit tests"
        write(*, '(a)') "  --quiet                suppress console report"
        write(*, '(a)') "  --help                 show this message"
    end subroutine

    !-------------------------------------------------------------------
    ! 网格/边界/残差
    !-------------------------------------------------------------------
    subroutine fill_ghost(Uarr)
        real(8), intent(inout) :: Uarr(3, 1 - ng:n + ng)
        integer :: k

        ! 左右均为零梯度外推（透射边界）
        do k = 1, ng
            Uarr(:, 1 - k) = Uarr(:, 1)
            Uarr(:, n + k) = Uarr(:, n)
        end do
    end subroutine

    subroutine compute_dt(Uarr, dt_out)
        real(8), intent(in) :: Uarr(3, 1 - ng:n + ng)
        real(8), intent(out) :: dt_out
        type(prim) :: w
        real(8) :: smax_local
        integer :: i

        smax_local = 0.0d0
        do i = 1, n
            call cons_to_prim(Uarr(:, i), gam, w)
            smax_local = max(smax_local, abs(w%u) + sound_speed(w, gam))
        end do
        dt_out = cfl * dx / max(smax_local, tiny_pos)
    end subroutine

    subroutine compute_rhs(Uin, res)
        real(8), intent(in) :: Uin(3, 1 - ng:n + ng)
        real(8), intent(out) :: res(3, 1 - ng:n + ng)
        real(8) :: Ul(3), Ur(3), xf, flux_face(3)
        type(prim) :: wtmp
        integer :: f, i

        res = 0.0d0

        if (order == 2) then
            call muscl_gradients(Uin, xc, 1 - ng, n + ng, grad, use_limiter)
        end if

        do f = 0, n
            xf = x_domain_left + real(f, 8) * dx
            if (order == 2) then
                call muscl_face(Uin, xc, grad, f, f + 1, xf, Ul, Ur, 1 - ng, n + ng)
            else
                Ul = Uin(:, f)
                Ur = Uin(:, f + 1)
            end if

            ! 重构后若出现非物理状态，在该面退化为了一阶，保证计算不中断
            call cons_to_prim(Ul, gam, wtmp)
            if (wtmp%rho <= tiny_pos .or. wtmp%p <= tiny_pos) then
                Ul = Uin(:, f)
                n_fallback = n_fallback + 1
            end if
            call cons_to_prim(Ur, gam, wtmp)
            if (wtmp%rho <= tiny_pos .or. wtmp%p <= tiny_pos) then
                Ur = Uin(:, f + 1)
                n_fallback = n_fallback + 1
            end if

            call roe_flux(Ul, Ur, gam, flux_face, dens_mode, ent_mode)
            face_flux(:, f) = flux_face
        end do

        do i = 1, n
            res(:, i) = -(face_flux(:, i) - face_flux(:, i - 1)) / dx
        end do
    end subroutine

    subroutine check_state(Uarr, good)
        real(8), intent(in) :: Uarr(3, 1 - ng:n + ng)
        logical, intent(out) :: good
        type(prim) :: w
        integer :: i

        good = .true.
        do i = 1, n
            if (Uarr(1, i) <= tiny_pos) then
                good = .false.
                return
            end if
            call cons_to_prim(Uarr(:, i), gam, w)
            if (w%p <= tiny_pos) then
                good = .false.
                return
            end if
            if (ieee_is_nan(Uarr(1, i)) .or. ieee_is_nan(Uarr(2, i)) .or. &
                ieee_is_nan(Uarr(3, i))) then
                good = .false.
                return
            end if
        end do
    end subroutine

    !-------------------------------------------------------------------
    ! 误差统计与文件输出
    !-------------------------------------------------------------------
    subroutine write_outputs()
        real(8) :: l1(3), l2(3), linf(3)
        real(8) :: q_ex(3), q_num(3), diff
        real(8) :: tv_num, tv_ex, e_int
        real(8) :: max_rho, min_rho, max_p, min_p
        real(8) :: mass0, mass1, mom0, mom1, en0, en1
        real(8) :: mass_rel, mom_abs, en_rel
        real(8) :: x, w_ex
        real(8) :: x_sonic, w_sonic, rho_s, u_s, p_s, rho_s_ex, u_s_ex, p_s_ex
        real(8) :: l1_sonic, entropy_err_sonic, s_num, s_ex
        integer :: i, k, m, u_file, i_sonic

        ! ---- 误差范数 ----
        do k = 1, 3
            l1(k) = 0.0d0
            l2(k) = 0.0d0
            linf(k) = 0.0d0
        end do
        do i = 1, n
            call cons_to_prim(U(:, i), gam, ps_state)
            q_num = [ps_state%rho, ps_state%u, ps_state%p]
            q_ex = [rho_ex(i), u_ex(i), p_ex(i)]
            rho_num(i) = ps_state%rho
            u_num(i) = ps_state%u
            p_num(i) = ps_state%p
            do k = 1, 3
                diff = q_num(k) - q_ex(k)
                l1(k) = l1(k) + abs(diff) * dx
                l2(k) = l2(k) + diff**2 * dx
                linf(k) = max(linf(k), abs(diff))
            end do
        end do
        l2 = sqrt(l2)

        ! ---- 声速点（x=0.5）附近的诊断：跨声速稀疏波算例的核心指标 ----
        x_sonic = x_diaphragm
        i_sonic = 1
        do i = 1, n - 1
            if (xc(i) <= x_sonic .and. xc(i + 1) >= x_sonic) then
                i_sonic = i
                exit
            end if
        end do
        w_sonic = (x_sonic - xc(i_sonic)) / dx
        rho_s = (1.0d0 - w_sonic) * rho_num(i_sonic) + w_sonic * rho_num(i_sonic + 1)
        u_s = (1.0d0 - w_sonic) * u_num(i_sonic) + w_sonic * u_num(i_sonic + 1)
        p_s = (1.0d0 - w_sonic) * p_num(i_sonic) + w_sonic * p_num(i_sonic + 1)

        call exact_sample(x_sonic, t_end, wl, wr, gam, ps, us, ps_state)
        rho_s_ex = ps_state%rho
        u_s_ex = ps_state%u
        p_s_ex = ps_state%p

        l1_sonic = 0.0d0
        entropy_err_sonic = 0.0d0
        do i = 1, n
            if (abs(xc(i) - x_sonic) <= 0.05d0) then
                l1_sonic = l1_sonic + abs(rho_num(i) - rho_ex(i)) * dx
                s_num = p_num(i) / rho_num(i)**gam
                s_ex = p_ex(i) / rho_ex(i)**gam
                entropy_err_sonic = max(entropy_err_sonic, abs(s_num - s_ex))
            end if
        end do

        ! ---- 总变差 ----
        tv_num = 0.0d0
        do i = 1, n - 1
            tv_num = tv_num + abs(U(1, i + 1) - U(1, i))
        end do
        tv_ex = 0.0d0
        m = 2001
        do i = 1, m - 1
            x = x_domain_left + real(i - 1, 8) * (x_domain_right - x_domain_left) / real(m - 1, 8)
            call exact_sample(x, t_end, wl, wr, gam, ps, us, ps_state)
            w_ex = ps_state%rho
            x = x_domain_left + real(i, 8) * (x_domain_right - x_domain_left) / real(m - 1, 8)
            call exact_sample(x, t_end, wl, wr, gam, ps, us, ps_state)
            tv_ex = tv_ex + abs(ps_state%rho - w_ex)
        end do

        ! ---- 极值 ----
        max_rho = maxval(U(1, 1:n))
        min_rho = minval(U(1, 1:n))
        max_p = -huge(1.0d0)
        min_p = huge(1.0d0)
        do i = 1, n
            call cons_to_prim(U(:, i), gam, ps_state)
            max_p = max(max_p, ps_state%p)
            min_p = min(min_p, ps_state%p)
        end do

        ! ---- 守恒性（波未到边界时质量/动量/能量应守恒） ----
        mass0 = 0.5d0 * (wl%rho + wr%rho)
        mom0 = 0.5d0 * (wl%rho * wl%u + wr%rho * wr%u)
        en0 = 0.5d0 * (wl%p / (gam - 1.0d0) + 0.5d0 * wl%rho * wl%u**2 + &
                       wr%p / (gam - 1.0d0) + 0.5d0 * wr%rho * wr%u**2)
        mass1 = dx * sum(U(1, 1:n))
        mom1 = dx * sum(U(2, 1:n))
        en1 = dx * sum(U(3, 1:n))
        mass_rel = abs(mass1 - mass0) / max(abs(mass0), tiny_pos)
        mom_abs = abs(mom1 - mom0)
        en_rel = abs(en1 - en0) / max(abs(en0), tiny_pos)

        ! ---- CSV：逐单元数值解 + 精确解 ----
        path = trim(outdir)//"/"//trim(tag)//".csv"
        open(newunit=u_file, file=trim(path), status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call sod_error("cannot open "//trim(path))
            error stop 1
        end if
        write(u_file, '(a)') "x,rho,u,p,e,rho_exact,u_exact,p_exact,e_exact"
        do i = 1, n
            call cons_to_prim(U(:, i), gam, ps_state)
            e_int = specific_internal_energy(ps_state, gam)
            write(u_file, '(*(es24.15:,","))') xc(i), ps_state%rho, ps_state%u, ps_state%p, e_int, &
                rho_ex(i), u_ex(i), p_ex(i), e_ex(i)
        end do
        close(u_file)

        ! ---- CSV：细网格精确解，供绘图使用 ----
        path = trim(outdir)//"/"//trim(tag)//"_exact.csv"
        open(newunit=u_file, file=trim(path), status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call sod_error("cannot open "//trim(path))
            error stop 1
        end if
        write(u_file, '(a)') "x,rho,u,p,e"
        m = 2001
        do i = 1, m
            x = x_domain_left + real(i - 1, 8) * (x_domain_right - x_domain_left) / real(m - 1, 8)
            call exact_sample(x, t_end, wl, wr, gam, ps, us, ps_state)
            e_int = specific_internal_energy(ps_state, gam)
            write(u_file, '(*(es24.15:,","))') x, ps_state%rho, ps_state%u, ps_state%p, e_int
        end do
        close(u_file)

        ! ---- 关键指标汇总（key=value，便于脚本解析） ----
        path = trim(outdir)//"/"//trim(tag)//"_summary.txt"
        open(newunit=u_file, file=trim(path), status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            call sod_error("cannot open "//trim(path))
            error stop 1
        end if
        write(u_file, '(a,i0)') "n=", n
        write(u_file, '(a,es24.15)') "dx=", dx
        write(u_file, '(a,es24.15)') "t_end=", t_end
        write(u_file, '(a,es24.15)') "cfl=", cfl
        write(u_file, '(a,i0)') "order=", order
        write(u_file, '(a,a)') "limiter=", trim(lim_name)
        write(u_file, '(a,a)') "roe_density=", trim(dens_name)
        write(u_file, '(a,a)') "entropy=", trim(ent_name)
        write(u_file, '(a,a)') "case=", trim(case_name)
        write(u_file, '(a,a)') "time=", trim(time_name)
        write(u_file, '(a,i0)') "steps=", step
        write(u_file, '(a,i0)') "positivity_fallbacks=", n_fallback
        write(u_file, '(a,i0)') "entropy_fix_count=", roe_entropy_fix_count()
        write(u_file, '(a,es24.15)') "l1_rho=", l1(1)
        write(u_file, '(a,es24.15)') "l1_u=", l1(2)
        write(u_file, '(a,es24.15)') "l1_p=", l1(3)
        write(u_file, '(a,es24.15)') "l2_rho=", l2(1)
        write(u_file, '(a,es24.15)') "l2_u=", l2(2)
        write(u_file, '(a,es24.15)') "l2_p=", l2(3)
        write(u_file, '(a,es24.15)') "linf_rho=", linf(1)
        write(u_file, '(a,es24.15)') "linf_u=", linf(2)
        write(u_file, '(a,es24.15)') "linf_p=", linf(3)
        write(u_file, '(a,es24.15)') "tv_rho_num=", tv_num
        write(u_file, '(a,es24.15)') "tv_rho_exact=", tv_ex
        write(u_file, '(a,es24.15)') "max_rho=", max_rho
        write(u_file, '(a,es24.15)') "min_rho=", min_rho
        write(u_file, '(a,es24.15)') "max_p=", max_p
        write(u_file, '(a,es24.15)') "min_p=", min_p
        write(u_file, '(a,es24.15)') "mass_rel_error=", mass_rel
        write(u_file, '(a,es24.15)') "momentum_abs_error=", mom_abs
        write(u_file, '(a,es24.15)') "energy_rel_error=", en_rel
        write(u_file, '(a,es24.15)') "p_star=", ps
        write(u_file, '(a,es24.15)') "u_star=", us
        write(u_file, '(a,es24.15)') "sonic_x=", x_sonic
        write(u_file, '(a,es24.15)') "sonic_rho_num=", rho_s
        write(u_file, '(a,es24.15)') "sonic_rho_exact=", rho_s_ex
        write(u_file, '(a,es24.15)') "sonic_u_num=", u_s
        write(u_file, '(a,es24.15)') "sonic_u_exact=", u_s_ex
        write(u_file, '(a,es24.15)') "sonic_p_num=", p_s
        write(u_file, '(a,es24.15)') "sonic_p_exact=", p_s_ex
        write(u_file, '(a,es24.15)') "sonic_rho_abs_error=", abs(rho_s - rho_s_ex)
        write(u_file, '(a,es24.15)') "l1_rho_sonic=", l1_sonic
        write(u_file, '(a,es24.15)') "max_entropy_error_sonic=", entropy_err_sonic
        close(u_file)

        if (.not. quiet) then
            write(*, '(a)') ""
            write(*, '(a,5x,a,12x,a,12x,a)') "  metric", "rho", "u", "p"
            write(*, '(a,3(1x,es13.5))') "  L1   ", l1(1), l1(2), l1(3)
            write(*, '(a,3(1x,es13.5))') "  L2   ", l2(1), l2(2), l2(3)
            write(*, '(a,3(1x,es13.5))') "  Linf ", linf(1), linf(2), linf(3)
            write(*, '(a,i0,a,es10.3,a,es10.3)') "  steps = ", step, ", TV(rho) = ", tv_num, &
                ", exact TV = ", tv_ex
            write(*, '(a,es10.3,a,es10.3)') "  mass rel err = ", mass_rel, ", energy rel err = ", en_rel
            write(*, '(a,i0)') "  positivity fallbacks = ", n_fallback
            write(*, '(a,i0)') "  entropy fix triggered = ", roe_entropy_fix_count()
            write(*, '(a,es10.3,a,es10.3,a,es10.3)') "  sonic |err| rho/u/p = ", &
                abs(rho_s - rho_s_ex), " / ", abs(u_s - u_s_ex), " / ", abs(p_s - p_s_ex)
            write(*, '(a,es10.3,a,es10.3)') "  L1(rho) near sonic = ", l1_sonic, &
                ", max |s-s_ex| = ", entropy_err_sonic
            write(*, '(a,a)') "  output = ", trim(path)
        end if
    end subroutine

    !-------------------------------------------------------------------
    ! 内置单元测试
    !-------------------------------------------------------------------
    subroutine run_selftest()
        logical :: pass
        type(prim) :: wl0, wr0, wtest, wtmp
        real(8) :: ps_t, us_t, Ul(3), Ur(3), F(3), Fex(3)
        real(8) :: xf
        real(8), allocatable :: Ut(:, :), xs(:), gr(:, :)
        integer :: lo, hi, nb, i

        pass = .true.
        write(*, '(a)') ""
        call sod_log("Running built-in self-tests ...")

        wl0 = prim(1.0d0, 0.0d0, 1.0d0)
        wr0 = prim(0.125d0, 0.0d0, 0.1d0)

        ! 1. 精确 Riemann 解：与文献值比较
        call exact_star(wl0, wr0, gam_default, ps_t, us_t)
        call check_close("exact p*", ps_t, 0.303130178050647d0, 1.0d-8, pass)
        call check_close("exact u*", us_t, 0.927452620048950d0, 1.0d-8, pass)
        call exact_sample(0.65d0, 0.2d0, wl0, wr0, gam_default, ps_t, us_t, wtmp)
        call check_close("exact rho*L @x=0.65", wtmp%rho, 0.426319428178495d0, 1.0d-8, pass)
        call check_close("exact p*   @x=0.65", wtmp%p, 0.303130178050647d0, 1.0d-8, pass)
        call exact_sample(0.75d0, 0.2d0, wl0, wr0, gam_default, ps_t, us_t, wtmp)
        call check_close("exact rho*R @x=0.75", wtmp%rho, 0.265573711705307d0, 1.0d-8, pass)
        call exact_sample(0.95d0, 0.2d0, wl0, wr0, gam_default, ps_t, us_t, wtmp)
        call check_close("exact right state @x=0.95", wtmp%rho, 0.125d0, 1.0d-12, pass)
        call exact_sample(0.05d0, 0.2d0, wl0, wr0, gam_default, ps_t, us_t, wtmp)
        call check_close("exact left state  @x=0.05", wtmp%rho, 1.0d0, 1.0d-12, pass)
        call check_close("f(p*) = 0", pressure_function(ps_t, wl0, gam_default) + &
                         pressure_function(ps_t, wr0, gam_default) + wr0%u - wl0%u, 0.0d0, 1.0d-12, pass)

        ! 2. Roe 通量的一致性：UL = UR 时必须退化为物理通量
        wtest = prim(1.3d0, 0.4d0, 0.9d0)
        call prim_to_cons(wtest, gam_default, Ul)
        call physical_flux(Ul, gam_default, Fex)
        call roe_flux(Ul, Ul, gam_default, F, dens_mode, ent_mode)
        call check_close("Roe flux consistency", maxval(abs(F - Fex)), 0.0d0, 1.0d-12, pass)

        ! 3. MUSCL：常数场梯度、面值必须为零扰动
        nb = 8
        lo = 1 - ng
        hi = nb + ng
        allocate(Ut(3, lo:hi), xs(lo:hi), gr(3, lo:hi))
        do i = lo, hi
            xs(i) = 0.25d0 + (real(i, 8) - 0.5d0) * 0.125d0
            Ut(1, i) = 1.7d0
            Ut(2, i) = 0.2d0
            Ut(3, i) = 3.1d0
        end do
        call muscl_gradients(Ut, xs, lo, hi, gr, .true.)
        call check_close("MUSCL constant gradient", maxval(abs(gr)), 0.0d0, 1.0d-14, pass)

        ! 4. MUSCL：线性场必须精确重构（限制器不应削减线性场）
        do i = lo, hi
            Ut(1, i) = 1.0d0 + 0.2d0 * xs(i)
            Ut(2, i) = 0.3d0 * xs(i)
            Ut(3, i) = 2.0d0 + 0.5d0 * xs(i)
        end do
        call muscl_gradients(Ut, xs, lo, hi, gr, .true.)
        call check_close("MUSCL linear grad 1", gr(1, 4), 0.2d0, 1.0d-12, pass)
        call check_close("MUSCL linear grad 2", gr(2, 4), 0.3d0, 1.0d-12, pass)
        call check_close("MUSCL linear grad 3", gr(3, 4), 0.5d0, 1.0d-12, pass)
        xf = 0.5d0 * (xs(4) + xs(5))
        call muscl_face(Ut, xs, gr, 4, 5, xf, Ul, Ur, lo, hi)
        call check_close("MUSCL face left", Ul(1), 1.0d0 + 0.2d0 * xf, 1.0d-12, pass)
        call check_close("MUSCL face right", Ur(1), 1.0d0 + 0.2d0 * xf, 1.0d-12, pass)

        ! 5. 熵修正不改变均匀流：左右状态相同
        call roe_flux(Ul, Ul, gam_default, F, ROE_DENSITY_PROJECT, ENTROPY_HARTEN)
        call physical_flux(Ul, gam_default, Fex)
        call check_close("Harten fix uniform flow", maxval(abs(F - Fex)), 0.0d0, 1.0d-13, pass)

        deallocate(Ut, xs, gr)

        if (pass) then
            write(*, '(a)') ""
            call sod_log("ALL SELF-TESTS PASSED")
        else
            write(*, '(a)') ""
            call sod_error("SELF-TEST FAILED")
            error stop 1
        end if
    end subroutine

    subroutine check_close(name, got, want, tol, pass)
        character(len=*), intent(in) :: name
        real(8), intent(in) :: got, want, tol
        logical, intent(inout) :: pass
        real(8) :: scale, err

        scale = max(1.0d0, abs(want))
        err = abs(got - want)
        if (err <= tol * scale) then
            write(*, '(a,1x,a,1x,a,es10.3)') "[SOD][PASS]", name, "err=", err
        else
            write(*, '(a,1x,a,1x,a,es10.3,a,es10.3)') "[SOD][FAIL]", name, "err=", err, " tol=", tol * scale
            pass = .false.
        end if
    end subroutine

end program sod1d
