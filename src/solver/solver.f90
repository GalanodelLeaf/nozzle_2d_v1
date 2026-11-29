program solver

    use solver_general
    use solver_props
    use solver_muscl
    use solver_roe
    use solver_visc
    use solver_step
    use solver_init
    use solver_lusgs
    use solver_output

    implicit none

    character(len=128) :: mesh_path
    character(len=128) :: output_path = "./data/output/solution.dat"
    character(len=128) :: config_path = "./data/input/solver.conf"
    character(len=128) :: info
    character(len=4) :: param
    integer :: n_param, i, j, x, y, counter = 0
    integer :: conv_unit
    real(8) :: flux(4,4)
    real(8) :: res(4), res_conv(4)
    ! real(8) :: res_ref(4), scale(4)
    ! real(8) :: rho0, a0, L0
    integer :: n_int, n_bnd, n_conv
    logical :: converged
    logical :: diverged

    n_param = iargc()
    do i = 1, n_param, 2
        call getarg(i, param)
        select case (trim(param))
        case ("-i")
            call getarg(i+1, mesh_path)
        case ("-o")
            call getarg(i+1, output_path)
        case ("-c")
            call getarg(i+1, config_path)
        case default
            call print_error("Unknown parameter:" // "'" // trim(param) // "'")
        end select
    enddo

    call print_log("<========== Nozzle 2D Solver ==========>")

    call load_vtk_mesh_point(mesh_path)
    call load_mesh
    call muscl_assemble_M
    ! visc_config 同时解析 solver.conf 中属于 solver_props 的键（thermo/table_*）
    call visc_config(config_path)
    ! 加载热物性表：黏性模型选 table 时才需要 mu(T)
    call prop_init(need_mu_table=(visc_model == VISC_TABLE))
    call visc_init
    call sol_field_init
    call visc_prepare
    call lusgs_init

    n_int = max(1, (total_x - 2) * (total_y - 2))
    n_bnd = max(1, total_x * total_y - n_int)
    ! res_ref = 1.0d0
    n_conv = 0

    ! 残差历史，便于收敛性后处理
    open(newunit=conv_unit, file=trim(output_path)//".csv", status='replace', action='write')
    write(conv_unit, '(a)') "step,res_rho,res_rhou,res_rhov,res_E,l2_rho,l2_rhou,l2_rhov,l2_E"

    converged = .false.
    diverged = .false.
    do while (counter < max_steps)
        res = 0
        res_l2 = 0.0d0
        res_count = 0
        ! 从配置文件给定的 cfl 起步，逐步爬升到 cfl_max。
        ! 轴对称轴线上 p/r 源项刚性较强，cfl 超过约 10 后轴线附近容易出现极限环。
        cfl = min(cfl_max, cfl + 0.02d0)
        call visc_prepare
        call step_update_dt
        ! call step_update_dt
        ! do x = 1, total_x
        !     do y = 1, total_y
        !         flux = 0.0
        !         do j = 1, 4
        !             ! 对流通量减去黏性通量：F_total = F_inv - F_visc
        !             flux(:,j) = roe_flux(x, y, j) - visc_flux(x, y, j)
        !         end do
        !         call step_explicit_test(x, y, flux(:,1), flux(:,2), flux(:,3), flux(:,4), res)
        !     end do
        ! end do
        ! res = 0        
        ! CFL 逐步放大；不想 ramp 就删掉这一行、把 cfl 设成常数
        call lusgs_assemble(res)
        call lusgs_solve
        call lusgs_update
        counter = counter + 1

        res_l2 = sqrt(res_l2 / real(max(res_count, 1), 8))
        if (trim(conv_norm) == 'l2') then
            res_conv = res_l2
        else
            res_conv = res
        end if

        if (mod(counter, 10) == 0) then
            write(conv_unit, '(i8,8(a,1pe16.8))') &
                counter, ",", res(1), ",", res(2), ",", res(3), ",", res(4), &
                ",", res_l2(1), ",", res_l2(2), ",", res_l2(3), ",", res_l2(4)
            flush(conv_unit)
        end if

        if (mod(counter, 100) == 0) then
            write(info, '(a,1x,i8)') "steps", counter
            call print_info(info)
            write(info, '(a,4(1pe12.4,1x))') "res ", res
            call print_info(trim(info))
            write(info, '(a,4(1pe12.4,1x))') "l2  ", res_l2
            call print_info(trim(info))
            write(info, '(a,4(i4,a,i4,1x))') "res at ", &
                res_pos(1,1), ",", res_pos(1,2), &
                res_pos(2,1), ",", res_pos(2,2), &
                res_pos(3,1), ",", res_pos(3,2), &
                res_pos(4,1), ",", res_pos(4,2)
            call print_info(trim(info))
        end if

        ! 先检查是否已经发散，避免 NaN 被当成"残差为 0 已收敛"
        if (any(res /= res) .or. any(res_l2 /= res_l2)) then
            call print_error("Residual became NaN, solution diverged")
            diverged = .true.
            exit
        end if

        ! 收敛判据：最大残差或全局 L2 残差，连续 n_consec 步满足
        if (all(res_conv < eps_abs)) then
            n_conv = n_conv + 1
        else
            n_conv = 0
        end if
        if (n_conv >= n_consec) then
            converged = .true.
            write(info, '(a,1x,i5,1x,a)') "Converged after", counter, "steps"
            call print_log(trim(info))
            exit
        end if
    end do
    if (.not. converged) then
        if (.not. diverged) then
            call print_error("Not converged after exceeding max iteration steps")
        end if
    end if
    close(conv_unit)

    call print_log("Calculation complete")
    call save_field_data(output_path)
    call save_flow_csv(trim(output_path)//".prim.csv")
    write(info, '(a,4(1pe12.4,1x))') "final res ", res
    call print_info(trim(info))
    write(info, '(a,4(1pe12.4,1x))') "final l2  ", res_l2
    call print_info(trim(info))
    write(info, '(a,a)') "convergence norm: ", trim(conv_norm)
    call print_info(trim(info))
    call print_info("Exit in 5 seconds")
    call sleep(5)

end program solver
