program solver

    use solver_general
    use solver_muscl
    use solver_roe
    use solver_step
    use solver_init

    implicit none

    character(len=128) :: mesh_path
    character(len=128) :: output_path = "./data/output/solution.dat"
    character(len=128) :: config_path = "./data/input/solver.conf"
    character(len=128) :: info
    character(len=4) :: param
    integer :: n_param, i, j, x, y, counter = 0
    real(8) :: flux(4,4)
    real(8) :: res(4)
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
    call sol_field_init

    n_int = max(1, (total_x - 2) * (total_y - 2))
    n_bnd = max(1, total_x * total_y - n_int)
    ! res_ref = 1.0d0
    n_conv = 0

    converged = .false.
    diverged = .false.
    do while (counter < max_steps)
        res = 0
        call step_update_dt
        
        do x = 1, total_x
            do y = 1, total_y
                flux = 0.0
                do j = 1, 4
                    flux(:,j) = roe_flux(x, y, j)
                end do
                call step_explicit_test(x, y, flux(:,1), flux(:,2), flux(:,3), flux(:,4), res)
            end do
        end do
        counter = counter + 1
        call step_commit

        if (mod(counter, 100) == 0) then
            write(info, '(a,1x,i8)') "steps", counter
            call print_info(info)
            ! write(info, '("Dt = ", 1pe12.4)') dt
            ! call print_info(info)
            ! write(res_info, '("HH entropy fix", 1x, i8, 1x, "times")') hh_trig
            ! call print_info(trim(res_info))
            ! write(res_info, '("H entropy fix", 1x, i8, 1x, "times")') h_trig
            ! call print_info(trim(res_info))
            write(info, '(a,4(1pe12.4,1x))') "res ", res
            call print_info(trim(info))
        end if

        ! 先检查是否已经发散，避免 NaN 被当成"残差为 0 已收敛"
        if (any(res /= res)) then
            call print_error("Residual became NaN, solution diverged")
            diverged = .true.
            exit
        end if

        ! 收敛判据：缩放残差或特征量归一化残差，连续 n_consec 步满足
        if (all(res < eps_abs)) then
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

    call print_log("Calculation complete")
    call save_field_data(output_path)
    call print_info("Exit in 5 seconds")
    call sleep(5)

end program solver
