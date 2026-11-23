program nozzle_2d_mesh_gen

    use mesh_hilgenstock

    implicit none

    character(len=8)::arg
    character(len=64)::path_in, path_out
    integer::len, i

    character(len=32)::symbol
    real(8)::n_real
    integer::ios = 1

    ! 解析输入参数得到输入输出目录
    len = iargc()
    do i = 1, len, 2
        call getarg(i, arg)
        if (arg == "-i") then
            call getarg(i + 1, path_in)
        else if (arg == "-o") then
            call getarg(i + 1, path_out)
        else
            print *, "Unknown argument ", arg
        endif
    enddo

    open(10, file=trim(path_in) // '/nozzle.conf', status='old', action='read')
    do
        read(10, *, iostat=ios) symbol, n_real
        select case (trim(symbol))
        case ('LL')
            LL = n_real
        case ('LR')
            LR = n_real
        case ('omega')
            omega = n_real
        case ('sigma')
            sigma = n_real
        case ('nL')
            nL = int(n_real)
        case ('nR')
            nR = int(n_real)
        case ('nY')
            nY = int(n_real)
        case ('ni')
            ni = int(n_real)
        case ('limit')
            limit = n_real
        case default
            write(*, '(a, 1x, a, 1x, a, 1x, a)') '[error]', '未知变量', symbol, '请检查配置文件'
        end select
        if (ios /= 0) exit
    enddo

    call mesh_load_design_points(trim(path_in) // '/nozzle.csv')
    call mesh_init
    call mesh_output_vtk3(trim(path_out) // '/mesh_no_fix.vtk')
    call mesh_fix

    call mesh_output_vtk3(trim(path_out) // '/nozzle_mesh.vtk')
    call mesh_output_plot3d(trim(path_out) // '/nozzle_mesh.xyz')

    call mesh_clean

    close(10)

    write(*, '(a, 1x, a)') '[info]', '生成完成，程序将在5秒内退出...'
    call sleep(5)

end program nozzle_2d_mesh_gen
