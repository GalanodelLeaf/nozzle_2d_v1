
! 定义一些全局变量、类型，以及对网格数据的读入、写出，提供打印调试信息方法

module solver_general

    implicit none

    ! 物性参数，可能之后会成为变量
    real(8), parameter :: R = 409.56
    real(8), parameter :: pc = 4d6
    real(8), parameter :: Tc = 3400
    real(8) :: pa = 101325d0              ! 出口环境压力，可由 solver.conf 覆盖
    real(8), parameter :: Ta = 300

    ! 计算控制参数（可由 data/input/solver.conf 覆盖）
    real(8) :: eps_abs = 1d-4
    integer :: max_steps = 10000
    integer, parameter :: n_consec = 20       ! 连续满足阈值的步数
    real(8) :: cfl = 0.5d0
    real(8) :: cfl_max = 5.0d0       ! CFL 爬升上限，可由 solver.conf 覆盖

    ! 初始场选项（黏性算例建议关闭壁面切向速度、开启径向平衡）
    logical :: init_wall_tangent = .true.
    logical :: init_radial_equilibrium = .false.

    ! 残差参考参数
    real(8), parameter :: rho_ref = pc / (R * Tc)
    real(8), parameter :: a_ref   = sqrt(1.4d0 * pc / rho_ref)
    real(8), parameter :: U_ref(4) = [rho_ref, rho_ref*a_ref, rho_ref*a_ref, pc]
    real(8), parameter :: t_ref   = 1.0d0 / a_ref                                   ! L_ref = 1 m

    ! 4-----3
    ! |     | edge2
    ! |     |
    ! 1-----2
    !  edge1
    type :: QuadMesh
        ! 网格的几何量
        real(8) :: center(2)
        real(8) :: r_edge(4)
        real(8) :: c_to_edge(4)       ! 形心到四边的距离
        real(8) :: face_center(2,4)   ! 形心到面中点的向量
        real(8) :: edge_len(4)
        real(8) :: area
        real(8) :: ne(2,4)        ! 边的外法向单位向量
        real(8) :: Minv(2,2)      ! 最小二乘计算所需的几何矩阵
        ! 物性量
        real(8) :: gamma
        ! 守恒量
        real(8) :: U(4)           ! U = [rho, rho*u, rho*v, E]
        real(8) :: Unew(4)
        ! 计算控制参数
        real(8) :: dt_loc
    end type QuadMesh

    ! 边索引映射到邻居的相对方向向量
    integer, parameter :: nb(2,4) = reshape([0,-1,1,0,0,1,-1,0], shape=[2,4])

    ! 临时的网格点读入存储，在完成网格加载之后就释放，之后勿再调用
    real(8), allocatable :: mesh_points(:,:,:)
    ! 全局的网格数据结构，关键
    type(QuadMesh), target, allocatable :: meshes(:,:)
    integer :: total_x, total_y
    ! 最大残差所在单元，便于诊断（分量, x/y）
    integer :: res_pos(4,2) = 0
    ! 全局 L2 残差与内点数
    real(8) :: res_l2(4) = 0.0d0
    integer :: res_count = 0
    character(len=8) :: conv_norm = 'max'   ! max 或 l2
    
contains

    subroutine load_vtk_mesh_point(path)
        character(len=*), intent(in) :: path

        integer :: ios, i, j, empty
        character(len=32) :: space

        call print_log("Loading mesh points from vtk file")
        open(11, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) then
            print *, "[Error] Failed to open mesh file"
            return
        end if
        ! 前四行是无关信息
        do i = 1, 4
            read(11, *) space
        end do
        ! 维度信息
        read(11, *) space, total_x, total_y, empty
        read(11, *) space
        allocate(mesh_points(total_x, total_y, 2))
        ! 点坐标，行优先
        do j = 1, total_y
            do i = 1, total_x
                read(11, *) mesh_points(i, j, 1), &
                            mesh_points(i, j, 2), &
                            space
            end do
        end do
    end subroutine load_vtk_mesh_point

    subroutine load_mesh()
        real(8), parameter :: rot_mat(2,2) = reshape([0,-1,1,0], shape=[2,2])
        integer :: x, y
        real(8) :: p1(2), p2(2), p3(2), p4(2), tmp(2,1)
        real(8) :: v1(2), v2(2)
        type(QuadMesh) :: new_mesh

        call print_log("Loading mesh from points")
        allocate(meshes(total_x - 1, total_y - 1))
        do x = 1, total_x - 1
            do y = 1, total_y - 1
                p1 = mesh_points(x, y, :)
                p2 = mesh_points(x + 1, y, :)
                p3 = mesh_points(x + 1, y + 1, :)
                p4 = mesh_points(x, y + 1, :)
                new_mesh%edge_len(1) = norm2(p2 - p1)
                new_mesh%edge_len(2) = norm2(p3 - p2)
                new_mesh%edge_len(3) = norm2(p4 - p3)
                new_mesh%edge_len(4) = norm2(p1 - p4)
                ! 鞋带公式
                new_mesh%area = 0.5 * (p1(1)*p2(2) - p1(2)*p2(1) + &
                                       p2(1)*p3(2) - p2(2)*p3(1) + &
                                       p3(1)*p4(2) - p3(2)*p4(1) + &
                                       p4(1)*p1(2) - p4(2)*p1(1))
                ! 形心
                new_mesh%center(1) = ((p1(1)*p2(2) - p1(2)*p2(1)) * (p1(1) + p2(1)) + &
                                      (p2(1)*p3(2) - p2(2)*p3(1)) * (p2(1) + p3(1)) + &
                                      (p3(1)*p4(2) - p3(2)*p4(1)) * (p3(1) + p4(1)) + &
                                      (p4(1)*p1(2) - p4(2)*p1(1)) * (p4(1) + p1(1))) / (6.0 * new_mesh%area)
                new_mesh%center(2) = ((p1(1)*p2(2) - p1(2)*p2(1)) * (p1(2) + p2(2)) + &
                                      (p2(1)*p3(2) - p2(2)*p3(1)) * (p2(2) + p3(2)) + &
                                      (p3(1)*p4(2) - p3(2)*p4(1)) * (p3(2) + p4(2)) + &
                                      (p4(1)*p1(2) - p4(2)*p1(1)) * (p4(2) + p1(2))) / (6.0 * new_mesh%area)
                ! 形心到四边的距离，用面积法：h = 2 * A_tri / base = |v1 x v2| / base
                ! 注意是叉积的模，不是点积
                v1 = p1 - new_mesh%center
                v2 = p2 - new_mesh%center
                new_mesh%c_to_edge(1) = abs(v1(1)*v2(2) - v1(2)*v2(1)) / norm2(p1 - p2)
                v1 = p2 - new_mesh%center
                v2 = p3 - new_mesh%center
                new_mesh%c_to_edge(2) = abs(v1(1)*v2(2) - v1(2)*v2(1)) / norm2(p2 - p3)
                v1 = p3 - new_mesh%center
                v2 = p4 - new_mesh%center
                new_mesh%c_to_edge(3) = abs(v1(1)*v2(2) - v1(2)*v2(1)) / norm2(p3 - p4)
                v1 = p4 - new_mesh%center
                v2 = p1 - new_mesh%center
                new_mesh%c_to_edge(4) = abs(v1(1)*v2(2) - v1(2)*v2(1)) / norm2(p4 - p1)
                ! 外法向单位向量
                tmp = matmul(rot_mat, reshape((p2 - p1) / norm2(p2 - p1), shape=[2,1]))
                new_mesh%ne(:,1) = tmp(:,1)
                tmp = matmul(rot_mat, reshape((p3 - p2) / norm2(p3 - p2), shape=[2,1]))
                new_mesh%ne(:,2) = tmp(:,1)
                tmp = matmul(rot_mat, reshape((p4 - p3) / norm2(p4 - p3), shape=[2,1]))
                new_mesh%ne(:,3) = tmp(:,1)
                tmp = matmul(rot_mat, reshape((p1 - p4) / norm2(p1 - p4), shape=[2,1]))
                new_mesh%ne(:,4) = tmp(:,1)
                ! 四边中点的半径
                new_mesh%r_edge(1) = 0.5 * (p1(2) + p2(2))
                new_mesh%r_edge(2) = 0.5 * (p2(2) + p3(2))
                new_mesh%r_edge(3) = 0.5 * (p3(2) + p4(2))
                new_mesh%r_edge(4) = 0.5 * (p4(2) + p1(2))
                !
                new_mesh%face_center(:,1) = 0.5d0*(p1 + p2) - new_mesh%center
                new_mesh%face_center(:,2) = 0.5d0*(p2 + p3) - new_mesh%center
                new_mesh%face_center(:,3) = 0.5d0*(p3 + p4) - new_mesh%center
                new_mesh%face_center(:,4) = 0.5d0*(p4 + p1) - new_mesh%center
                !
                meshes(x, y) = new_mesh
            end do
        end do
        ! 点集就不需要了
        deallocate(mesh_points)
        ! total_x和total_y改为网格的横纵单元数
        total_x = total_x - 1
        total_y = total_y - 1
    end subroutine load_mesh

    subroutine save_field_data(path)
        character(len=*), intent(in) :: path
        integer :: x, y
        call print_log("Data saved")
        open(12, file=path, status='replace', action='write')
        write(12, *) "SCALARS density double 1"
        write(12, *) "LOOKUP_TABLE default"
        do y = 1, total_y
            do x = 1, total_x
                write(12, '(4(1pe12.4,1x))') meshes(x,y)%U(1), meshes(x,y)%U(2), &
                                             meshes(x,y)%U(3), meshes(x,y)%U(4)
            end do
        end do
    end subroutine

    ! 输出便于后处理的原始量 CSV
    subroutine save_flow_csv(path)
        character(len=*), intent(in) :: path
        integer :: x, y
        real(8) :: rho, u, v, p, T, E, a
        call print_log("Flow CSV saved: "//trim(path))
        open(14, file=path, status='replace', action='write')
        write(14, '(a)') "x,r,rho,u,v,p,T,mach"
        do y = 1, total_y
            do x = 1, total_x
                rho = meshes(x,y)%U(1)
                u = meshes(x,y)%U(2) / rho
                v = meshes(x,y)%U(3) / rho
                E = meshes(x,y)%U(4)
                p = (meshes(x,y)%gamma - 1.0d0) * (E - 0.5d0*rho*(u*u + v*v))
                T = p / (rho * R)
                a = sqrt(max(meshes(x,y)%gamma * p / rho, 1.0d-30))
                write(14, '(1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10)') &
                    meshes(x,y)%center(1), ",", meshes(x,y)%center(2), ",", &
                    rho, ",", u, ",", v, ",", p, ",", T, ",", sqrt(u*u + v*v) / a
            end do
        end do
        close(14)
    end subroutine

    ! 守恒量反解基本量
    subroutine sol_solve_basic(U, gamma, rho, vx, vy, p, E)
        real(8), intent(in) :: U(4), gamma
        real(8), intent(out) :: rho, vx, vy, p, E
        rho = U(1)
        vx = U(2) / U(1)
        vy = U(3) / U(1)
        E = U(4)
        p = (gamma - 1.0) * (E - 0.5 * rho * (vx**2 + vy**2))
    end subroutine

    ! 普通日志
    subroutine print_info(msg)
        character(len=*) :: msg
        character(len=8) :: info = "[INFO]"
        write(*, '(a,1x,a)') info, msg
    end subroutine

    ! 关键信息
    subroutine print_log(msg)
        character(len=*) :: msg
        character(len=8) :: log = "[LOG]"
        write(*, '(a,a,1x,a,a)') char(27) // "[32m", log, msg, char(27) // "[m"
    end subroutine

    ! 异常警告
    subroutine print_error(msg)
        character(len=*) :: msg
        character(len=8) :: err = "[ERROR]"
        write(*, '(a,a,1x,a,a)') char(27) // "[31m", err, msg, char(27) // "[m"
    end subroutine
    
end module solver_general