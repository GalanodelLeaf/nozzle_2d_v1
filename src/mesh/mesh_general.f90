module mesh_general

    implicit none
    
    type::Point
        real(8)::x, y
    end type Point

    type::MeshPoint
        type(Point)::pt
        real(8)::xi, eta
        real(8)::P, Q
    end type MeshPoint

    real(8)::LL, LR, omega, sigma, rt
    real(8)::limit                              ! 允许的最大的偏离正交的角度，不建议设置得太低，建议10deg左右
    integer::nL, nR, nY, ni
    integer::n_xt = 0, n_yt = 0              ! x和y方向的总的点数

    real(8)::max_dtheta = 10000
    real(8)::x_throat = 0.0                  ! 喉部在设计点坐标中的 x（网格坐标约定喉部为 x=0

    type(Point), allocatable::dp(:), dpp(:)  ! design_points，插值前和插值后
    type(MeshPoint), allocatable::mf(:)      ! mesh_field

contains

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

end module mesh_general

