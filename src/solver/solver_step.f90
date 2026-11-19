
! 求解器的时间推进

module solver_step

    use solver_general

    implicit none

    ! real(8), parameter :: Ck = 0.5
    integer :: max_x, max_y
    
contains

    ! +----------+
    ! \          /
    !  \        /
    !   \      /
    !    +----+
    ! 实际上由圆柱轴对称性，用的是如图（轴向视图）的楔形网格，在处理通量的时候要考虑实际的面积

    subroutine step_explicit_test(x, y, flux1, flux2, flux3, flux4, res)
        integer, intent(in) :: x, y
        real(8), intent(in) :: flux1(4), flux2(4), flux3(4), flux4(4)
        real(8), intent(inout) :: res(4)
        real(8) :: sigma(4), d
        integer :: i
        sigma = 0.0
        ! 单元的面积要用楔形的来考虑，据ai称下述计算可依据Pappus定理，合理性有待验证
        sigma = sigma - meshes(x,y)%r_edge(1) * meshes(x,y)%edge_len(1) * flux1
        sigma = sigma - meshes(x,y)%r_edge(2) * meshes(x,y)%edge_len(2) * flux2
        sigma = sigma - meshes(x,y)%r_edge(3) * meshes(x,y)%edge_len(3) * flux3
        sigma = sigma - meshes(x,y)%r_edge(4) * meshes(x,y)%edge_len(4) * flux4
        sigma = sigma / (meshes(x,y)%center(2) * meshes(x,y)%area)
        ! 压力的几何源项修正
        sigma(3) = sigma(3) + (meshes(x,y)%gamma - 1d0) * (meshes(x,y)%U(4) - 0.5 * &
                              (meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)) / meshes(x,y)%center(2)
        ! 前向欧拉法显式时间推进
        meshes(x,y)%Unew = meshes(x,y)%U + dt * sigma
        ! 残差更新
        do i = 1, 4
            d = abs(sigma(i)) * t_ref / U_ref(i)
            ! res(i) = max(res(i), d)
            if (d > res(i)) then
                res(i) = d
                max_x = x
                max_y = y
            end if
        end do
    end subroutine

    subroutine step_commit()
        integer :: x, y
        do x = 1, total_x
            do y = 1, total_y
                meshes(x,y)%U = meshes(x,y)%Unew
            end do
        end do
    end subroutine

    ! 更新局部时间步长
    subroutine step_update_dt()
        integer :: x, y
        real(8) :: rho, u, v, p, a, h, dt_loc
        dt = huge(1d0)
        do x = 1, total_x
            do y = 1, total_y
                rho = meshes(x,y)%U(1)
                u   = meshes(x,y)%U(2)/rho
                v   = meshes(x,y)%U(3)/rho
                p   = (meshes(x,y)%gamma-1d0) * &
                    (meshes(x,y)%U(4) - 0.5d0*rho*(u*u+v*v))
                a   = sqrt(max(meshes(x,y)%gamma*p/rho, 1d-12))
                h   = minval(meshes(x,y)%c_to_edge)
                dt_loc = 0.3d0 * h / (sqrt(u*u+v*v) + a)   ! CFL=0.5
                dt = min(dt, dt_loc)
            end do
        end do
    end subroutine

    ! subroutine step_print_max_res_pos()
    !     character(len=64) :: info
    !     write(info, '("max_x:", 1x, i8, 1x, "max_y:", 1x, i8)') max_x, max_y
    !     call print_info(trim(info))
    ! end subroutine

    ! subroutine step_update_dt()
    !     integer :: x, y, i
    !     real(8) :: umax = 0d0, cmax = 0d0, hmin = 1d16
    !     real(8) :: u, p, c
    !     do x = 2, total_x-1
    !         do y = 2, total_y-1
    !             u = sqrt((meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)**2)
    !             p = (meshes(x,y)%gamma - 1.0) * (meshes(x,y)%U(4) - &
    !                 0.5 * meshes(x,y)%U(1) * (meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)**2)
    !             c = sqrt(meshes(x,y)%gamma * p / meshes(x,y)%U(1))
    !             umax = max(umax, u)
    !             cmax = max(cmax, c)
    !             do i = 1, 4
    !                 hmin = min(hmin, meshes(x,y)%edge_len(i))
    !             end do
    !         end do
    !     end do
    !     dt = 0.5 * hmin / (umax + cmax)
    ! end subroutine

end module solver_step
