
! 求解器的时间推进

module solver_step

    use solver_general
    use solver_visc

    implicit none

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
        ! 黏性项的轴对称几何源项 -tau_theta_theta/r
        if (visc_model /= VISC_OFF) sigma = sigma + visc_source(x, y)
        ! 前向欧拉法显式时间推进
        meshes(x,y)%Unew = meshes(x,y)%U + meshes(x,y)%dt_loc * sigma
        ! 残差更新
        if (x > 1 .and. x < total_x .and. y > 1 .and. y < total_y) then
            res_count = res_count + 1
            do i = 1, 4
                d = abs(sigma(i)) * t_ref / U_ref(i)
                res_l2(i) = res_l2(i) + d*d
                if (d > res(i)) then
                    res(i) = d
                    res_pos(i,1) = x
                    res_pos(i,2) = y
                end if
            end do
        end if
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
        real(8) :: rho, u, v, p, a, h, dt_loc, nu_eff
        ! dt = huge(1d0)
        do x = 1, total_x
            do y = 1, total_y
                rho = meshes(x,y)%U(1)
                u   = meshes(x,y)%U(2)/rho
                v   = meshes(x,y)%U(3)/rho
                p   = (meshes(x,y)%gamma-1d0) * &
                    (meshes(x,y)%U(4) - 0.5d0*rho*(u*u+v*v))
                a   = sqrt(max(meshes(x,y)%gamma*p/rho, 1d-12))
                h   = minval(meshes(x,y)%c_to_edge)
                if (visc_model /= VISC_OFF) then
                    ! 对流通量与扩散通量的联合稳定条件
                    nu_eff = visc_diffusivity(x, y)
                    dt_loc = cfl / ((sqrt(u*u+v*v) + a)/h + 2.0d0*nu_eff/(h*h))
                else
                    dt_loc = cfl * h / (sqrt(u*u+v*v) + a)
                end if
                ! dt = min(dt, dt_loc)
                meshes(x,y)%dt_loc = dt_loc
            end do
        end do
    end subroutine

end module solver_step
