module solver_bc

    use solver_general
    use solver_props

    implicit none
    
contains

    ! 边界面状态：由内部单元状态按边界类型构造
    !
    ! 物性统一走 solver_props：等熵关系用 R/cp(T0) 作指数、总焓差用 h(T)，
    ! 常数比热时退化为原来的 (gamma-1)/gamma 与 cp*(T0-T) 形式。
    subroutine bc_interpolat_face(x, y, e, Uf)
        integer, intent(in) :: x, y, e
        real(8), intent(out) :: Uf(4)
        real(8) :: rho_c, u_c, v_c, p_c, T_c, a_c, H_c
        real(8) :: rho_f, u_f, v_f, p_f, T_f
        real(8) :: spd_c
        real(8) :: cp0, h0, p0, T0, vn_c, u_mag, nx, ny

        call prop_prim(meshes(x,y)%U, rho_c, u_c, v_c, p_c, T_c, a_c, H_c)

        select case (e)
        case (4)   ! 西：入口
            p0  = pc
            T0  = Tc
            cp0 = prop_cp(T0)
            h0  = prop_h(T0)
            ! 面外法向（指向计算域外）
            nx = meshes(x,y)%ne(1,4)
            ny = meshes(x,y)%ne(2,4)
            vn_c  = u_c*nx + v_c*ny                                 ! 外法向为正；流入为负
            spd_c = sqrt(u_c*u_c + v_c*v_c)
            if (vn_c < 0.0d0 .and. vn_c > -a_c) then
                ! 亚声速流入
                ! 静压零梯度（出射声波）
                p_f = min(max(p_c, 1.0d-8*p0), 0.999999d0*p0)
                ! 总温固定，等熵求静温、密度：T_f = T0 (p_f/p0)^(R/cp)
                T_f   = prop_clamp_T(T0 * (p_f/p0)**(R/cp0))
                rho_f = p_f / (R * T_f)
                ! 总焓固定求速度大小
                u_mag = sqrt(max(2.0d0*(h0 - prop_h(T_f)), 0.0d0))
                ! 方向：从内部外推；若要纯轴向，改成 u_f=u_mag, v_f=0
                if (spd_c > 1.0d-10) then
                    u_f = u_mag * u_c / spd_c
                    v_f = u_mag * v_c / spd_c
                else
                    u_f = u_mag
                    v_f = 0.0d0
                end if
            else if (vn_c >= 0.0d0) then
                ! 入口回流：零梯度，避免用流入公式
                p_f = p_c
                T_f = T_c
                rho_f = rho_c
                u_f = u_c
                v_f = v_c
            else
                ! 超声速流入（本算例不应出现）：零梯度兜底
                p_f = p_c
                T_f = T_c
                rho_f = rho_c
                u_f = u_c
                v_f = v_c
            end if
        case (2)   ! 东：出口
            ! 压力是否外推取决于马赫数
            spd_c = sqrt(u_c*u_c + v_c*v_c)
            if (spd_c > a_c) then
                p_f = p_c
            else
                p_f = pa
            end if
            T_f = T_c
            rho_f = rho_c
            u_f = u_c
            v_f = v_c
        case (1)   ! 南：轴线
            p_f = p_c
            T_f = T_c
            rho_f = rho_c
            u_f = u_c
            ! v_f = -v_c
            v_f = 0
        case (3)   ! 北：壁面
            p_f = p_c
            T_f = T_c
            rho_f = rho_c
            u_f = 0
            v_f = 0
        end select

        ! 面状态的守恒量：E = rho(e(T) + |V|²/2)
        Uf(1) = rho_f
        Uf(2) = rho_f * u_f
        Uf(3) = rho_f * v_f
        Uf(4) = rho_f * (prop_e(T_f) + 0.5*(u_f**2 + v_f**2))
    end subroutine
    
end module solver_bc
