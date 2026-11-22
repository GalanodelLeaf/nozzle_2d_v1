module solver_bc

    use solver_general

    implicit none
    
contains

    subroutine bc_interpolat_face(x, y, e, Uf)
        integer, intent(in) :: x, y, e
        real(8), intent(out) :: Uf(4)
        real(8) :: rho_c, u_c, v_c, p_c, E_c, T_c, cv
        real(8) :: rho_f, u_f, v_f, p_f, T_f
        real(8) :: H, a, vn
        real(8) :: gam, cp, p0, T0, a_c, vn_c, spd_c, u_mag, nx, ny

        call sol_solve_basic(meshes(x,y)%U, meshes(x,y)%gamma, &
                            rho_c, u_c, v_c, p_c, E_c)
        cv = R / (meshes(x,y)%gamma - 1.0)
        T_c = p_c / (rho_c * R)

        select case (e)
        case (4)   ! 西：入口
            ! p_f = pc
            ! T_f = Tc
            ! rho_f = p_f / (R * T_f)
            ! u_f = u_c
            ! v_f = 0.0
            gam = meshes(x,y)%gamma
            cp  = gam * R / (gam - 1.0d0)
            p0  = pc
            T0  = Tc
            ! 面外法向（指向计算域外）
            nx = meshes(x,y)%ne(1,4)
            ny = meshes(x,y)%ne(2,4)
            a_c   = sqrt(max(gam * p_c / rho_c, 1.0d-12))
            vn_c  = u_c*nx + v_c*ny                                 ! 外法向为正；流入为负
            spd_c = sqrt(u_c*u_c + v_c*v_c)
            if (vn_c < 0.0d0 .and. vn_c > -a_c) then
                ! 亚声速流入
                ! 静压零梯度（出射声波）
                p_f = min(max(p_c, 1.0d-8*p0), 0.999999d0*p0)
                ! 总温固定，等熵求静温、密度
                T_f   = T0 * (p_f/p0)**((gam - 1.0d0)/gam)
                rho_f = p_f / (R * T_f)
                ! 总焓固定求速度大小
                u_mag = sqrt(max(2.0d0*cp*(T0 - T_f), 0.0d0))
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
            H = meshes(x,y)%gamma * meshes(x,y)%U(4) / meshes(x,y)%U(1) - &
                0.5 * (meshes(x,y)%gamma - 1) * (meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)**2
            a = sqrt(max((meshes(x,y)%gamma - 1.0) * (H - 0.5 * ((meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)**2)), 1.0e-12))
            if (sqrt(meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) > a) then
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
            v_f = -v_c
        case (3)   ! 北：壁面
            p_f = p_c
            T_f = T_c
            rho_f = rho_c
            vn = u_c * meshes(x,y)%ne(1,3) + v_c * meshes(x,y)%ne(2,3)
            u_f = u_c - 2.0 * vn * meshes(x,y)%ne(1,3)
            v_f = v_c - 2.0 * vn * meshes(x,y)%ne(2,3)
        end select

        Uf(1) = rho_f
        Uf(2) = rho_f * u_f
        Uf(3) = rho_f * v_f
        Uf(4) = rho_f * (cv*T_f + 0.5*(u_f**2 + v_f**2))
    end subroutine
    
end module solver_bc