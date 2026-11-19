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

        call sol_solve_basic(meshes(x,y)%U, meshes(x,y)%gamma, &
                            rho_c, u_c, v_c, p_c, E_c)
        cv = R / (meshes(x,y)%gamma - 1.0)
        T_c = p_c / (rho_c * R)

        select case (e)
        case (4)   ! 西：入口
            p_f = pc
            T_f = Tc
            rho_f = p_f / (R * T_f)
            u_f = u_c
            v_f = 0.0
        case (2)   ! 东：出口
            ! p_f = pa
            ! T_f = Ta
            ! rho_f = p_f / (R * T_f)
            ! 压力是否外推取决于马赫数
            H = meshes(x,y)%gamma * meshes(x,y)%U(4) / meshes(x,y)%U(1) - &
                0.5 * (meshes(x,y)%gamma - 1) * (meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)**2
            a = sqrt(max((meshes(x,y)%gamma - 1.0) * (H - 0.5 * ((meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) / meshes(x,y)%U(1)**2)), 1.0e-12))
            if (sqrt(meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) > a) then
                p_f = p_c
                T_f = T_c
            else
                p_f = pa
                T_f = p_f / (R * rho_c)
            end if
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
            ! u_f = 0.0
            ! v_f = 0.0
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