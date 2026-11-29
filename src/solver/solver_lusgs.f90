! ============================================================
! LU-SGS 隐式时间推进模块（含黏性）
! 求解: (V/dt + D + L + U) dU = -R_int
!
!   R_int = Σ_e S_e (F_inv - F_visc) - V (s_inv + s_visc)
!   D     = V/dt + Σ_e [ 0.5*S_e*λ_e (内部) / S_e*λ_e (边界) + S_e*ν_eff/dn ]
!   邻块  = 0.5*S_e*(A_j·n - λ_e I) - S_e*ν_eff/dn * I
!
! 黏性部分用标量扩散近似（薄黏性雅可比）：
!   ν_eff = max(4/3, γ/Pr) * μ/ρ
! 残差中的黏性通量仍用 solver_visc 的完整中心差分通量，
! 因此稳态解是完整的 Navier-Stokes 解，LU-SGS 只影响收敛速度。
! ============================================================
module solver_lusgs

    use solver_general
    use solver_roe
    use solver_visc
    use solver_props

    implicit none

    real(8), allocatable :: lusgs_spec(:,:,:)   ! 面谱半径 (4, total_x, total_y)
    real(8), allocatable :: lusgs_visc(:,:,:)   ! 面黏性系数 S*nu_eff/dn (4, total_x, total_y)
    real(8), allocatable :: lusgs_nu(:,:)       ! 单元 nu_eff = max(4/3,gamma/Pr)*mu/rho
    real(8), allocatable :: lusgs_diag(:,:)     ! 标量对角 (total_x, total_y)
    real(8), allocatable :: lusgs_res(:,:,:)    ! 积分残差 (4, total_x, total_y)
    real(8), allocatable :: lusgs_du(:,:,:)     ! 修正量 (4, total_x, total_y)

contains

    subroutine lusgs_init()
        allocate(lusgs_spec(4, total_x, total_y))
        allocate(lusgs_visc(4, total_x, total_y))
        allocate(lusgs_nu(total_x, total_y))
        allocate(lusgs_diag(total_x, total_y))
        allocate(lusgs_res(4, total_x, total_y))
        allocate(lusgs_du(4, total_x, total_y))
        lusgs_spec = 0d0
        lusgs_visc = 0d0
        lusgs_nu   = 0d0
        lusgs_diag = 0d0
        lusgs_res  = 0d0
        lusgs_du   = 0d0
    end subroutine lusgs_init

    ! 单元在法向 n 上的无黏谱半径 |V·n| + a
    subroutine lusgs_face_spec(x, y, nx, ny, spec)
        integer, intent(in) :: x, y
        real(8), intent(in) :: nx, ny
        real(8), intent(out) :: spec
        real(8) :: dens, u, v, p, a, vn, T, H

        call prop_prim(meshes(x,y)%U, dens, u, v, p, T, a, H)
        vn = u*nx + v*ny
        spec = abs(vn) + a
    end subroutine lusgs_face_spec

    ! 组装积分残差、对角 D、面谱半径和面黏性系数，同时更新缩放残差
    subroutine lusgs_assemble(res)
        real(8), intent(out) :: res(4)
        integer :: x, y, e, jx, jy, i
        real(8) :: V, S, Ff(4), spec_i, spec_j, spec_f, p, d
        real(8) :: visc_coef, nu_f, dn
        real(8) :: dvec(2), nvec(2)
        real(8) :: sigma(4)

        res = 0d0
        res_l2 = 0d0
        res_count = 0
        res_pos = 0

        ! 单元黏性扩散系数 nu_eff = max(4/3, gamma/Pr) * mu/rho
        ! 这里 gamma 取 cp/cv，与导热系数 k = mu cp/Pr 和 cv = cp - R 自洽
        if (visc_model /= VISC_OFF) then
            do x = 1, total_x
            do y = 1, total_y
                lusgs_nu(x,y) = max(4d0/3d0, prop_gam_cv(T_cell(x,y))/Pr) * &
                    mu_cell(x,y) / max(rho_cell(x,y), 1d-12)
            end do
            end do
        else
            lusgs_nu = 0d0
        end if

        do x = 1, total_x
        do y = 1, total_y
            V = meshes(x,y)%center(2) * meshes(x,y)%area
            lusgs_res(:,x,y) = 0d0
            lusgs_diag(x,y) = V / meshes(x,y)%dt_loc

            do e = 1, 4
                S = meshes(x,y)%r_edge(e) * meshes(x,y)%edge_len(e)
                if (S <= 0d0) then
                    lusgs_spec(e,x,y) = 0d0
                    lusgs_visc(e,x,y) = 0d0
                    cycle
                end if

                ! 总通量 = 对流通量 - 黏性通量
                Ff = roe_flux(x, y, e) - visc_flux(x, y, e)
                lusgs_res(:,x,y) = lusgs_res(:,x,y) + S * Ff

                nvec = meshes(x,y)%ne(:,e)
                call lusgs_face_spec(x, y, nvec(1), nvec(2), spec_i)

                jx = x + nb(1,e)
                jy = y + nb(2,e)
                if (jx >= 1 .and. jx <= total_x .and. &
                    jy >= 1 .and. jy <= total_y) then
                    call lusgs_face_spec(jx, jy, nvec(1), nvec(2), spec_j)
                    spec_f = max(spec_i, spec_j)
                    lusgs_diag(x,y) = lusgs_diag(x,y) + 0.5d0*S*spec_f
                    dvec = meshes(jx,jy)%center - meshes(x,y)%center
                    nu_f = 0.5d0*(lusgs_nu(x,y) + lusgs_nu(jx,jy))
                else
                    ! 边界：没有邻居块，用全谱半径增强对角占优
                    spec_f = spec_i
                    lusgs_diag(x,y) = lusgs_diag(x,y) + S*spec_f
                    dvec = meshes(x,y)%face_center(:,e)
                    nu_f = lusgs_nu(x,y)
                end if
                lusgs_spec(e,x,y) = spec_f

                ! 黏性对角/邻接系数: S * nu_eff / dn
                dn = dot_product(dvec, nvec)
                if (visc_model /= VISC_OFF .and. dn > 1d-14) then
                    visc_coef = S * nu_f / dn
                else
                    visc_coef = 0d0
                end if
                lusgs_visc(e,x,y) = visc_coef
                lusgs_diag(x,y) = lusgs_diag(x,y) + visc_coef
            end do

            ! 无黏几何源项 p/r
            p = prop_p_from_U(meshes(x,y)%U)
            lusgs_res(3,x,y) = lusgs_res(3,x,y) - V*p/meshes(x,y)%center(2)

            ! 黏性几何源项 -tau_tt/r（visc_source 已含负号）
            if (visc_model /= VISC_OFF) then
                lusgs_res(:,x,y) = lusgs_res(:,x,y) - V*visc_source(x,y)
            end if

            ! 缩放残差（只统计内部单元）
            if (x > 1 .and. x < total_x .and. y > 1 .and. y < total_y) then
                sigma = -lusgs_res(:,x,y) / V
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
        end do
        end do
    end subroutine lusgs_assemble

    ! 邻居块: 0.5*S*(A_j·n - spec*I)*dU_j - S*nu_eff/dn*dU_j
    subroutine lusgs_offdiag(x, y, e, jx, jy, out)
        integer, intent(in) :: x, y, e, jx, jy
        real(8), intent(out) :: out(4)
        real(8) :: Aj(4,4), S, spec, visc, n(2), dUj(4)

        n = meshes(x,y)%ne(:,e)
        S = meshes(x,y)%r_edge(e) * meshes(x,y)%edge_len(e)
        spec = lusgs_spec(e,x,y)
        visc = lusgs_visc(e,x,y)
        dUj = lusgs_du(:,jx,jy)
        call euler_jac_n(meshes(jx,jy)%U, n(1), n(2), Aj)
        out = 0.5d0*S*(matmul(Aj, dUj) - spec*dUj) - visc*dUj
    end subroutine lusgs_offdiag

    ! 前扫 + 后扫
    subroutine lusgs_solve()
        integer :: x, y
        real(8) :: rhs(4), acc(4), corr(4)

        ! 前扫: (D+L) dU* = -R
        do x = 1, total_x
        do y = 1, total_y
            rhs = -lusgs_res(:,x,y)
            if (x > 1) then
                call lusgs_offdiag(x, y, 4, x-1, y, corr)
                rhs = rhs - corr
            end if
            if (y > 1) then
                call lusgs_offdiag(x, y, 1, x, y-1, corr)
                rhs = rhs - corr
            end if
            lusgs_du(:,x,y) = rhs / lusgs_diag(x,y)
        end do
        end do

        ! 后扫: (D+U) dU = D dU*
        do x = total_x, 1, -1
        do y = total_y, 1, -1
            acc = 0d0
            if (x < total_x) then
                call lusgs_offdiag(x, y, 2, x+1, y, corr)
                acc = acc + corr
            end if
            if (y < total_y) then
                call lusgs_offdiag(x, y, 3, x, y+1, corr)
                acc = acc + corr
            end if
            lusgs_du(:,x,y) = lusgs_du(:,x,y) - acc/lusgs_diag(x,y)
        end do
        end do
    end subroutine lusgs_solve

    ! 更新 U，并做正性保护
    subroutine lusgs_update()
        integer :: x, y
        real(8) :: rho, p, dp, theta, trho, tp, T, u, v, a, H, eint, cv, q2

        do x = 1, total_x
        do y = 1, total_y
            call prop_prim(meshes(x,y)%U, rho, u, v, p, T, a, H)

            theta = 1d0
            if (lusgs_du(1,x,y) < 0d0) then
                trho = 0.5d0*rho/abs(lusgs_du(1,x,y))
                theta = min(theta, trho)
            end if

            ! dp 由 p = rho R T、T = T(e) 严格线性化：
            !   dp = R T dρ + (R/cv)[dE - u d(ρu) - v d(ρv) - (e - |V|²/2) dρ]
            ! 常数比热时与原来的 (gamma-1)(dE - u dU2 - v dU3 + |V|²/2 dρ) 一致。
            eint = meshes(x,y)%U(4)/rho - 0.5d0*(u*u + v*v)
            q2 = u*u + v*v
            cv = prop_cv(T)
            dp = R*T*lusgs_du(1,x,y) + (R/cv) * &
                 (lusgs_du(4,x,y) - u*lusgs_du(2,x,y) - v*lusgs_du(3,x,y) &
                  - (eint - 0.5d0*q2)*lusgs_du(1,x,y))
            if (dp < 0d0) then
                tp = 0.5d0*p/abs(dp)
                theta = min(theta, tp)
            end if
            theta = max(theta, 0d0)

            meshes(x,y)%U = meshes(x,y)%U + theta*lusgs_du(:,x,y)
        end do
        end do
    end subroutine lusgs_update

    ! 二维 Euler 通量雅可比 A·n
    ! 变比热时取局部 gamma = cp/cv，使 p = (gamma-1) rho e 与 H 的关系仍然精确成立；
    ! LU-SGS 只是收敛加速用的近似雅可比，不影响稳态解。
    subroutine euler_jac_n(U, nx, ny, A)
        real(8), intent(in) :: U(4), nx, ny
        real(8), intent(out) :: A(4,4)
        real(8) :: rho, uu, v, q2, H, g1, gam

        rho = U(1)
        uu = U(2)/rho
        v = U(3)/rho
        q2 = uu*uu + v*v
        gam = prop_gam_cv(prop_T_from_e(U(4)/rho - 0.5d0*q2))
        H = gam*U(4)/rho - 0.5d0*(gam - 1d0)*q2
        g1 = gam - 1d0

        A(1,:) = [0d0, nx, ny, 0d0]
        A(2,:) = [nx*(0.5d0*g1*q2 - uu*uu) - ny*uu*v, &
                  nx*(3d0 - gam)*uu + ny*v, &
                  -nx*g1*v + ny*uu, &
                  nx*g1]
        A(3,:) = [-nx*uu*v + ny*(0.5d0*g1*q2 - v*v), &
                  nx*v - ny*g1*uu, &
                  nx*uu + ny*(3d0 - gam)*v, &
                  ny*g1]
        A(4,:) = [(nx*uu + ny*v)*(0.5d0*g1*q2 - H), &
                  nx*(H - g1*uu*uu) - ny*g1*uu*v, &
                  -nx*g1*uu*v + ny*(H - g1*v*v), &
                  gam*(nx*uu + ny*v)]
    end subroutine euler_jac_n

end module solver_lusgs
