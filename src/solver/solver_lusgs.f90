! ============================================================
! LU-SGS 隐式时间推进模块
! 求解: (V/dt + D + L + U) dU = -R_int
! ============================================================
module solver_lusgs

    use solver_general
    use solver_roe

    implicit none

    real(8), allocatable :: lusgs_spec(:,:,:)   ! 面谱半径 (4, total_x, total_y)
    real(8), allocatable :: lusgs_diag(:,:)     ! 标量对角 (total_x, total_y)
    real(8), allocatable :: lusgs_res(:,:,:)    ! 积分残差 (4, total_x, total_y)
    real(8), allocatable :: lusgs_du(:,:,:)     ! 修正量 (4, total_x, total_y)

contains

    subroutine lusgs_init()
        allocate(lusgs_spec(4, total_x, total_y))
        allocate(lusgs_diag(total_x, total_y))
        allocate(lusgs_res(4, total_x, total_y))
        allocate(lusgs_du(4, total_x, total_y))
        lusgs_spec = 0d0
        lusgs_diag = 0d0
        lusgs_res  = 0d0
        lusgs_du   = 0d0
    end subroutine lusgs_init

    ! 单元在法向 n 上的谱半径 |V·n| + a
    subroutine lusgs_face_spec(x, y, nx, ny, spec)
        integer, intent(in) :: x, y
        real(8), intent(in) :: nx, ny
        real(8), intent(out) :: spec
        real(8) :: dens, u, v, p, a, vn

        dens = meshes(x,y)%U(1)
        u = meshes(x,y)%U(2) / dens
        v = meshes(x,y)%U(3) / dens
        p = (meshes(x,y)%gamma - 1d0) * &
            (meshes(x,y)%U(4) - 0.5d0*dens*(u*u + v*v))
        a = sqrt(max(meshes(x,y)%gamma*p/dens, 1d-12))
        vn = u*nx + v*ny
        spec = abs(vn) + a
    end subroutine lusgs_face_spec

    ! 组装积分残差、对角 D 和面谱半径，同时给出缩放残差
    subroutine lusgs_assemble(res)
        real(8), intent(out) :: res(4)
        integer :: x, y, e, jx, jy, i
        real(8) :: V, S, Ff(4), spec_i, spec_j, spec_f, p, d
        real(8) :: sigma(4)

        res = 0d0

        do x = 1, total_x
        do y = 1, total_y
            V = meshes(x,y)%center(2) * meshes(x,y)%area
            lusgs_res(:,x,y) = 0d0
            lusgs_diag(x,y) = V / meshes(x,y)%dt_loc

            do e = 1, 4
                S = meshes(x,y)%r_edge(e) * meshes(x,y)%edge_len(e)
                if (S <= 0d0) then
                    lusgs_spec(e,x,y) = 0d0
                    cycle
                end if

                Ff = roe_flux(x, y, e)
                lusgs_res(:,x,y) = lusgs_res(:,x,y) + S * Ff

                call lusgs_face_spec(x, y, meshes(x,y)%ne(1,e), &
                                     meshes(x,y)%ne(2,e), spec_i)

                jx = x + nb(1,e)
                jy = y + nb(2,e)
                if (jx >= 1 .and. jx <= total_x .and. &
                    jy >= 1 .and. jy <= total_y) then
                    call lusgs_face_spec(jx, jy, meshes(x,y)%ne(1,e), &
                                         meshes(x,y)%ne(2,e), spec_j)
                    spec_f = max(spec_i, spec_j)
                    lusgs_diag(x,y) = lusgs_diag(x,y) + 0.5d0*S*spec_f
                else
                    ! 边界：没有邻居块，用全谱半径增强对角占优
                    spec_f = spec_i
                    lusgs_diag(x,y) = lusgs_diag(x,y) + S*spec_f
                end if
                lusgs_spec(e,x,y) = spec_f
            end do

            ! 轴对称几何源项（显式冻结）：s_3 = p/r
            p = (meshes(x,y)%gamma - 1d0) * &
                (meshes(x,y)%U(4) - 0.5d0*(meshes(x,y)%U(2)**2 + &
                 meshes(x,y)%U(3)**2)/meshes(x,y)%U(1))
            lusgs_res(3,x,y) = lusgs_res(3,x,y) - V*p/meshes(x,y)%center(2)

            ! 缩放残差（只统计内部单元，和原代码一致）
            if (x > 1 .and. x < total_x .and. y > 1 .and. y < total_y) then
                sigma = -lusgs_res(:,x,y) / V
                do i = 1, 4
                    d = abs(sigma(i)) * t_ref / U_ref(i)
                    res(i) = max(res(i), d)
                end do
            end if
        end do
        end do
    end subroutine lusgs_assemble

    ! 邻居块: 0.5 * S * (A_j·n - spec*I) * dU_j
    subroutine lusgs_offdiag(x, y, e, jx, jy, out)
        integer, intent(in) :: x, y, e, jx, jy
        real(8), intent(out) :: out(4)
        real(8) :: Aj(4,4), S, spec, n(2)

        n = meshes(x,y)%ne(:,e)
        S = meshes(x,y)%r_edge(e) * meshes(x,y)%edge_len(e)
        spec = lusgs_spec(e,x,y)
        call euler_jac_n(meshes(jx,jy)%U, meshes(jx,jy)%gamma, n(1), n(2), Aj)
        out = 0.5d0*S*(matmul(Aj, lusgs_du(:,jx,jy)) - spec*lusgs_du(:,jx,jy))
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
        real(8) :: rho, p, dp, theta, trho, tp

        do x = 1, total_x
        do y = 1, total_y
            rho = meshes(x,y)%U(1)
            p = (meshes(x,y)%gamma - 1d0) * &
                (meshes(x,y)%U(4) - 0.5d0*(meshes(x,y)%U(2)**2 + &
                 meshes(x,y)%U(3)**2)/rho)

            theta = 1d0
            if (lusgs_du(1,x,y) < 0d0) then
                trho = 0.5d0*rho/abs(lusgs_du(1,x,y))
                theta = min(theta, trho)
            end if

            dp = (meshes(x,y)%gamma - 1d0) * (lusgs_du(4,x,y) - &
                 (meshes(x,y)%U(2)*lusgs_du(2,x,y) + &
                  meshes(x,y)%U(3)*lusgs_du(3,x,y))/rho + &
                 0.5d0*(meshes(x,y)%U(2)**2 + meshes(x,y)%U(3)**2) &
                 /rho**2 * lusgs_du(1,x,y))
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
    pure subroutine euler_jac_n(U, gam, nx, ny, A)
        real(8), intent(in) :: U(4), gam, nx, ny
        real(8), intent(out) :: A(4,4)
        real(8) :: rho, uu, v, q2, H, g1

        rho = U(1)
        uu = U(2)/rho
        v = U(3)/rho
        q2 = uu*uu + v*v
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