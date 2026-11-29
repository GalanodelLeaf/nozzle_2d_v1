module solver_init

    use solver_general
    use solver_props

    implicit none
    
contains

    ! 物理场初始化：一维等熵喷管解 + 壁面切向径向速度 + 径向平衡压力修正。
    ! 这样既给出一维等熵的 p/rho/T/u，又让壁面附近尽量满足
    ! 无穿透（v = u*(r/R)*dR/dx）和径向动量平衡（dp/dr ≈ -rho*C）。
    !
    ! 一维等熵关系用 gamma_init（默认 1.16）给出的常数比热比，只作为初场；
    ! 能量 E 由 solver_props 的 e(T) 组装，因此初始场在变比热模型下也是
    ! 热力学一致的（p = rho R T）。
    subroutine sol_field_init()
        integer :: x, y, i_throat, it
        real(8), allocatable :: Rwall(:), xc(:), dRdx(:), d2Rdx2(:)
        real(8), allocatable :: Mx(:), p1(:), T1(:), rho1(:), u1(:), dudx(:)
        real(8) :: gam, Rstar, ar, M, p, rho, v, cs
        real(8) :: coefA, coefB, K, rr, entropy, lo, hi, mid, T_init
        character(len=160) :: msg

        gam = prop_gam_init()

        allocate(Rwall(total_x), xc(total_x), dRdx(total_x), d2Rdx2(total_x))
        allocate(Mx(total_x), p1(total_x), T1(total_x), rho1(total_x), u1(total_x), dudx(total_x))

        do x = 1, total_x
            Rwall(x) = meshes(x,total_y)%r_edge(3)
            xc(x) = meshes(x,1)%center(1)
        end do
        i_throat = minloc(Rwall, 1)
        Rstar = Rwall(i_throat)

        ! 壁面斜率 dR/dx
        do x = 1, total_x
            if (x == 1) then
                dRdx(x) = (Rwall(2) - Rwall(1)) / (xc(2) - xc(1))
            else if (x == total_x) then
                dRdx(x) = (Rwall(total_x) - Rwall(total_x-1)) / (xc(total_x) - xc(total_x-1))
            else
                dRdx(x) = (Rwall(x+1) - Rwall(x-1)) / (xc(x+1) - xc(x-1))
            end if
        end do
        ! 壁面曲率 d2R/dx2
        do x = 1, total_x
            if (x == 1) then
                d2Rdx2(x) = (dRdx(2) - dRdx(1)) / (xc(2) - xc(1))
            else if (x == total_x) then
                d2Rdx2(x) = (dRdx(total_x) - dRdx(total_x-1)) / (xc(total_x) - xc(total_x-1))
            else
                d2Rdx2(x) = (dRdx(x+1) - dRdx(x-1)) / (xc(x+1) - xc(x-1))
            end if
        end do

        ! 一维等熵面积-马赫关系，求每个轴向位置的 M, p, T, rho, u
        do x = 1, total_x
            ar = max((Rwall(x)/Rstar)**2, 1.0d0)
            if (x < i_throat) then
                lo = 1.0d-8
                hi = 1.0d0
                do it = 1, 100
                    mid = 0.5d0*(lo + hi)
                    if (area_ratio(mid, gam) > ar) then
                        lo = mid
                    else
                        hi = mid
                    end if
                end do
            else
                lo = 1.0d0
                hi = 50.0d0
                do it = 1, 100
                    mid = 0.5d0*(lo + hi)
                    if (area_ratio(mid, gam) < ar) then
                        lo = mid
                    else
                        hi = mid
                    end if
                end do
            end if
            M = 0.5d0*(lo + hi)
            Mx(x) = M
            p1(x) = pc * (1.0d0 + 0.5d0*(gam-1.0d0)*M*M)**(-gam/(gam-1.0d0))
            T1(x) = Tc / (1.0d0 + 0.5d0*(gam-1.0d0)*M*M)
            rho1(x) = p1(x) / (R * T1(x))
            cs = sqrt(gam * R * T1(x))
            u1(x) = M * cs
        end do

        ! 轴向速度导数 du/dx
        do x = 1, total_x
            if (x == 1) then
                dudx(x) = (u1(2) - u1(1)) / (xc(2) - xc(1))
            else if (x == total_x) then
                dudx(x) = (u1(total_x) - u1(total_x-1)) / (xc(total_x) - xc(total_x-1))
            else
                dudx(x) = (u1(x+1) - u1(x-1)) / (xc(x+1) - xc(x-1))
            end if
        end do

        do x = 1, total_x
            ! v = coefA*r, coefA = u*R'/R
            coefA = u1(x) * dRdx(x) / Rwall(x)
            ! dv/dx = coefB*r, coefB = u'*R'/R + u*(R''/R - (R'/R)^2)
            coefB = dudx(x) * dRdx(x) / Rwall(x) + &
                u1(x) * (d2Rdx2(x)/Rwall(x) - (dRdx(x)/Rwall(x))**2)
            ! u*dv/dx + v*dv/dr = K*r, K = u*coefB + coefA^2
            K = u1(x) * coefB + coefA*coefA
            entropy = p1(x) / rho1(x)**gam

            do y = 1, total_y
                rr = meshes(x,y)%center(2)
                if (init_radial_equilibrium) then
                    ! dp/dr = -rho*K*r  =>  p = p1 - 0.5*rho*K*r^2
                    p = p1(x) - 0.5d0 * rho1(x) * K * rr*rr
                    p = max(p, 0.05d0*p1(x))
                    rho = (p/entropy)**(1.0d0/gam)
                else
                    p = p1(x)
                    rho = rho1(x)
                end if
                if (init_wall_tangent) then
                    v = u1(x) * (rr/Rwall(x)) * dRdx(x)
                else
                    v = 0.0d0
                end if
                ! 由 p、rho 得温度（限制在物性表范围内），再用 e(T) 组装总能量，
                ! 保证初场满足 p = rho R T
                T_init = prop_clamp_T(p / max(rho*R, 1.0d-30))
                rho = p / max(R*T_init, 1.0d-30)
                meshes(x,y)%U(1) = rho
                meshes(x,y)%U(2) = rho * u1(x)
                meshes(x,y)%U(3) = rho * v
                meshes(x,y)%U(4) = prop_total_energy(rho, T_init, u1(x), v)
            end do
        end do

        write(msg, '(a,i5,a,f8.4,a,f8.4)') &
            "1D isentropic init: i_throat=", i_throat, " R*=", Rstar, " M_exit=", Mx(total_x)
        call print_log(trim(msg))

        deallocate(Rwall, xc, dRdx, d2Rdx2)
        deallocate(Mx, p1, T1, rho1, u1, dudx)
    end subroutine

    ! 等熵面积-马赫关系 A/A*
    function area_ratio(M, gam) result(ar)
        real(8), intent(in) :: M, gam
        real(8) :: ar, ex
        ex = 0.5d0*(gam + 1.0d0)/(gam - 1.0d0)
        ar = (1.0d0/M) * ((2.0d0/(gam + 1.0d0)) * &
             (1.0d0 + 0.5d0*(gam - 1.0d0)*M*M))**ex
    end function

end module solver_init
