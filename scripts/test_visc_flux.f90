program test_visc_flux
    ! 线性场单元测试：验证中心差分黏性通量的符号与量值
    use solver_general
    use solver_muscl
    use solver_visc
    use solver_props

    implicit none

    integer, parameter :: x0 = 200, y0 = 50, e0 = 3
    real(8) :: n(2), xc, yc, u, v, T, p, E, mu, k, G, S, divv
    real(8) :: tau_xx, tau_rr, tau_tt, tau_xr, qx, qr, uf, vf
    real(8) :: fexpect(4), factual(4), err
    integer :: x, y

    call load_vtk_mesh_point("./data/output/nozzle_mesh.vtk")
    call load_mesh
    call muscl_assemble_M

    visc_model = VISC_CONST
    mu_const = 1.0d-3
    Pr = 0.72d0
    Twall = -1.0d0
    ! 本测试按 gamma = 1.4 的量热完全气体构造线性场，物性统一由 solver_props 给出
    thermo_model = THERMO_CONST
    gam_const = 1.4d0
    call prop_init(need_mu_table=.false.)
    call visc_init

    n = meshes(x0,y0)%ne(:,e0)
    G = 1.0d0
    do x = 1, total_x
        do y = 1, total_y
            xc = meshes(x,y)%center(1)
            yc = meshes(x,y)%center(2)
            u = n(1)*xc + n(2)*yc
            v = 0.0d0
            T = 300.0d0 + G*(n(1)*xc + n(2)*yc)
            p = 1.0d0 * R * T
            ! rho = 1，E = rho*(cv T + |V|^2/2)，cv = R/(gamma-1)
            E = R*T/(1.4d0 - 1.0d0) + 0.5d0*(u*u + v*v)
            meshes(x,y)%U = [1.0d0, u, v, E]
        end do
    end do
    call visc_prepare

    ! 该面法向恰好是速度/温度梯度的方向，因此面梯度应精确等于 n 和 G*n
    mu = mu_const
    k = mu * prop_cp(T) / Pr
    divv = n(1)
    tau_xx = 2.0d0*mu*n(1) - (2.0d0/3.0d0)*mu*divv
    tau_rr = -(2.0d0/3.0d0)*mu*divv
    tau_xr = mu*n(2)
    qx = -k*G*n(1)
    qr = -k*G*n(2)
    uf = 0.5d0 * (n(1)*meshes(x0,y0)%center(1) + n(2)*meshes(x0,y0)%center(2) &
                + n(1)*meshes(x0,y0+1)%center(1) + n(2)*meshes(x0,y0+1)%center(2))
    vf = 0.0d0
    fexpect(1) = 0.0d0
    fexpect(2) = tau_xx*n(1) + tau_xr*n(2)
    fexpect(3) = tau_xr*n(1) + tau_rr*n(2)
    fexpect(4) = (uf*tau_xx + vf*tau_xr - qx)*n(1) + (uf*tau_xr + vf*tau_rr - qr)*n(2)

    factual = visc_flux(x0, y0, e0)
    err = maxval(abs(factual - fexpect)) / max(maxval(abs(fexpect)), 1.0d-30)

    write(*,'(a,2es14.6)') "face normal n = ", n
    write(*,'(a,4es16.8)') "expected = ", fexpect
    write(*,'(a,4es16.8)') "actual   = ", factual
    write(*,'(a,es12.4)') "relative error = ", err
    if (err > 1.0d-10) then
        write(*,'(a)') "FAIL flux"
        error stop 1
    else
        write(*,'(a)') "PASS flux"
    end if

    ! 轴对称几何源项测试：u=0, v=S*r, T=常数
    S = 2.0d0
    do x = 1, total_x
        do y = 1, total_y
            xc = meshes(x,y)%center(1)
            yc = meshes(x,y)%center(2)
            u = 0.0d0
            v = S*yc
            T = 400.0d0
            p = 1.0d0 * R * T
            E = R*T/(1.4d0 - 1.0d0) + 0.5d0*(u*u + v*v)
            meshes(x,y)%U = [1.0d0, u, v, E]
        end do
    end do
    call visc_prepare
    tau_tt = (2.0d0/3.0d0)*mu*S
    fexpect(3) = -tau_tt / meshes(x0,y0)%center(2)
    factual = visc_source(x0, y0)
    err = abs(factual(3) - fexpect(3)) / max(abs(fexpect(3)), 1.0d-30)
    write(*,'(a,es14.6,a,es14.6,a,es12.4)') "source expected=", fexpect(3), &
        " actual=", factual(3), " relerr=", err
    if (err > 1.0d-8) then
        write(*,'(a)') "FAIL source"
        error stop 1
    else
        write(*,'(a)') "PASS source"
    end if
end program
