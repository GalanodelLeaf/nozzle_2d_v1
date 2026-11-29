! ============================================================
! 热物性表与插值模块单元测试
!
! 用法（项目根目录）：
!   .\scripts\build_props_test.ps1
!
! 检查项：
!   1. 按 solver.conf 默认路径加载三张表（prop_init）；
!   2. 表读取的鲁棒性：注释行、文本表头、逗号分隔、列数多于 2；
!   3. 节点处插值精确复现表值；区间中点满足线性/对数解析式；
!   4. 超范围截断（clamp）行为与计数；
!   5. 比内能/温度反查往返一致，且 e(T) 与 cp 的梯形积分一致;
!   6. cp、cv、gamma 表之间的一致性，h = e + R T；
!   7. prop_prim 由守恒量恢复原始量（表模式）；
!   8. 常数比热模型退化为改造前的 p=(gamma-1)(E-rho|V|^2/2)。
! ============================================================
program test_props

    use solver_general, only: R, print_info
    use solver_props

    implicit none

    integer :: i, n_fail, idx, unit
    real(8) :: y, ymid, tt, xm, e, T, Tr, gam, err, eint, href
    real(8) :: rho, u, v, p, a, H
    real(8) :: Uvec(4), p_ref
    logical :: ok
    type(PropTable) :: tab
    character(len=200) :: msg
    character(len=128) :: tmp_file

    n_fail = 0

    write(*, '(a)') "=== 1. 按默认路径加载物性表 ==="
    thermo_model = THERMO_TABLE
    mu_interp = INTERP_LOGLOG
    call prop_init(need_mu_table=.true.)
    write(msg, '(a,i5,a,f8.2,a,f8.2,a)') "  cp 表: n = ", cp_tab%n, &
        ", T = ", cp_tab%xmin, " .. ", cp_tab%xmax, " K"
    call print_info(trim(msg))
    if (cp_tab%n < 2 .or. gam_tab%n < 2 .or. mu_tab%n < 2) then
        write(*, '(a)') "FAIL: 物性表未正确加载"
        n_fail = n_fail + 1
    end if
    if (abs(cp_tab%xmin - 280.0d0) > 1.0d-6 .or. abs(cp_tab%xmax - 4000.0d0) > 1.0d-6) then
        write(*, '(a)') "FAIL: cp 表温度范围不是 280..4000 K"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 2. 表读取鲁棒性（注释/表头/逗号/多余列） ==="
    tmp_file = './build/test_props_table.csv'
    open(newunit=unit, file=trim(tmp_file), status='replace', action='write')
    write(unit, '(a)') "# 合成测试表：T, f, 第三列应被忽略"
    write(unit, '(a)') "T[K], f[-], note"
    write(unit, '(a)') "300.0, 1.0, a"
    write(unit, '(a)') "400.0, 2.0, b"
    write(unit, '(a)') "500.0, 4.0, c"
    close(unit)
    call table_load(tab, trim(tmp_file), 'synthetic', INTERP_LINEAR, ok)
    if (.not. ok) then
        write(*, '(a)') "FAIL: 合成表读取失败"
        n_fail = n_fail + 1
    end if
    write(msg, '(a,i3,a,f8.3)') "  合成表 n = ", tab%n, "，xmax = ", tab%xmax
    call print_info(trim(msg))
    if (tab%n /= 3 .or. abs(tab%xmax - 500.0d0) > 1.0d-9) then
        write(*, '(a)') "FAIL: 合成表解析结果不正确"
        n_fail = n_fail + 1
    end if
    y = table_eval(tab, 350.0d0)
    if (abs(y - 1.5d0) > 1.0d-12) then
        write(*, '(a)') "FAIL: 合成表插值不正确"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 3. 节点处插值精确复现 ==="
    err = 0.0d0
    do i = 1, cp_tab%n
        y = table_eval(cp_tab, cp_tab%x(i))
        err = max(err, abs(y - cp_tab%f(i)) / max(abs(cp_tab%f(i)), 1.0d-30))
    end do
    write(msg, '(a,es12.4)') "  cp 节点最大相对误差 = ", err
    call print_info(trim(msg))
    if (err > 1.0d-12) then
        write(*, '(a)') "FAIL: 节点处插值不精确"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 4. 区间中点插值 ==="
    idx = cp_tab%n / 2
    xm = 0.5d0*(cp_tab%x(idx) + cp_tab%x(idx+1))
    ymid = table_eval(cp_tab, xm)
    y = 0.5d0*(cp_tab%f(idx) + cp_tab%f(idx+1))
    write(msg, '(a,es14.6,a,es14.6)') "  线性中点: 插值=", ymid, " 期望=", y
    call print_info(trim(msg))
    if (abs(ymid - y) > 1.0d-9*abs(y)) then
        write(*, '(a)') "FAIL: 线性中点插值"
        n_fail = n_fail + 1
    end if

    ! 对数插值：y = exp(log f_i + t (log f_{i+1} - log f_i))，t 由 log x 得到
    xm = 0.5d0*(mu_tab%x(idx) + mu_tab%x(idx+1))
    ymid = table_eval(mu_tab, xm)
    tt = (log(xm) - log(mu_tab%x(idx))) / (log(mu_tab%x(idx+1)) - log(mu_tab%x(idx)))
    y = exp(log(mu_tab%f(idx)) + tt*(log(mu_tab%f(idx+1)) - log(mu_tab%f(idx))))
    write(msg, '(a,es14.6,a,es14.6)') "  对数中点: 插值=", ymid, " 期望=", y
    call print_info(trim(msg))
    if (abs(ymid - y) > 1.0d-12*abs(y)) then
        write(*, '(a)') "FAIL: 对数中点插值"
        n_fail = n_fail + 1
    end if
    ! 对数插值应比线性插值更接近真实曲线：这里只检查二者差别在合理量级
    y = 0.5d0*(mu_tab%f(idx) + mu_tab%f(idx+1))
    write(msg, '(a,es12.4)') "  对数插值与线性插值的相对差 = ", abs(ymid - y)/y
    call print_info(trim(msg))
    if (abs(ymid - y)/y > 0.01d0) then
        write(*, '(a)') "FAIL: 对数/线性插值差异异常"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 5. 超范围截断 ==="
    cp_tab%n_clamp = 0
    y = table_eval(cp_tab, cp_tab%xmin - 50.0d0)
    if (abs(y - cp_tab%f(1)) > 1.0d-12) then
        write(*, '(a)') "FAIL: 下边界未截断到表首"
        n_fail = n_fail + 1
    end if
    y = table_eval(cp_tab, cp_tab%xmax + 50.0d0)
    if (abs(y - cp_tab%f(cp_tab%n)) > 1.0d-12) then
        write(*, '(a)') "FAIL: 上边界未截断到表尾"
        n_fail = n_fail + 1
    end if
    write(msg, '(a,i8)') "  cp 表截断调用次数 = ", cp_tab%n_clamp
    call print_info(trim(msg))
    if (cp_tab%n_clamp /= 2) then
        write(*, '(a)') "FAIL: 截断计数不正确"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 6. e(T) 与 T(e) 往返 ==="
    err = 0.0d0
    do i = 1, cp_tab%n
        T = cp_tab%x(i)
        e = prop_e(T)
        Tr = prop_T_from_e(e)
        err = max(err, abs(Tr - T))
    end do
    write(msg, '(a,es12.4,a)') "  节点往返最大温度误差 = ", err, " K"
    call print_info(trim(msg))
    if (err > 1.0d-8) then
        write(*, '(a)') "FAIL: e-T 往返不一致"
        n_fail = n_fail + 1
    end if

    ! 区间中点：e 应等于 e_i + 0.5(cv_i+cv_{i+1})*dT
    T = 0.5d0*(cp_tab%x(10) + cp_tab%x(11))
    e = prop_e(T)
    ! 半区间：e(mid) = e_i + 0.5*(cv_i + cv(mid)) * 0.5*dT
    eint = prop_e(cp_tab%x(10)) + 0.25d0*(prop_cv(cp_tab%x(10)) + prop_cv(T)) &
           *(cp_tab%x(11) - cp_tab%x(10))
    write(msg, '(a,es14.6,a,es14.6)') "  中点 e = ", e, " 梯形积分 = ", eint
    call print_info(trim(msg))
    if (abs(e - eint) > 1.0d-8*abs(eint)) then
        write(*, '(a)') "FAIL: e 与 cp 积分不一致"
        n_fail = n_fail + 1
    end if

    ! h(T) 与 T(h) 往返
    err = 0.0d0
    do i = 1, cp_tab%n, 37
        T = cp_tab%x(i)
        Tr = prop_T_from_h(prop_h(T))
        err = max(err, abs(Tr - T))
    end do
    write(msg, '(a,es12.4,a)') "  h-T 往返最大温度误差 = ", err, " K"
    call print_info(trim(msg))
    if (err > 1.0d-8) then
        write(*, '(a)') "FAIL: h-T 往返不一致"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 7. cp / cv / gamma / h 一致性 ==="
    do i = 1, 4
        T = 300.0d0 + 900.0d0*(i-1)
        gam = prop_gam(T)
        href = prop_e(T) + R*T
        write(msg, '(a,f7.1,a,f10.4,a,f10.4,a,f10.4)') "  T=", T, " cp=", prop_cp(T), &
            " cv=", prop_cv(T), " gam_cv=", prop_gam_cv(T)
        call print_info(trim(msg))
        if (prop_cv(T) <= 0.0d0) then
            write(*, '(a)') "FAIL: cv 非正"
            n_fail = n_fail + 1
        end if
        if (abs(prop_gam_cv(T) - gam) > 0.01d0*gam) then
            write(*, '(a)') "FAIL: cp 表与 gamma 表隐含的比热比相差超过 1%"
            n_fail = n_fail + 1
        end if
        ! h = e + R T
        if (abs(prop_h(T) - href) > 1.0d-6*abs(href)) then
            write(*, '(a)') "FAIL: h != e + R T"
            n_fail = n_fail + 1
        end if
        ! a² = gamma R T
        if (abs(prop_a(T)**2 - gam*R*T) > 1.0d-9*gam*R*T) then
            write(*, '(a)') "FAIL: 声速与 gamma 表不一致"
            n_fail = n_fail + 1
        end if
    end do

    write(*, '(a)') "=== 8. prop_prim 恢复原始量（表模式） ==="
    rho = 1.7d0
    T = 2600.0d0
    u = 850.0d0
    v = -40.0d0
    Uvec(1) = rho
    Uvec(2) = rho*u
    Uvec(3) = rho*v
    Uvec(4) = prop_total_energy(rho, T, u, v)
    p_ref = rho*R*T
    call prop_prim(Uvec, rho, u, v, p, T, a, H)
    err = abs(p - p_ref)/p_ref
    err = max(err, abs(T - 2600.0d0)/2600.0d0)
    err = max(err, abs(u - 850.0d0)/850.0d0)
    err = max(err, abs(v + 40.0d0)/40.0d0)
    err = max(err, abs(a - prop_a(2600.0d0))/prop_a(2600.0d0))
    err = max(err, abs(H - (Uvec(4) + p)/1.7d0)/((Uvec(4)+p)/1.7d0))
    write(msg, '(a,f10.2,a,es12.4,a,es12.4,a,es12.4)') "  T=", T, " p=", p, " a=", a, &
        " 最大相对误差=", err
    call print_info(trim(msg))
    if (err > 1.0d-9) then
        write(*, '(a)') "FAIL: prop_prim 表模式恢复不一致"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 9. 常数比热模式与改造前公式一致 ==="
    thermo_model = THERMO_CONST
    gam_const = 1.4d0
    rho = 2.3d0
    T = 900.0d0
    u = 320.0d0
    v = 25.0d0
    Uvec(1) = rho
    Uvec(2) = rho*u
    Uvec(3) = rho*v
    Uvec(4) = rho*R*T/(gam_const - 1.0d0) + 0.5d0*rho*(u*u + v*v)
    call prop_prim(Uvec, rho, u, v, p, T, a, H)
    p_ref = (gam_const - 1.0d0) * (Uvec(4) - 0.5d0*rho*(u*u + v*v))
    err = abs(p - p_ref)/p_ref
    write(msg, '(a,es14.6,a,es14.6,a,es12.4)') "  p=", p, " 原公式=", p_ref, &
        " 相对差=", err
    call print_info(trim(msg))
    if (err > 1.0d-12) then
        write(*, '(a)') "FAIL: 常数比热退化不一致"
        n_fail = n_fail + 1
    end if
    if (abs(T - 900.0d0) > 1.0d-9) then
        write(*, '(a)') "FAIL: 常数比热温度恢复不正确"
        n_fail = n_fail + 1
    end if
    if (abs(a - sqrt(gam_const*R*900.0d0)) > 1.0d-9*a) then
        write(*, '(a)') "FAIL: 常数比热声速不正确"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') "=== 10. 物性趋势 ==="
    if (mu_tab%f(mu_tab%n) <= mu_tab%f(1)) then
        write(*, '(a)') "FAIL: mu(T) 不随温度增大"
        n_fail = n_fail + 1
    end if
    if (cp_tab%f(cp_tab%n) <= cp_tab%f(1)) then
        write(*, '(a)') "FAIL: cp(T) 不随温度增大"
        n_fail = n_fail + 1
    end if
    if (gam_tab%f(gam_tab%n) >= gam_tab%f(1)) then
        write(*, '(a)') "FAIL: gamma(T) 不随温度减小"
        n_fail = n_fail + 1
    end if

    write(*, '(a)') ""
    if (n_fail == 0) then
        write(*, '(a)') "ALL PROPERTY TESTS PASSED"
    else
        write(*, '(a,i3,a)') "PROPERTY TESTS FAILED: ", n_fail, " check(s)"
        error stop 1
    end if

end program test_props
