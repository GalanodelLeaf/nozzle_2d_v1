! Sod 激波管问题的精确解（一维 Euler 方程 Riemann 问题）。
!
! 参考：E. F. Toro, "Riemann Solvers and Numerical Methods for Fluid Dynamics",
!       3rd ed., Chapter 4 (The Riemann Problem).
!
! 求解思路：
!   1. 用二分法求星区压力 p*：f(p*) = fL(p*) + fR(p*) + uR - uL = 0；
!   2. 由 p* 得到接触面速度 u*；
!   3. 按 (x - x0)/t 把计算域分成左行波、星区、右行波，逐点采样。
!
! 该精确解与数值格式完全独立，用来给 Roe/MUSCL 结果做误差统计。

module sod_exact

    use sod_general

    implicit none

contains

    ! Toro 书中的压力函数 f(p)，对给定一侧状态
    pure function pressure_function(p, w, gam) result(f)
        real(8), intent(in) :: p, gam
        type(prim), intent(in) :: w
        real(8) :: f, a, aa, bb, pr

        a = sound_speed(w, gam)
        if (p > w%p) then
            ! 激波分支
            aa = 2.0d0 / ((gam + 1.0d0) * w%rho)
            bb = (gam - 1.0d0) / (gam + 1.0d0) * w%p
            f = (p - w%p) * sqrt(aa / (p + bb))
        else
            ! 稀疏波分支
            pr = max(p / w%p, tiny_pos)
            f = 2.0d0 * a / (gam - 1.0d0) * &
                (pr**((gam - 1.0d0) / (2.0d0 * gam)) - 1.0d0)
        end if
    end function

    ! 求星区压力 p* 和接触面速度 u*
    subroutine exact_star(wl, wr, gam, ps, us)
        type(prim), intent(in) :: wl, wr
        real(8), intent(in) :: gam
        real(8), intent(out) :: ps, us
        real(8) :: lo, hi, mid, flo, fhi, fmid
        integer :: iter

        ! f(p) 单调递增，先找包含根的区间
        lo = 1.0d-12
        flo = pressure_function(lo, wl, gam) + pressure_function(lo, wr, gam) + wr%u - wl%u
        if (flo > 0.0d0) then
            call sod_error("exact_star: vacuum state, no solution")
            error stop
        end if
        hi = max(wl%p, wr%p)
        do iter = 1, 100
            fhi = pressure_function(hi, wl, gam) + pressure_function(hi, wr, gam) + wr%u - wl%u
            if (fhi > 0.0d0) exit
            hi = 2.0d0 * hi
        end do
        if (fhi <= 0.0d0) then
            call sod_error("exact_star: failed to bracket p*")
            error stop
        end if

        ! 二分法，200 次足以达到双精度机器精度
        do iter = 1, 200
            mid = 0.5d0 * (lo + hi)
            fmid = pressure_function(mid, wl, gam) + pressure_function(mid, wr, gam) + wr%u - wl%u
            if (fmid > 0.0d0) then
                hi = mid
            else
                lo = mid
            end if
        end do
        ps = 0.5d0 * (lo + hi)
        us = 0.5d0 * (wl%u + wr%u) + 0.5d0 * &
             (pressure_function(ps, wr, gam) - pressure_function(ps, wl, gam))
    end subroutine

    ! 在 (x, t) 处采样精确解；ps、us 由 exact_star 预先算好
    subroutine exact_sample(x, t, wl, wr, gam, ps, us, w)
        real(8), intent(in) :: x, t, gam, ps, us
        type(prim), intent(in) :: wl, wr
        type(prim), intent(out) :: w
        real(8) :: s, a, al, ar, asl, asr, rstar, shock_speed, ratio

        if (t <= 0.0d0) then
            if (x < x_diaphragm) then
                w = wl
            else
                w = wr
            end if
            return
        end if

        s = (x - x_diaphragm) / t

        if (s <= us) then
            ! ---- 接触面左侧 ----
            if (ps > wl%p) then
                ! 左行激波
                ratio = ps / wl%p
                rstar = wl%rho * (ratio + (gam - 1.0d0) / (gam + 1.0d0)) / &
                        ((gam - 1.0d0) / (gam + 1.0d0) * ratio + 1.0d0)
                al = sound_speed(wl, gam)
                shock_speed = wl%u - al * sqrt(0.5d0 * (gam + 1.0d0) / gam * ratio + &
                                               0.5d0 * (gam - 1.0d0) / gam)
                if (s < shock_speed) then
                    w = wl
                else
                    w%rho = rstar
                    w%u = us
                    w%p = ps
                end if
            else
                ! 左行稀疏波
                al = sound_speed(wl, gam)
                if (s < wl%u - al) then
                    w = wl
                else
                    rstar = wl%rho * (ps / wl%p)**(1.0d0 / gam)
                    asl = sqrt(gam * ps / rstar)
                    if (s > us - asl) then
                        w%rho = rstar
                        w%u = us
                        w%p = ps
                    else
                        ! 稀疏波扇区
                        a = 2.0d0 / (gam + 1.0d0) * &
                            (al + 0.5d0 * (gam - 1.0d0) * (wl%u - s))
                        w%u = s + a
                        w%rho = wl%rho * (a / al)**(2.0d0 / (gam - 1.0d0))
                        w%p = wl%p * (a / al)**(2.0d0 * gam / (gam - 1.0d0))
                    end if
                end if
            end if
        else
            ! ---- 接触面右侧 ----
            if (ps > wr%p) then
                ! 右行激波
                ratio = ps / wr%p
                rstar = wr%rho * (ratio + (gam - 1.0d0) / (gam + 1.0d0)) / &
                        ((gam - 1.0d0) / (gam + 1.0d0) * ratio + 1.0d0)
                ar = sound_speed(wr, gam)
                shock_speed = wr%u + ar * sqrt(0.5d0 * (gam + 1.0d0) / gam * ratio + &
                                               0.5d0 * (gam - 1.0d0) / gam)
                if (s > shock_speed) then
                    w = wr
                else
                    w%rho = rstar
                    w%u = us
                    w%p = ps
                end if
            else
                ! 右行稀疏波
                ar = sound_speed(wr, gam)
                if (s > wr%u + ar) then
                    w = wr
                else
                    rstar = wr%rho * (ps / wr%p)**(1.0d0 / gam)
                    asr = sqrt(gam * ps / rstar)
                    if (s < us + asr) then
                        w%rho = rstar
                        w%u = us
                        w%p = ps
                    else
                        a = 2.0d0 / (gam + 1.0d0) * &
                            (ar + 0.5d0 * (gam - 1.0d0) * (s - wr%u))
                        w%u = s - a
                        w%rho = wr%rho * (a / ar)**(2.0d0 / (gam - 1.0d0))
                        w%p = wr%p * (a / ar)**(2.0d0 * gam / (gam - 1.0d0))
                    end if
                end if
            end if
        end if
    end subroutine

end module sod_exact
