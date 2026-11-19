! 一维 Roe 近似 Riemann 通量，附带熵修正。
!
! 本模块是 src/solver/solver_roe.f90 的一维版本，公式逐项对应：
!   * Roe 平均速度/总焓用 sqrt(rho) 加权；
!   * 三种波（u-a, u, u+a）的波强度和特征向量与二维版本一致（剪切波在
!     一维下消失，波强度为零）；
!   * 熵修正保留二维代码中的两种可选写法，便于对照检验。
!
! 二维版本中的 Roe 平均密度写成 ((sqrt(rhoL)+sqrt(rhoR))/2)^2，与教科书的
! sqrt(rhoL*rhoR) 不同。本程序默认复现项目写法（project），同时提供标准写法
! （standard）用于对比，二者差别会在验证报告里量化。

module sod_roe

    use sod_general

    implicit none

    ! Roe 平均密度的取法
    integer, parameter :: ROE_DENSITY_PROJECT = 1
    integer, parameter :: ROE_DENSITY_STANDARD = 2

    ! 熵修正方式
    integer, parameter :: ENTROPY_NONE = 0
    integer, parameter :: ENTROPY_PROJECT = 1
    integer, parameter :: ENTROPY_HARTEN = 2

    ! 诊断计数：整个计算过程中声波熵修正被触发的次数
    integer :: entropy_fix_count = 0

contains

    subroutine roe_reset_diagnostics()
        entropy_fix_count = 0
    end subroutine

    integer function roe_entropy_fix_count() result(n)
        n = entropy_fix_count
    end function

    ! 物理通量 F(U)
    pure subroutine physical_flux(U, gam, F)
        real(8), intent(in) :: U(3), gam
        real(8), intent(out) :: F(3)
        type(prim) :: w

        call cons_to_prim(U, gam, w)
        F(1) = U(2)
        F(2) = U(2) * w%u + w%p
        F(3) = w%u * (U(3) + w%p)
    end subroutine

    ! Roe 通量：0.5*(FL+FR) - 0.5*sum |lambda_k| alpha_k K_k
    subroutine roe_flux(UL, UR, gam, flux, dens_mode, ent_mode)
        real(8), intent(in) :: UL(3), UR(3), gam
        real(8), intent(out) :: flux(3)
        integer, intent(in) :: dens_mode, ent_mode
        type(prim) :: wl, wr
        real(8) :: hl, hr, sl, sr, rho_roe, u_roe, h_roe, a_roe, al, ar
        real(8) :: lam(3), alpha(3), rvec(3, 3), Fl(3), Fr(3)
        real(8) :: dp, du, dr, delta, l1l, l1r, l3l, l3r
        integer :: k

        call cons_to_prim(UL, gam, wl)
        call cons_to_prim(UR, gam, wr)

        hl = (UL(3) + wl%p) / UL(1)
        hr = (UR(3) + wr%p) / UR(1)
        al = sound_speed(wl, gam)
        ar = sound_speed(wr, gam)

        sl = sqrt(UL(1))
        sr = sqrt(UR(1))

        if (dens_mode == ROE_DENSITY_STANDARD) then
            rho_roe = sl * sr
        else
            rho_roe = 0.25d0 * (sl + sr)**2
        end if
        u_roe = (wl%u * sl + wr%u * sr) / (sl + sr)
        h_roe = (hl * sl + hr * sr) / (sl + sr)
        a_roe = sqrt(max((gam - 1.0d0) * (h_roe - 0.5d0 * u_roe**2), tiny_pos))

        ! 特征值
        lam(1) = u_roe - a_roe
        lam(2) = u_roe
        lam(3) = u_roe + a_roe

        ! 熵修正
        select case (ent_mode)
        case (ENTROPY_PROJECT)
            ! 与 solver_roe.f90 的 roe_entropy_fix 完全相同的公式
            l1l = wl%u - al
            l1r = wr%u - ar
            l3l = wl%u + al
            l3r = wr%u + ar
            if (l1l < 0.0d0 .and. l1r > 0.0d0) then
                lam(1) = l1l * (l1r - lam(1)) / (l1r - l1l)
                entropy_fix_count = entropy_fix_count + 1
            end if
            if (l3l < 0.0d0 .and. l3r > 0.0d0) then
                lam(3) = l3r * (lam(3) - l3l) / (l3r - l3l)
                entropy_fix_count = entropy_fix_count + 1
            end if
        case (ENTROPY_HARTEN)
            ! Harten 熵修正：|lambda| < delta 时用抛物线抹平
            delta = 0.1d0 * max(al, ar)
            do k = 1, 3, 2
                if (abs(lam(k)) < delta) then
                    lam(k) = 0.5d0 * (lam(k)**2 / delta + delta)
                    entropy_fix_count = entropy_fix_count + 1
                end if
            end do
        case default
            ! 不做修正
        end select

        ! 波强度
        dp = wr%p - wl%p
        du = wr%u - wl%u
        dr = UR(1) - UL(1)
        alpha(1) = (dp - rho_roe * a_roe * du) / (2.0d0 * a_roe**2)
        alpha(2) = dr - dp / a_roe**2
        alpha(3) = (dp + rho_roe * a_roe * du) / (2.0d0 * a_roe**2)

        ! 右特征向量
        rvec(:, 1) = [1.0d0, u_roe - a_roe, h_roe - u_roe * a_roe]
        rvec(:, 2) = [1.0d0, u_roe, 0.5d0 * u_roe**2]
        rvec(:, 3) = [1.0d0, u_roe + a_roe, h_roe + u_roe * a_roe]

        ! 物理通量平均 + 迎风耗散
        call physical_flux(UL, gam, Fl)
        call physical_flux(UR, gam, Fr)
        flux = 0.5d0 * (Fl + Fr)
        do k = 1, 3
            flux = flux - 0.5d0 * abs(lam(k)) * alpha(k) * rvec(:, k)
        end do
    end subroutine

end module sod_roe
