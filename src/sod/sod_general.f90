! 一维 Euler 方程的基础定义：
!   U = [rho, rho*u, E]，F = [rho*u, rho*u^2 + p, u*(E+p)]
! 其中 E = p/(gamma-1) + 0.5*rho*u^2。
!
! 守恒量/基本量的换算与 src/solver/solver_props.f90 中的常数比热特例
! （p = (gamma-1)(E - rho|V|^2/2)）一致，只是这里去掉二维的 v 分量，
! 供 Sod 激波管验证程序使用。

module sod_general

    implicit none

    ! 气体参数：Sod 问题的标准取值
    real(8), parameter :: gam_default = 1.4d0

    ! 计算域与初始间断位置
    real(8), parameter :: x_domain_left = 0.0d0
    real(8), parameter :: x_domain_right = 1.0d0
    real(8), parameter :: x_diaphragm = 0.5d0

    ! 判断密度/压力是否退化的下限
    real(8), parameter :: tiny_pos = 1.0d-12

    ! 基本物理量（原始变量）
    type :: prim
        real(8) :: rho = 0.0d0
        real(8) :: u = 0.0d0
        real(8) :: p = 0.0d0
    end type prim

contains

    ! 守恒量 -> 基本量
    pure subroutine cons_to_prim(U, gam, w)
        real(8), intent(in) :: U(3), gam
        type(prim), intent(out) :: w

        w%rho = U(1)
        w%u = U(2) / U(1)
        w%p = (gam - 1.0d0) * (U(3) - 0.5d0 * U(2)**2 / U(1))
    end subroutine

    ! 基本量 -> 守恒量
    pure subroutine prim_to_cons(w, gam, U)
        type(prim), intent(in) :: w
        real(8), intent(in) :: gam
        real(8), intent(out) :: U(3)

        U(1) = w%rho
        U(2) = w%rho * w%u
        U(3) = w%p / (gam - 1.0d0) + 0.5d0 * w%rho * w%u**2
    end subroutine

    ! 声速
    pure function sound_speed(w, gam) result(a)
        type(prim), intent(in) :: w
        real(8), intent(in) :: gam
        real(8) :: a

        a = sqrt(max(gam * w%p / w%rho, tiny_pos))
    end function

    ! 比内能 e = p / ((gamma-1) rho)
    pure function specific_internal_energy(w, gam) result(e)
        type(prim), intent(in) :: w
        real(8), intent(in) :: gam
        real(8) :: e

        e = w%p / ((gam - 1.0d0) * w%rho)
    end function

    ! 带前缀的日志输出，便于和主求解器的日志区分
    subroutine sod_log(msg)
        character(len=*), intent(in) :: msg
        write(*, '(a,1x,a)') "[SOD][LOG]", msg
    end subroutine

    subroutine sod_warn(msg)
        character(len=*), intent(in) :: msg
        write(*, '(a,1x,a)') "[SOD][WARN]", msg
    end subroutine

    subroutine sod_error(msg)
        character(len=*), intent(in) :: msg
        write(*, '(a,1x,a)') "[SOD][ERROR]", msg
    end subroutine

end module sod_general
