! 一维 MUSCL 重构：最小二乘梯度 + Barth-Jespersen 限制器。
!
! 本模块是 src/solver/solver.muscl.f90 的一维版本，算法逐项对应：
!   * 梯度仍用最小二乘（1D 均匀网格退化为中心差分）；
!   * 限制器仍按“重构后的面值不得超出本单元及相邻单元的极值范围”
!     逐分量求缩放因子 phi，最后把梯度乘以 phi；
!   * 面值仍由 U_cell + grad * (x_face - x_cell) 计算。
!
! 与二维版本唯一的区别是邻居从 4 个减为 2 个，几何矩阵不再需要求逆。

module sod_muscl

    use sod_general

    implicit none

contains

    ! 计算所有单元（含鬼单元）的守恒量梯度 grad(:, i)，dim = 1
    ! limit = .true. 时施加 Barth-Jespersen 限制器
    subroutine muscl_gradients(U, xc, lo, hi, grad, limit)
        integer, intent(in) :: lo, hi
        real(8), intent(in) :: U(3, lo:hi), xc(lo:hi)
        real(8), intent(out) :: grad(3, lo:hi)
        logical, intent(in) :: limit
        integer :: i, k, j, side
        real(8) :: b, cnt, d, umin, umax, uface, du, phi, phi_e, xf

        do i = lo, hi
            do k = 1, 3
                ! 最小二乘：grad = sum_j (U_j-U_i)(x_j-x_i)/|x_j-x_i|^2 / sum_j (x_j-x_i)^2/|x_j-x_i|^2
                b = 0.0d0
                cnt = 0.0d0
                do side = -1, 1, 2
                    j = i + side
                    if (j < lo .or. j > hi) cycle
                    d = xc(j) - xc(i)
                    b = b + (U(k, j) - U(k, i)) / d
                    cnt = cnt + 1.0d0
                end do
                grad(k, i) = b / max(cnt, 1.0d0)
            end do

            if (.not. limit) cycle

            ! Barth-Jespersen 限制器：逐分量、逐面计算缩放因子
            do k = 1, 3
                umin = U(k, i)
                umax = U(k, i)
                do side = -1, 1, 2
                    j = i + side
                    if (j < lo .or. j > hi) cycle
                    umin = min(umin, U(k, j))
                    umax = max(umax, U(k, j))
                end do
                if (umax - umin < 1.0d-14) then
                    ! 局部常值，梯度本来就应为零
                    grad(k, i) = 0.0d0
                    cycle
                end if

                phi = 1.0d0
                do side = -1, 1, 2
                    j = i + side
                    if (j < lo .or. j > hi) cycle
                    xf = 0.5d0 * (xc(i) + xc(j))
                    uface = U(k, i) + grad(k, i) * (xf - xc(i))
                    du = uface - U(k, i)
                    if (du > 0.0d0) then
                        phi_e = (umax - U(k, i)) / du
                    else if (du < 0.0d0) then
                        phi_e = (umin - U(k, i)) / du
                    else
                        phi_e = 1.0d0
                    end if
                    phi = min(phi, phi_e)
                end do
                phi = max(0.0d0, min(1.0d0, phi))
                grad(k, i) = phi * grad(k, i)
            end do
        end do
    end subroutine

    ! 由单元 i、j 的守恒量重构公共面上的左右状态
    pure subroutine muscl_face(U, xc, grad, i, j, xf, Ul, Ur, lo, hi)
        integer, intent(in) :: i, j, lo, hi
        real(8), intent(in) :: U(3, lo:hi), xc(lo:hi), grad(3, lo:hi), xf
        real(8), intent(out) :: Ul(3), Ur(3)

        Ul = U(:, i) + grad(:, i) * (xf - xc(i))
        Ur = U(:, j) + grad(:, j) * (xf - xc(j))
    end subroutine

end module sod_muscl
