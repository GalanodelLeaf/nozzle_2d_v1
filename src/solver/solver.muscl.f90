
! 最小二乘梯度重构 + 限制器 + MUSCL重构，将值提升到二阶精度

module solver_muscl

    use solver_general
    use solver_math

    implicit none
    
contains

    ! 组装几何矩阵，在计算开始前进行一次即可
    subroutine muscl_assemble_M()
        integer :: x, y
        real(8) :: dx(2,1), M(2,2)
        call print_log("Assembling matrix Minv")
        do x = 1, total_x
            do y = 1, total_y
                M = reshape([0,0,0,0], shape=[2,2])
                if (x > 1) then
                    dx = reshape(meshes(x-1,y)%center - meshes(x,y)%center, shape=[2,1])
                    M = M + matmul(dx, transpose(dx)) / norm2(dx)**2
                end if
                if (x < total_x) then
                    dx = reshape(meshes(x+1,y)%center - meshes(x,y)%center, shape=[2,1])
                    M = M + matmul(dx, transpose(dx)) / norm2(dx)**2
                end if
                if (y > 1) then
                    dx = reshape(meshes(x,y-1)%center - meshes(x,y)%center, shape=[2,1])
                    M = M + matmul(dx, transpose(dx)) / norm2(dx)**2
                end if
                if (y < total_y) then
                    dx = reshape(meshes(x,y+1)%center - meshes(x,y)%center, shape=[2,1])
                    M = M + matmul(dx, transpose(dx)) / norm2(dx)**2
                end if
                call math_inv_2x2(2, M, meshes(x,y)%Minv)
            end do
        end do
    end subroutine

    ! MUSCL重构，返回插值后的左右守恒量
    subroutine muscl_interpolat(xc, yc, xn, yn, UL, UR)
        integer, intent(in) :: xc, yc, xn, yn
        real(8), intent(out) :: UL(4), UR(4)
        real(8) :: gradc(4,2), gradn(4,2)
        real(8) :: midc(4,1), midn(4,1)
        integer :: dc, dn

        if (xn == xc .and. yn == yc - 1) then
            dc = 1
            dn = 3
        else if (xn == xc + 1 .and. yn == yc) then
            dc = 2
            dn = 4
        else if (xn == xc .and. yn == yc + 1) then
            dc = 3
            dn = 1
        else if (xn == xc - 1 .and. yn == yc) then
            dc = 4
            dn = 2
        else
            ! 不是相邻单元就无法确定重构方向，直接终止，避免用未初始化的dc/dn索引
            call print_error("Cells are not neibours")
            error stop
        endif
        gradc = muscl_lsq_grad(xc, yc)
        gradn = muscl_lsq_grad(xn, yn)
        ! midc = matmul(gradc, reshape(meshes(xc,yc)%c_to_edge(dc) * meshes(xc,yc)%ne(:,dc), shape=[2,1]))
        ! midn = matmul(gradn, reshape(meshes(xn,yn)%c_to_edge(dn) * meshes(xn,yn)%ne(:,dn), shape=[2,1]))
        midc = matmul(gradc, reshape(meshes(xc,yc)%face_center(:,dc), shape=[2,1]))
        midn = matmul(gradn, reshape(meshes(xn,yn)%face_center(:,dn), shape=[2,1]))
        UL = meshes(xc,yc)%U + midc(:,1)
        UR = meshes(xn,yn)%U + midn(:,1)
    end subroutine

    ! 基于最小二乘梯度重构LSQ计算守恒量的梯度
    ! 如果基本物理量有变动，请记得修改此项
    function muscl_lsq_grad(x, y) result(grad)
        integer, intent(in) :: x, y
        real(8) :: grad(4,2), b(2,1), d(2,1), mid(1,2)
        integer :: i
        ! 组装标量场相关向量
        do i = 1, 4
            ! 每个分量的b必须从零开始累加，否则会带上前面分量的贡献
            b = reshape([0,0], shape=[2,1])
            if (x > 1) then
                d = reshape(meshes(x-1,y)%center - meshes(x,y)%center, shape=[2,1])
                b = b + d * (meshes(x-1,y)%U(i) - meshes(x,y)%U(i)) / norm2(d)**2
            end if
            if (x < total_x) then
                d = reshape(meshes(x+1,y)%center - meshes(x,y)%center, shape=[2,1])
                b = b + d * (meshes(x+1,y)%U(i) - meshes(x,y)%U(i)) / norm2(d)**2
            end if
            if (y > 1) then
                d = reshape(meshes(x,y-1)%center - meshes(x,y)%center, shape=[2,1])
                b = b + d * (meshes(x,y-1)%U(i) - meshes(x,y)%U(i)) / norm2(d)**2
            end if
            if (y < total_y) then
                d = reshape(meshes(x,y+1)%center - meshes(x,y)%center, shape=[2,1])
                b = b + d * (meshes(x,y+1)%U(i) - meshes(x,y)%U(i)) / norm2(d)**2
            end if
            mid = transpose(matmul(meshes(x,y)%Minv, b))
            grad(i,:) = mid(1,:)
        end do
        grad = muscl_limit_grad(x, y, grad)
    end function

    ! Barth-Jespersen 限制器：逐分量求缩放因子，使单元四个面中点的重构值
    ! 不超出本单元及相邻单元的极值范围
    function muscl_limit_grad(x, y, grad_in) result(grad_out)
        integer, intent(in) :: x, y
        real(8), intent(in) :: grad_in(4,2)
        real(8) :: grad_out(4,2)
        integer :: i, e, nx, ny
        real(8) :: ucen, umin, umax, uface, du, phi, phi_e

        grad_out = grad_in
        do i = 1, 4
            ucen = meshes(x,y)%U(i)
            umin = ucen
            umax = ucen
            do e = 1, 4
                nx = x + nb(1,e)
                ny = y + nb(2,e)
                if (nx < 1 .or. nx > total_x .or. ny < 1 .or. ny > total_y) cycle
                umin = min(umin, meshes(nx,ny)%U(i))
                umax = max(umax, meshes(nx,ny)%U(i))
            end do
            if (umax - umin < 1.0e-14) cycle   ! 局部常值，不用限
            phi = 1.0
            do e = 1, 4
                ! 该面中点的无限制重构值
                ! uface = ucen + dot_product(grad_in(i,:), &
                !         meshes(x,y)%c_to_edge(e) * meshes(x,y)%ne(:,e))
                uface = ucen + dot_product(grad_in(i,:), meshes(x,y)%face_center(:,e))
                du = uface - ucen
                if (du > 0.0) then
                    phi_e = (umax - ucen) / du
                else if (du < 0.0) then
                    phi_e = (umin - ucen) / du
                else
                    phi_e = 1.0
                end if
                phi = min(phi, phi_e)
            end do
            phi = max(0.0, min(1.0, phi))
            grad_out(i,:) = phi * grad_in(i,:)
        end do
    end function
    
end module solver_muscl