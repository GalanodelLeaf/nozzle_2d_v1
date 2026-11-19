
! Roe格式的对流通量密度计算

module solver_roe

    use solver_general
    use solver_muscl
    use solver_bc

    implicit none

    integer :: trig_conunter
    character(len=128) :: str
    
contains

    ! 计算roe通量密度
    ! x 当前网格单元的x坐标
    ! y 当前网格单元的y坐标
    ! e 要计算通量的边
    function roe_flux(x, y, e) result(flux)
        integer, intent(in) :: x, y, e
        real(8) :: flux(4)
        real(8) :: vnl, vnr, vtl, vtr, gammal, gammar, Hl, Hr, al, ar
        real(8) :: vn_ave, vt_ave, rho_ave, H_ave, a_ave, vx_ave, vy_ave
        real(8) :: lambda(4)                                   ! 特征值
        real(8) :: lambda1l, lambda1r, lambda4l, lambda4r
        real(8) :: K(4,4)
        real(8) :: alpha(4)                                    ! 波强度
        real(8) :: Ul(4), Ur(4)
        real(8) :: Fl(4), Fr(4)
        real(8) :: Wl(5), Wr(5)                                ! 基本物理量 W =[rho, u, v, p, E]
        real(8) :: ne(2), nt(2)                                ! 单位外法、切向量
        integer :: i, nx, ny
        nx = x + nb(1,e)
        ny = y + nb(2,e)
        ! 更新左右守恒量和反解基本物理量
        gammal = meshes(x,y)%gamma
        ! 判断边界。需要外推的单独计算
        if (nx < 1 .or. nx > total_x .or. ny < 1 .or. ny > total_y) then
            ! 边界边：左状态取 owner，右状态单独构造
            gammar = gammal
            Ul = meshes(x,y)%U
            call bc_interpolat_face(x, y, e, Ur)
        else
            gammar = meshes(nx,ny)%gamma
            call muscl_interpolat(x, y, nx, ny, Ul, Ur)
        end if
        call sol_solve_basic(Ul, gammal, Wl(1), Wl(2), Wl(3), Wl(4), Wl(5))
        call sol_solve_basic(Ur, gammar, Wr(1), Wr(2), Wr(3), Wr(4), Wr(5))
        ! 规定从L指向R为正
        ne = meshes(x,y)%ne(:,e)
        nt(1) = ne(2)
        nt(2) = -ne(1)
        vnl = dot_product(Ul(2:3) / Ul(1), ne)
        vnr = dot_product(Ur(2:3) / Ur(1), ne)
        vtl = dot_product(Ul(2:3) / Ul(1), nt)
        vtr = dot_product(Ur(2:3) / Ur(1), nt)
        Hl = gammal * Wl(5) / Wl(1) - 0.5 * (gammal - 1) * (Wl(2)**2 + Wl(3)**2)
        Hr = gammar * Wr(5) / Wr(1) - 0.5 * (gammar - 1) * (Wr(2)**2 + Wr(3)**2)
        al = sqrt(max((gammal - 1.0) * (Hl - 0.5 * (Wl(2)**2 + Wl(3)**2)), 1.0e-12))
        ar = sqrt(max((gammar - 1.0) * (Hr - 0.5 * (Wr(2)**2 + Wr(3)**2)), 1.0e-12))
        ! 计算Roe平均值
        rho_ave = sqrt(Wl(1) * Wr(1))
        ! rho_ave = ((sqrt(Wl(1)) + sqrt(Wr(1))) / 2d0 ) ** 2
        vn_ave = (vnl * sqrt(Wl(1)) + vnr * sqrt(Wr(1))) / (sqrt(Wl(1)) + sqrt(Wr(1)))
        vt_ave = (vtl * sqrt(Wl(1)) + vtr * sqrt(Wr(1))) / (sqrt(Wl(1)) + sqrt(Wr(1)))
        H_ave = (Hl * sqrt(Wl(1)) + Hr * sqrt(Wr(1))) / (sqrt(Wl(1)) + sqrt(Wr(1)))
        vx_ave = (Wl(2) * sqrt(Wl(1)) + Wr(2) * sqrt(Wr(1))) / (sqrt(Wl(1)) + sqrt(Wr(1)))
        vy_ave = (Wl(3) * sqrt(Wl(1)) + Wr(3) * sqrt(Wr(1))) / (sqrt(Wl(1)) + sqrt(Wr(1)))
        ! Roe 平均声速必须由 H_ave 和 Roe 平均速度计算，不能用左右声速加权平均
        a_ave = sqrt(max((gammal - 1.0d0) * &
                (H_ave - 0.5d0*(vx_ave**2 + vy_ave**2)), 1.0d-12))
        ! 计算特征值
        lambda(1) = vn_ave - a_ave
        lambda(2) = vn_ave
        lambda(3) = vn_ave
        lambda(4) = vn_ave + a_ave
        ! DEBUG
        if (x > 198 .and. x < 202 .and. mod(y, 100) == 0) then
            write(str, '(a,1x,3(1pe12.4,1x))') "Throat left velocity lambda:", lambda(1), lambda1l, lambda1r
            call print_info(trim(str))
            write(str, '(a,1x,3(1pe12.4,1x))') "Throat right velocity lambda:", lambda(4), lambda4l, lambda4r
            call print_info(trim(str))
            write(str, '(a,1x,1(1pe12.4,1x))') "Local mach number:", vn_ave / a_ave
            call print_info(trim(str))
        end if
        ! 计算波强度
        alpha(1) = (Wr(4) - Wl(4) - rho_ave * a_ave * (vnr - vnl)) / (2.0 * a_ave**2)
        alpha(2) = Wr(1) - Wl(1) - (Wr(4) - Wl(4)) / a_ave**2
        alpha(3) = rho_ave * (vtr - vtl)
        alpha(4) = (Wr(4) - Wl(4) + rho_ave * a_ave * (vnr - vnl)) / (2.0 * a_ave**2)
        ! 计算物理通量
        Fl(1) = Wl(1) * vnl
        Fl(2) = Wl(1) * Wl(2) * vnl + Wl(4) * ne(1)
        Fl(3) = Wl(1) * Wl(3) * vnl + Wl(4) * ne(2)
        Fl(4) = vnl * (Wl(4) + Wl(5))
        Fr(1) = Wr(1) * vnr
        Fr(2) = Wr(1) * Wr(2) * vnr + Wr(4) * ne(1)
        Fr(3) = Wr(1) * Wr(3) * vnr + Wr(4) * ne(2)
        Fr(4) = vnr * (Wr(4) + Wr(5))
        ! 计算特征向量
        ! 左行波
        K(1,1) = 1.0
        K(2,1) = vx_ave - a_ave * ne(1)
        K(3,1) = vy_ave - a_ave * ne(2)
        K(4,1) = H_ave - vn_ave * a_ave
        ! 熵波
        K(1,2) = 1.0
        K(2,2) = vx_ave
        K(3,2) = vy_ave
        K(4,2) = 0.5 * (vx_ave**2 + vy_ave**2)
        ! 剪切波
        K(1,3) = 0
        K(2,3) = ne(2)
        K(3,3) = -ne(1)
        K(4,3) = vx_ave * ne(2) - vy_ave * ne(1)
        ! 右行波
        K(1,4) = 1.0
        K(2,4) = vx_ave + a_ave * ne(1)
        K(3,4) = vy_ave + a_ave * ne(2)
        K(4,4) = H_ave + vn_ave * a_ave
        ! 如果有跨声速情况，进行熵修正
        lambda1l = vnl - al
        lambda1r = vnr - ar
        lambda4l = vnl + al
        lambda4r = vnr + ar
        if (lambda1l < 0 .and. lambda1r > 0) then
            trig_conunter = trig_conunter + 1
            call roe_entropy_fix(lambda(1), lambda1l, lambda1r, is_left=.true.)
            flux = Fl + lambda(1) * alpha(1) * K(:,1)
        else if (lambda4l < 0 .and. lambda4r > 0) then
            trig_conunter = trig_conunter + 1
            call roe_entropy_fix(lambda(4), lambda4l, lambda4r, is_left=.false.)
            flux = Fr - lambda(4) * alpha(4) * K(:,4)
        ! 否则按正常通量操作即可
        else
            flux = 0.5 * (Fl + Fr)
            do i = 1, 4
                flux = flux - alpha(i) * lambda(i) * K(:,i)
            end do
        end if
        
    end function

    subroutine roe_entropy_fix(lam, laml, lamr, is_left)
        real(8), intent(inout) :: lam
        real(8), intent(in) :: laml, lamr
        logical, intent(in) :: is_left
        ! 左波修正
        if (is_left) then
            lam = laml * (lamr - lam) / (lamr - laml)
        ! 右波修正
        else
            lam = lamr * (lam - laml) / (lamr - laml)
        end if
    end subroutine
    
end module solver_roe