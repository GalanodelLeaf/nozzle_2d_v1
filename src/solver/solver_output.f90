! 结果输出：把守恒量换算成便于后处理的原始量并写成 CSV。
!
! 单独成模块是因为换算需要 solver_props 的物性接口，而 solver_props 又依赖
! solver_general（气体常数、日志）；把输出放在这里可以避免两个模块相互 use。

module solver_output

    use solver_general
    use solver_props

    implicit none

contains

    ! 输出便于后处理的原始量 CSV
    subroutine save_flow_csv(path)
        character(len=*), intent(in) :: path
        integer :: x, y
        real(8) :: rho, u, v, p, T, a, H

        call print_log("Flow CSV saved: "//trim(path))
        open(14, file=path, status='replace', action='write')
        write(14, '(a)') "x,r,rho,u,v,p,T,mach"
        do y = 1, total_y
            do x = 1, total_x
                call prop_prim(meshes(x,y)%U, rho, u, v, p, T, a, H)
                write(14, '(1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10,a,1pe18.10)') &
                    meshes(x,y)%center(1), ",", meshes(x,y)%center(2), ",", &
                    rho, ",", u, ",", v, ",", p, ",", T, ",", sqrt(u*u + v*v) / a
            end do
        end do
        close(14)
    end subroutine save_flow_csv

end module solver_output
