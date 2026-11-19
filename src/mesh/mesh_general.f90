module mesh_general

    implicit none
    
    type::Point
        real(8)::x, y
    end type Point

    type::MeshPoint
        type(Point)::pt
        real(8)::xi, eta
        real(8)::P, Q
    end type MeshPoint

    real(8)::LL, LR, omega, sigma, rt
    real(8)::limit                              ! 允许的最大的偏离正交的角度，不建议设置得太低，建议10deg左右
    integer::nL, nR, nY, ni
    integer::n_xt = 0, n_yt = 0              ! x和y方向的总的点数

    type(Point), allocatable::dp(:), dpp(:)  ! design_points，插值前和插值后

end module mesh_general

