module solver_math

    use solver_general

    implicit none
    
contains

    ! 求逆，仅适用于2x2非奇异
    subroutine math_inv_2x2(n, m_in, m_out)
        integer, intent(in) :: n
        real(8), intent(in) :: m_in(n,n)
        real(8), intent(out) :: m_out(n,n)
        real(8) :: det, dmax
        
        det = m_in(1,1)*m_in(2,2) - m_in(1,2)*m_in(2,1)
        dmax = max(abs(m_in(1,1)), abs(m_in(1,2)), abs(m_in(2,1)), abs(m_in(2,2)), 1.0d-30)
        if (abs(det) <= 1.0d-14 * dmax * dmax) then
            ! 退化模板：给零梯度，避免使用未初始化的 m_out
            m_out = 0.0d0
            call print_error("Singular matrix, zero gradient used")
        else
            m_out(1,1) = m_in(2,2)
            m_out(2,2) = m_in(1,1)
            m_out(1,2) = -m_in(2,1)
            m_out(2,1) = -m_in(1,2)
            m_out = m_out / det
        end if
    end subroutine
    
end module solver_math