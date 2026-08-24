module init
  use metrics
  use euler_flux
  implicit none

contains

  !CREATES-STARTING-POINT-----------------
  subroutine initialize(q, M_inf, alpha)
    real(8), intent(out) :: q(NCI, NCJ, 4)
    real(8), intent(in)  :: M_inf, alpha
    real(8) :: rho, u, v, p, E
    integer :: i, j

    !FRSTRM
    rho = 1.0d0
    u   = M_inf * cos(alpha)
    v   = M_inf * sin(alpha)
    p   = 1.0d0 / gamma
    E   = p / ((gamma - 1.0d0)*rho) + 0.5d0*(u*u + v*v)

    !FILL
    do j = 1, NCJ
      do i = 1, NCI
        q(i,j,1) = rho
        q(i,j,2) = rho*u
        q(i,j,3) = rho*v
        q(i,j,4) = rho*E
      end do
    end do

  end subroutine initialize

end module init
