module euler_flux
  implicit none
  real(8), parameter :: gamma = 1.4d0

contains

  !COMPUTE-F-G-VECTORS-AND-STATE-VECTOR
  subroutine compute_flux(q, f, g)
    real(8), intent(in)  :: q(4)
    real(8), intent(out) :: f(4), g(4)
    real(8) :: rho, u, v, E, p, rhoH

    rho  = q(1)
    u    = q(2) / rho
    v    = q(3) / rho
    E    = q(4) / rho
    p    = (gamma - 1.0d0) * (q(4) - 0.5d0*rho*(u*u + v*v))
    rhoH = q(4) + p

    f(1) = rho*u
    f(2) = rho*u*u + p
    f(3) = rho*u*v
    f(4) = rhoH*u

    g(1) = rho*v
    g(2) = rho*u*v
    g(3) = rho*v*v + p
    g(4) = rhoH*v

  end subroutine compute_flux

end module euler_flux
