module residual
  use metrics
  use euler_flux
  implicit none

contains

  !COMPUTE-RESIDUAL------------------------------
  subroutine compute_residual(q, R, M_inf, alpha)
    real(8), intent(in)  :: q(NCI, NCJ, 4)
    real(8), intent(out) :: R(NCI, NCJ, 4)
    real(8), intent(in)  :: M_inf, alpha
    real(8) :: f_L(4), g_L(4), f_R(4), g_R(4)
    real(8) :: f_face(4), g_face(4), flux(4)
    real(8) :: nx, ny, len
    integer :: i, j, k
    real(8) :: rho_w, u_w, v_w, p_w 
    real(8) :: rho1, u1, v1, p1, c1, spd1
    real(8) :: c_inf, Riem1_inf, Riem2_1
    real(8) :: spd_in, c_in, M_in, p_in, rho_in, u_in, v_in, E_in
    real(8) :: q_in(4), f_in(4), g_in(4)
    real(8) :: rho_e, u_e, v_e, p_e, E_e
    real(8) :: q_out(4), f_out(4), g_out(4)
    real(8) :: p_inf, p0_inf

    p_inf = 1.0d0 / gamma

    R = 0.0d0

    !INTERIOR-i-FACES--------------------------
    do j = 1, NCJ
      do i = 1, NCI-1
        call compute_flux(q(i,  j,:), f_L, g_L)
        call compute_flux(q(i+1,j,:), f_R, g_R)
        
        !EXITS(i,j)-ENTERS(i+1,j)
       
        f_face = 0.5d0*(f_L + f_R)
        g_face = 0.5d0*(g_L + g_R)

        nx  = fi_nx(i,j)
        ny  = fi_ny(i,j)
        len = fi_len(i,j)

        do k = 1, 4
          flux(k) = (f_face(k)*nx + g_face(k)*ny) * len
        end do

        R(i,  j,:) = R(i,  j,:) + flux
        R(i+1,j,:) = R(i+1,j,:) - flux
      end do
    end do

    !INTERIOR-j-FACES--------------------------
    do j = 1, NCJ-1
      do i = 1, NCI
        call compute_flux(q(i,j,  :), f_L, g_L)
        call compute_flux(q(i,j+1,:), f_R, g_R)

        !EXITS(i,j)-ENTERS(i,j+1)
        
        f_face = 0.5d0*(f_L + f_R)
        g_face = 0.5d0*(g_L + g_R)

        nx  = fj_nx(i,j)
        ny  = fj_ny(i,j)
        len = fj_len(i,j)

        do k = 1, 4
          flux(k) = (f_face(k)*nx + g_face(k)*ny) * len
        end do

        R(i,j,:) = R(i,j,:) + flux
        R(i,j+1,  :) = R(i,j+1,  :) - flux
      end do
    end do

    !BOTTOM-WALL-BCs------------------------------------------------
    do i = 1, NCI
      rho_w = q(i,1,1)
      u_w   = q(i,1,2) / rho_w
      v_w   = q(i,1,3) / rho_w
      p_w   = (gamma-1.0d0)*(q(i,1,4) - 0.5d0*rho_w*(u_w**2+v_w**2))

      !NEGATE
      nx  = -fj_nx(i,0)
      ny  = -fj_ny(i,0)
      len = fj_len(i,0)

      !PRESSURE
      R(i,1,1) = R(i,1,1) + 0.0d0
      R(i,1,2) = R(i,1,2) + p_w * nx * len
      R(i,1,3) = R(i,1,3) + p_w * ny * len
      R(i,1,4) = R(i,1,4) + 0.0d0
    end do

    !TOP-WALL-BCs-----------------------------------------------------
    do i = 1, NCI
      rho_w = q(i,NCJ,1)
      u_w   = q(i,NCJ,2) / rho_w
      v_w   = q(i,NCJ,3) / rho_w
      p_w   = (gamma-1.0d0)*(q(i,NCJ,4) - 0.5d0*rho_w*(u_w**2+v_w**2))

      nx  = fj_nx(i,NCJ)   
      ny  = fj_ny(i,NCJ)
      len = fj_len(i,NCJ)

      R(i,NCJ,1) = R(i,NCJ,1) + 0.0d0
      R(i,NCJ,2) = R(i,NCJ,2) + p_w * nx * len
      R(i,NCJ,3) = R(i,NCJ,3) + p_w * ny * len
      R(i,NCJ,4) = R(i,NCJ,4) + 0.0d0
    end do

    !INLET-BCs--------------------------------------------------
    do j = 1, NCJ

      !FIRST-CELL
      rho1 = q(1,j,1)
      u1   = q(1,j,2) / rho1
      v1   = q(1,j,3) / rho1
      p1   = (gamma-1.0d0)*(q(1,j,4) - 0.5d0*rho1*(u1**2+v1**2))
      c1   = sqrt(gamma*p1/rho1)
      spd1   = sqrt(u1**2 + v1**2)

      !FRSTRM-RIEMANN
      c_inf   = 1.0d0
      Riem1_inf = M_inf + 2.0d0*c_inf/(gamma-1.0d0)

      !OUTGOING-REIMANN
      Riem2_1 = spd1 - 2.0d0*c1/(gamma-1.0d0)

      !STATE
      spd_in  = 0.5d0*(Riem1_inf + Riem2_1)
      c_in  = 0.25d0*(gamma-1.0d0)*(Riem1_inf - Riem2_1)
      M_in  = spd_in / c_in
      p0_inf = p_inf * (1.0d0 + 0.5d0*(gamma-1.0d0)*M_inf**2)**(gamma/(gamma-1.0d0))
      p_in   = p0_inf / (1.0d0 + 0.5d0*(gamma-1.0d0)*M_in**2)**(gamma/(gamma-1.0d0))
      rho_in = gamma * p_in / c_in**2
      u_in  = spd_in * cos(alpha)
      v_in  = spd_in * sin(alpha)
      E_in  = p_in/((gamma-1.0d0)*rho_in) + 0.5d0*(u_in**2+v_in**2)

      q_in(1) = rho_in
      q_in(2) = rho_in * u_in
      q_in(3) = rho_in * v_in
      q_in(4) = rho_in * E_in

      call compute_flux(q_in, f_in, g_in)

      !NEGATE
      nx  = -fi_nx(0,j)    
      ny  = -fi_ny(0,j)
      len =  fi_len(0,j)

      do k = 1, 4
        R(1,j,k) = R(1,j,k) + (f_in(k)*nx + g_in(k)*ny)*len
      end do
    end do

    !OUTLET-BCs------------------------------
    do j = 1, NCJ
       
       !ZERO-GRAD
       q_out(1) = 2*q(NCI,j,1) - q(NCI-1,j,1)   
       q_out(2) = 2*q(NCI,j,2) - q(NCI-1,j,2)   
       q_out(3) = 2*q(NCI,j,3) - q(NCI-1,j,3)   

       !ENERGY
       rho_e = q_out(1)
       u_e   = q_out(2)/rho_e
       v_e   = q_out(3)/rho_e
       p_e   = p_inf
       q_out(4) = rho_e*(p_e/((gamma-1)*rho_e) + 0.5*(u_e**2+v_e**2))

      call compute_flux(q_out, f_out, g_out)

      nx  = fi_nx(NCI,j)
      ny  = fi_ny(NCI,j)
      len = fi_len(NCI,j)

      do k = 1, 4
        R(NCI,j,k) = R(NCI,j,k) + (f_out(k)*nx + g_out(k)*ny)*len
      end do
    end do
   
  end subroutine compute_residual

end module residual
