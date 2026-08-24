module solver
  use metrics
  use euler_flux
  use residual
  use dissipation
  implicit none

contains

  !TIME-STEPS-----------------------------
  subroutine compute_dt(q, CFL, dt)
    real(8), intent(in)  :: q(NCI, NCJ, 4)
    real(8), intent(in)  :: CFL
    real(8), intent(out) :: dt(NCI, NCJ)
    real(8) :: rho, u, v, p, c
    real(8) :: lam_i(NCI, NCJ), lam_j(NCI, NCJ)
    real(8) :: lam_e, lam_w, lam_n, lam_s
    real(8) :: lam_sum
    integer :: i, j
    
    !EIGENVALUES
    do j = 1, NCJ
       do i = 1, NCI
          rho = q(i,j,1)
          u   = q(i,j,2) / rho
          v   = q(i,j,3) / rho
          p   = (gamma-1.0d0)*(q(i,j,4) - 0.5d0*rho*(u**2+v**2))
          c   = sqrt(gamma*p/rho)
          
          lam_i(i,j) = abs(u*fi_nx(i,j) + v*fi_ny(i,j)) + c
          
          lam_j(i,j) = abs(u*fj_nx(i,j) + v*fj_ny(i,j)) + c
       end do
    end do

    !AVG
    do j = 1, NCJ
       do i = 1, NCI
          
          if (i < NCI) then
             lam_e = 0.5d0*(lam_i(i,j) + lam_i(i+1,j))
          else
             lam_e = lam_i(i,j)
          end if
          
          if (i > 1) then
             lam_w = 0.5d0*(lam_i(i-1,j) + lam_i(i,j))
          else
             lam_w = lam_i(i,j)
          end if
          
          if (j < NCJ) then
             lam_n = 0.5d0*(lam_j(i,j) + lam_j(i,j+1))
          else
             lam_n = lam_j(i,j)
          end if

          if (j > 1) then
             lam_s = 0.5d0*(lam_j(i,j-1) + lam_j(i,j))
          else
             lam_s = lam_j(i,j)
          end if
          
          lam_sum = lam_e*fi_len(i,  j) &
               + lam_w*fi_len(i-1,j) &
               + lam_n*fj_len(i,j  ) &
               + lam_s*fj_len(i,j-1)
          
          dt(i,j) = CFL * 2.0d0*vol(i,j) / lam_sum
       end do
    end do

end subroutine compute_dt

  !RK4-SOLVER----------------------------------------------
  subroutine run_solver(q, M_inf, alpha, CFL, niter, iunit)
    real(8), intent(inout) :: q(NCI, NCJ, 4)
    real(8), intent(in)    :: M_inf, alpha, CFL
    integer, intent(in)    :: niter, iunit
    real(8) :: q0(NCI, NCJ, 4), q1(NCI, NCJ, 4)
    real(8) :: R(NCI, NCJ, 4)
    real(8) :: D(NCI, NCJ, 4)
    real(8) :: dt(NCI, NCJ)
    real(8) :: alpha_rk(4)
    real(8) :: res_norm, res_xmom, res_ymom, res_energy       
    integer :: iter, s, k

    alpha_rk = [0.25d0, 1.0d0/3.0d0, 0.5d0, 1.0d0]
    
    do iter = 1, niter
       q0 = q
       call compute_dt(q0, CFL, dt)
       q1 = q0

       call compute_dissipation(q1, D)
       
       do s = 1, 4
          
          call compute_residual(q1, R, M_inf, alpha)
          
          do k = 1, 4
             q1(:,:,k) = q0(:,:,k) - alpha_rk(s)*dt(:,:)*(R(:,:,k)+D(:,:,k))/vol(:,:)
          end do
       end do
       q = q1

       call compute_residual(q, R, M_inf, alpha)

       !CONVERGENCE-CHECK
       res_norm   = sqrt(sum((R(:,:,1)+D(:,:,1))**2) / (NCI*NCJ))
       res_xmom   = sqrt(sum((R(:,:,2)+D(:,:,2))**2) / (NCI*NCJ))
       res_ymom   = sqrt(sum((R(:,:,3)+D(:,:,3))**2) / (NCI*NCJ))
       res_energy = sqrt(sum((R(:,:,4)+D(:,:,4))**2) / (NCI*NCJ))
       
       if (mod(iter,100)==0) then
          print *, "Iter:", iter, " Res:", res_norm
          write(iunit,'(I8,4ES20.10)') iter, res_norm, res_xmom, res_ymom, res_energy

       end if
    end do
    
  end subroutine run_solver

end module solver
