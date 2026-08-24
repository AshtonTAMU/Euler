module dissipation
  use metrics
  use euler_flux
  implicit none

  real(8), parameter :: nu2 = 0.02d0   !-2nd-ORDER
  real(8), parameter :: nu4 = 0.04d0   !-4th-ORDER

contains

  !COMPUTE-DISS---(xi,eta)----------------
  subroutine compute_dissipation(q, D)
    real(8), intent(in)  :: q(NCI, NCJ, 4)
    real(8), intent(out) :: D(NCI, NCJ, 4)
    real(8) :: p(NCI, NCJ)
    real(8) :: s2i(NCI, NCJ)  
    real(8) :: s2j(NCI, NCJ) 
    real(8) :: s2i_face, s2j_face  
    real(8) :: s4i_face, s4j_face  
    real(8) :: lam_i(NCI, NCJ)  
    real(8) :: lam_j(NCI, NCJ)  
    real(8) :: lam_face
    real(8) :: d2q(4), d3q(4)
    real(8) :: dflux(4)
    real(8) :: rho, u, v, pp, c, un
    integer :: i, j, k

    !EIGENVAUES
    do j = 1, NCJ
      do i = 1, NCI
        rho = q(i,j,1)
        u   = q(i,j,2) / rho
        v   = q(i,j,3) / rho
        pp  = (gamma-1.0d0)*(q(i,j,4) - 0.5d0*rho*(u**2+v**2))
        c   = sqrt(gamma*pp/rho)
        p(i,j) = pp

        !EAST-FACE
        un = u*fi_nx(i,j) + v*fi_ny(i,j)
        lam_i(i,j) = abs(un) + c

        !NORTH-FACE
        un = u*fj_nx(i,j) + v*fj_ny(i,j)
        lam_j(i,j) = abs(un) + c
      end do
    end do

    !PRESSURE-SENSOR-SWITCH
    do j = 1, NCJ
       do i = 1, NCI         
          !xi
          if (i == 1) then             
             s2i(i,j) = nu2 * abs(p(2,j) - p(1,j)) &
                  / (p(2,j) + p(1,j) + epsilon(1.0d0))             
          else if (i == NCI) then
             s2i(i,j) = nu2 * abs(p(NCI,j) - p(NCI-1,j)) &
                  / (p(NCI,j) + p(NCI-1,j) + epsilon(1.0d0))             
          else
             s2i(i,j) = nu2 * abs(p(i+1,j) - 2.0d0*p(i,j) + p(i-1,j)) &
                  / (p(i+1,j) + 2.0d0*p(i,j) + p(i-1,j))
          end if
          !eta
          if (j == 1) then
             s2j(i,j) = nu2 * abs(p(i,2) - p(i,1)) &
                  / (p(i,2) + p(i,1) + epsilon(1.0d0))
          else if (j == NCJ) then
             s2j(i,NCJ) = nu2 * abs(p(i,NCJ) - p(i,NCJ-1)) &
                  / (p(i,NCJ) + p(i,NCJ-1) + epsilon(1.0d0))             
          else
             s2j(i,j) = nu2 * abs(p(i,j+1) - 2.0d0*p(i,j) + p(i,j-1)) &
                  / (p(i,j+1) + 2.0d0*p(i,j) + p(i,j-1))
          end if
       end do
    end do

    D = 0.0d0

    !xi-DISS
    do j = 1, NCJ
      do i = 1, NCI-1
        !FACE-SWITCH
        s2i_face = 0.5d0*(s2i(i,j) + s2i(i+1,j))
        s4i_face = max(0.0d0, nu4 - s2i_face)
        !AVG
        lam_face = 0.5d0*(lam_i(i,j) + lam_i(i+1,j))
        !2nd-DIFF
        do k = 1, 4
          d2q(k) = q(i+1,j,k) - q(i,j,k)
        end do

        !4th-DIFF
        do k = 1, 4
          if (i == 1) then
             !GHOST
             d3q(k) = (q(i+2,j,k) - 2.0d0*q(i+1,j,k) + q(i,j,k)) &
                  - (q(i+1,j,k) - 2.0d0*q(i,j,k)   + q(i,j,k))
          else if (i == NCI-1) then
             d3q(k) = (q(i+1,j,k)   - 2.0d0*q(i+1,j,k) + q(i,j,k)) &
                  - (q(i+1,j,k)   - 2.0d0*q(i,  j,k) + q(i-1,j,k))             
          else
             d3q(k) = (q(i+2,j,k) - 2.0d0*q(i+1,j,k) + q(i,  j,k)) &
                  - (q(i+1,j,k) - 2.0d0*q(i,  j,k) + q(i-1,j,k))
          end if
        end do

        !DISS-FLUX
        do k = 1, 4
          dflux(k) = lam_face * fi_len(i,j) * &
                     (s2i_face*d2q(k) - s4i_face*d3q(k))
        end do

        !NEIGHBOR
        D(i,  j,:) = D(i,  j,:) - dflux
        D(i+1,j,:) = D(i+1,j,:) + dflux
      end do
    end do

    !eta-DISS
    do j = 1, NCJ-1
      do i = 1, NCI

        !SWITCH
        s2j_face = 0.5d0*(s2j(i,j) + s2j(i,j+1))
        s4j_face = max(0.0d0, nu4 - s2j_face)

        lam_face = 0.5d0*(lam_j(i,j) + lam_j(i,j+1))

        !2nd-DIFF
        do k = 1, 4
          d2q(k) = q(i,j+1,k) - q(i,j,k)
        end do

        !4th-DIFF
        do k = 1, 4
          if (j == 1) then
            d3q(k) = (q(i,j+2,k) - 2.0d0*q(i,j+1,k) + q(i,j,  k)) &
                   - (q(i,j+1,k) - 2.0d0*q(i,j,  k) + q(i,j,  k))
          else if (j == NCJ-1) then
            d3q(k) = (q(i,j+1,k) - 2.0d0*q(i,j+1,k) + q(i,j,  k)) &
                   - (q(i,j+1,k) - 2.0d0*q(i,j,  k) + q(i,j-1,k))
          else
            d3q(k) = (q(i,j+2,k) - 2.0d0*q(i,j+1,k) + q(i,j,  k)) &
                   - (q(i,j+1,k) - 2.0d0*q(i,j,  k) + q(i,j-1,k))
          end if
        end do

        do k = 1, 4
          dflux(k) = lam_face * fj_len(i,j) * &
                     (s2j_face*d2q(k) - s4j_face*d3q(k))
        end do

        D(i,j,  :) = D(i,j,  :) - dflux
        D(i,j+1,:) = D(i,j+1,:) + dflux
      end do
    end do

  end subroutine compute_dissipation

end module dissipation
