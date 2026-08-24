program euler
  use grid_io
  use metrics
  use euler_flux
  use init
  use residual
  use solver
  implicit none

  !VARS----------------------------------------------------------------
  real(8), allocatable :: x(:,:), y(:,:)
  real(8), allocatable :: q(:,:,:), R(:,:,:)
  integer :: imax, jmax, igrid, imach
  real(8) :: M_inf, alpha, Fx, Fy
  real(8) :: rho_w, u_w, v_w, p_w, nx_w, ny_w, len_w
  integer :: ibump, iunit, i, j
  real(8) :: rho_out, u_out, v_out, p_out, mach_out
  character(len=50) :: gridfile, solfile, resfile, tag
  real(8) :: M_list(3)              !EDIT-FOR-NUM-OF-MACHS
  character(len=3) :: M_tags(3)     !EDIT-FOR-NUM-OF-MACHS
  character(len=10) :: grid_tags(3) !EDIT-FOR-NUM-OF-GRIDS
  character(len=50) :: gridfiles(3) !EDIT-FOR-NUM-OF-GRIDS

  !CASES---------------------------------------------------------------
  
  M_list    = [0.3d0, 0.5d0, 0.7d0]                                     !EDIT-FOR-WANTED-MACHS
  M_tags    = ['M03', 'M05', 'M07']                                     !EDIT-FOR-WANTED-MACHS
  grid_tags = ['coarse    ', 'medium    ', 'fine      ']                !EDIT-FOR-WANTED-GRIDS
  gridfiles = ['grid_coarse.dat', 'grid_medium.dat', 'grid_fine.dat  '] !EDIT-FOR-WANTED-GRIDS

  alpha = 0.0d0

  !READ-IN-GRIDS-------------------------------------------------------
  do igrid = 1, 3                                                       !EDIT-FOR-NUM-OF-GRIDS
    call read_grid(trim(gridfiles(igrid)), x, y, imax, jmax)
    call compute_centroids_and_areas(x, y)
    call compute_face_normals(x, y)
    allocate(q(NCI,NCJ,4), R(NCI,NCJ,4))
    
    !MACH-NUMBERS
    do imach = 1, 3                                                     !EDIT-FOR-NUM-OF-MACHS
      M_inf = M_list(imach)
      tag   = trim(M_tags(imach))//'_'//trim(adjustl(grid_tags(igrid)))

      call initialize(q, M_inf, alpha)                                  !(q, MACH, AOA)

      !OPEN-RES-FILE
      resfile = 'residuals_'//trim(tag)//'.dat'
      open(unit=30, file=trim(resfile), status='replace', action='write')
      write(30,'(A)') '# iter  residual  dQ'

      !SOLVE-GRID
      call run_solver(q, M_inf, alpha, 1.0d0, 100000, iunit=30)         !(q, MACH, AOA, CFL, ITERS, FILE)
      close(30)

      !WRITE-MACH-SOL
      solfile = 'solution_'//trim(tag)//'.dat'
      open(unit=20, file=trim(solfile), status='replace', action='write')
      write(20,'(A)') 'VARIABLES = "X" "Y" "Mach"'
      write(20,'(A,I6,A,I6,A)') 'ZONE I=', NCI, ', J=', NCJ, ', F=POINT'
      do j = 1, NCJ
        do i = 1, NCI
          rho_out  = q(i,j,1)
          u_out    = q(i,j,2)/rho_out
          v_out    = q(i,j,3)/rho_out
          p_out    = (gamma-1.0d0)*(q(i,j,4)-0.5d0*rho_out*(u_out**2+v_out**2))
          mach_out = sqrt(u_out**2+v_out**2)/sqrt(gamma*p_out/rho_out)
          write(20,'(3ES20.10)') xc(i,j), yc(i,j), mach_out
        end do
      end do
      close(20)

      !COMPUTE-FORCES-ON-LOWER-BUMP
      Fx = 0.0d0; Fy = 0.0d0
      do ibump = 1, NCI
        if (xc(ibump,1) >= 2.0d0 .and. xc(ibump,1) <= 3.0d0) then
          rho_w = q(ibump,1,1)
          u_w   = q(ibump,1,2)/rho_w
          v_w   = q(ibump,1,3)/rho_w
          p_w   = (gamma-1.0d0)*(q(ibump,1,4)-0.5d0*rho_w*(u_w**2+v_w**2))
          nx_w  = -fj_nx(ibump,0)
          ny_w  = -fj_ny(ibump,0)
          len_w =  fj_len(ibump,0)
          Fx = Fx - p_w*nx_w*len_w
          Fy = Fy - p_w*ny_w*len_w
        end if
      end do
      print *, trim(tag)//' Fx=', Fx, ' Fy=', Fy

    end do

    deallocate(q, R, xc, yc, vol)
    deallocate(fi_nx, fi_ny, fi_len, fj_nx, fj_ny, fj_len)

  end do

end program euler
