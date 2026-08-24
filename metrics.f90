module metrics
  use grid_io
  implicit none

  integer :: NI, NJ     
  integer :: NCI, NCJ    
  real(8), allocatable :: xc(:,:), yc(:,:)
  real(8), allocatable :: vol(:,:)           
  real(8), allocatable :: fi_nx(:,:), fi_ny(:,:), fi_len(:,:) 
  real(8), allocatable :: fj_nx(:,:), fj_ny(:,:), fj_len(:,:) 

contains

  !AVG-SW-SW-NE-NW-CORNERS-AND-AREA-----------
  subroutine compute_centroids_and_areas(x, y)
    real(8), intent(in) :: x(:,:), y(:,:)
    integer :: i, j
    real(8) :: x1,y1, x2,y2, x3,y3, x4,y4

    NI  = size(x,1);  NJ  = size(x,2)
    NCI = NI - 1;     NCJ = NJ - 1

    allocate(xc(NCI,NCJ), yc(NCI,NCJ), vol(NCI,NCJ))

    do j = 1, NCJ
      do i = 1, NCI
        !FOUR-CORNERS
        x1=x(i,j);   y1=y(i,j)
        x2=x(i+1,j); y2=y(i+1,j)
        x3=x(i+1,j+1); y3=y(i+1,j+1)
        x4=x(i,j+1); y4=y(i,j+1)

        !CENTROID
        xc(i,j) = 0.25d0*(x1+x2+x3+x4)
        yc(i,j) = 0.25d0*(y1+y2+y3+y4)

        !AREA
        vol(i,j) = 0.5d0*abs( (x1-x3)*(y2-y4) - (x2-x4)*(y1-y3) )
      end do
    end do

  end subroutine compute_centroids_and_areas

  !COMPUTE-NORMAL-OF-FACE
  subroutine compute_face_normals(x, y)
    real(8), intent(in) :: x(:,:), y(:,:)
    integer :: i, j
    real(8) :: dx, dy, len, invlen

    allocate(fi_nx(0:NCI,NCJ), fi_ny(0:NCI,NCJ), fi_len(0:NCI,NCJ))
    allocate(fj_nx(NCI,0:NCJ), fj_ny(NCI,0:NCJ), fj_len(NCI,0:NCJ))

    !i-FACE
    do j = 1, NCJ
       do i = 0, NCI
          dx = x(i+1, j+1) - x(i+1, j)
          dy = y(i+1, j+1) - y(i+1, j)

          len = sqrt(dx*dx + dy*dy)
          if (len > 0d0) then
             invlen = 1d0 / len
          else
             invlen = 0d0
          end if

          fi_nx(i,j) =  dy * invlen
          fi_ny(i,j) = -dx * invlen
          fi_len(i,j) = len
       end do
    end do

    !j-FACE
    do j = 0, NCJ
       do i = 1, NCI
          dx = x(i, j+1) - x(i+1, j+1)
          dy = y(i, j+1) - y(i+1, j+1)
          
          len = sqrt(dx*dx + dy*dy)
          if (len > 0d0) then
             invlen = 1d0 / len
          else
             invlen = 0d0
          end if
          
          fj_nx(i,j) =  dy * invlen
          fj_ny(i,j) =  -dx * invlen
          fj_len(i,j) = len
       end do
    end do
    
  end subroutine compute_face_normals

end module metrics
