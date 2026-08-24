module grid_io
  implicit none
contains

  subroutine read_grid(filename, x, y, imax, jmax)
    implicit none
    character(len=*), intent(in) :: filename
    integer, intent(out) :: imax, jmax
    real(8), allocatable, intent(out) :: x(:,:), y(:,:)
    integer :: i, j, n, iunit, ios
    character(len=256) :: line
    real(8), allocatable :: xtmp(:), ytmp(:)

    !OPEN-FILE
    iunit = 10
    open(unit=iunit, file=filename, status='old', action='read')

    !PARSE
    do
      read(iunit,'(A)', iostat=ios) line
      if (ios /= 0) stop "ERROR: zone header not found"

      if (index(line,'I=') /= 0 .and. index(line,'J=') /= 0) exit
    end do

    call parse_ij(line, imax, jmax)

    n = imax * jmax

    allocate(xtmp(n), ytmp(n))

    !FORMAT
    do i = 1, n
      read(iunit, *, iostat=ios) xtmp(i), ytmp(i)
      if (ios /= 0) then
        print *, "ERROR: file ended early at point ", i
        stop
      end if
    end do

    close(iunit)

    !CREATE-2D
    allocate(x(imax, jmax), y(imax, jmax))

    do j = 1, jmax
      do i = 1, imax
        x(i,j) = xtmp((j-1)*imax + i)
        y(i,j) = ytmp((j-1)*imax + i)
      end do
    end do

  end subroutine read_grid

  !EXTRACT
  subroutine parse_ij(line, imax, jmax)
    implicit none
    character(len=*), intent(in) :: line
    integer, intent(out) :: imax, jmax

    integer :: pI, pJ

    pI = index(line,'I=')
    pJ = index(line,'J=')

    read(line(pI+2:), *) imax
    read(line(pJ+2:), *) jmax

  end subroutine parse_ij

end module grid_io
