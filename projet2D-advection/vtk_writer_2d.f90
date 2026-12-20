module vtk_writer_2d
  use parameters
  implicit none
contains
  subroutine write_vtk_2d(filename, nx, ny, dx, dy, x, y, phi)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: nx, ny
    real(wp), intent(in) :: dx, dy
    real(wp), intent(in) :: x(nx), y(ny)
    real(wp), intent(in) :: phi(nx, ny)
    integer :: unit_num, i, j, ii, jj

    open(newunit=unit_num, file=filename, status='replace', action='write')
    write(unit_num, '(A)') '<?xml version="1.0"?>'
    write(unit_num, '(A)') '<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian">'
    write(unit_num, '(A,I0,A,I0,A,ES16.8,A,ES16.8,A)') &
      '<ImageData WholeExtent="0 ', nx, ' 0 ', ny, ' 0 0" Origin="0 0 0" Spacing="', dx, ' ', dy, ' 1">'
    write(unit_num, '(A,I0,A,I0,A)') '<Piece Extent="0 ', nx, ' 0 ', ny, ' 0 0">'
    write(unit_num, '(A)') '<PointData Scalars="phi">'
    write(unit_num, '(A)') '<DataArray type="Float64" Name="phi" format="ascii">'
    
    do j = 0, ny
      do i = 0, nx
        ii = modulo(i, nx) + 1
        jj = modulo(j, ny) + 1
        write(unit_num, '(ES16.8)') phi(ii, jj)
      end do
    end do

    write(unit_num, '(A)') '</DataArray>'
    write(unit_num, '(A)') '</PointData>'
    write(unit_num, '(A)') '<CellData>'
    write(unit_num, '(A)') '</CellData>'
    write(unit_num, '(A)') '</Piece>'
    write(unit_num, '(A)') '</ImageData>'
    write(unit_num, '(A)') '</VTKFile>'
    close(unit_num)
  end subroutine write_vtk_2d
end module vtk_writer_2d