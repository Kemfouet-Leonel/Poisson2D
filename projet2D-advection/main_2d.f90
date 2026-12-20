program main_2d
  use parameters
  use solver_2d
  use vtk_writer_2d
  implicit none

  integer, dimension(6) :: n_list = [20, 40, 80, 160, 500, 1000]
  integer :: idx, nx, ny, step, max_steps
  real(wp) :: dx, dy, dt, t
  real(wp), allocatable :: x(:), y(:), phi(:,:), phi_exact(:,:)
  real(wp) :: err_l1, err_l2, err_linf, diff
  integer :: csv_unit, i, j
  character(len=100) :: filename

  call execute_command_line("mkdir -p results output/vtk")

  open(newunit=csv_unit, file="results/convergence_2d.csv", status='replace', action='write')
  write(csv_unit, '(A)') "N,error_L1,error_L2,error_Linf"

  do idx = 1, size(n_list)
    nx = n_list(idx)
    ny = n_list(idx)

    call initialize_2d(nx, ny, dx, dy, x, y, phi, phi_exact)

    dt = cfl * min(dx / abs(cx), dy / abs(cy))
    max_steps = int(t_final / dt)
    t = 0.0_wp

    do step = 1, max_steps
      call step_upwind_2d(nx, ny, dx, dy, dt, phi)
      t = t + dt

      ! Export VTK pour l'animation sur la grille 80x80
      if (nx == 80) then
        write(filename, '(A,I4.4,A)') "output/vtk/solution_", step, ".vti"
        call write_vtk_2d(filename, nx, ny, dx, dy, x, y, phi)
      end if
    end do

    err_l1 = 0.0_wp
    err_l2 = 0.0_wp
    err_linf = 0.0_wp

    do j = 1, ny
      do i = 1, nx
        diff = abs(phi(i, j) - phi_exact(i, j))
        err_l1 = err_l1 + diff * dx * dy
        err_l2 = err_l2 + (diff**2) * dx * dy
        if (diff > err_linf) err_linf = diff
      end do
    end do
    err_l2 = sqrt(err_l2)

    write(*, '(A,I4,A,ES12.4,A,ES12.4,A,ES12.4)') "N = ", nx, " | L1 = ", err_l1, " | L2 = ", err_l2, " | Linf = ", err_linf
    write(csv_unit, '(I0, ",", ES16.8, ",", ES16.8, ",", ES16.8)') nx, err_l1, err_l2, err_linf

    deallocate(x, y, phi, phi_exact)
  end do

  close(csv_unit)
  print *, "Simulation 2D terminee avec succes !"
end program main_2d