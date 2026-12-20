module solver_2d
  use parameters
  implicit none
contains

  subroutine initialize_2d(nx, ny, dx, dy, x, y, phi, phi_exact)
    integer, intent(in) :: nx, ny
    real(wp), intent(out) :: dx, dy
    real(wp), allocatable, intent(out) :: x(:), y(:)
    real(wp), allocatable, intent(out) :: phi(:,:), phi_exact(:,:)
    integer :: i, j
    real(wp) :: xc, yc, r

    dx = (x_max - x_min) / real(nx, wp)
    dy = (y_max - y_min) / real(ny, wp)

    allocate(x(nx), y(ny))
    allocate(phi(nx, ny), phi_exact(nx, ny))

    do i = 1, nx
      x(i) = x_min + (real(i, wp) - 0.5_wp) * dx
    end do
    do j = 1, ny
      y(j) = y_min + (real(j, wp) - 0.5_wp) * dy
    end do

    ! Condition initiale : Cloche gaussienne lisse centrée en (0.5, 0.5)
    xc = 0.5_wp
    yc = 0.5_wp
    do j = 1, ny
      do i = 1, nx
        r = sqrt((x(i) - xc)**2 + (y(j) - yc)**2)
        phi(i, j) = exp(-50.0_wp * r**2)
        phi_exact(i, j) = phi(i, j)
      end do
    end do
  end subroutine initialize_2d

  !-----------------------------------------------------------------------------
  ! Sélecteur principal de schéma numérique
  !-----------------------------------------------------------------------------
  subroutine step_2d(scheme, nx, ny, dx, dy, dt, phi)
    character(len=*), intent(in) :: scheme
    integer, intent(in) :: nx, ny
    real(wp), intent(in) :: dx, dy, dt
    real(wp), intent(inout) :: phi(nx, ny)

    select case (trim(adjustl(scheme)))
    case ("upwind")
      call step_upwind_2d(nx, ny, dx, dy, dt, phi)
    case ("lax-friedrichs")
      call step_lax_friedrichs_2d(nx, ny, dx, dy, dt, phi)
    case ("lax-wendroff")
      call step_lax_wendroff_2d(nx, ny, dx, dy, dt, phi)
    case default
      print *, "Erreur : schema inconnu -> ", trim(scheme)
      stop 1
    end select
  end subroutine step_2d

  !-----------------------------------------------------------------------------
  ! 1. Schéma Upwind 2D (Ordre 1)
  !-----------------------------------------------------------------------------
  subroutine step_upwind_2d(nx, ny, dx, dy, dt, phi)
    integer, intent(in) :: nx, ny
    real(wp), intent(in) :: dx, dy, dt
    real(wp), intent(inout) :: phi(nx, ny)
    real(wp), allocatable :: phi_new(:,:), F(:,:), G(:,:)
    integer :: i, j, ip1, jp1, im1, jm1

    allocate(phi_new(nx, ny), F(nx, ny), G(nx, ny))

    ! Calcul des flux aux interfaces droites (i+1/2, j) et hautes (i, j+1/2)
    do j = 1, ny
      do i = 1, nx
        ip1 = merge(1, i + 1, i == nx)
        jp1 = merge(1, j + 1, j == ny)

        if (cx >= 0.0_wp) then
          F(i, j) = cx * phi(i, j)
        else
          F(i, j) = cx * phi(ip1, j)
        end if

        if (cy >= 0.0_wp) then
          G(i, j) = cy * phi(i, j)
        else
          G(i, j) = cy * phi(i, jp1)
        end if
      end do
    end do

    ! Bilan conservatif des flux
    do j = 1, ny
      do i = 1, nx
        im1 = merge(nx, i - 1, i == 1)
        jm1 = merge(ny, j - 1, j == 1)
        phi_new(i, j) = phi(i, j) - (dt / dx) * (F(i, j) - F(im1, j)) &
                                  - (dt / dy) * (G(i, j) - G(i, jm1))
      end do
    end do

    phi = phi_new
    deallocate(phi_new, F, G)
  end subroutine step_upwind_2d

  !-----------------------------------------------------------------------------
  ! 2. Schéma Lax-Friedrichs 2D (Ordre 1, fortement diffusif)
  !-----------------------------------------------------------------------------
  subroutine step_lax_friedrichs_2d(nx, ny, dx, dy, dt, phi)
    integer, intent(in) :: nx, ny
    real(wp), intent(in) :: dx, dy, dt
    real(wp), intent(inout) :: phi(nx, ny)
    real(wp), allocatable :: phi_new(:,:), F(:,:), G(:,:)
    integer :: i, j, ip1, jp1, im1, jm1

    allocate(phi_new(nx, ny), F(nx, ny), G(nx, ny))

    do j = 1, ny
      do i = 1, nx
        ip1 = merge(1, i + 1, i == nx)
        jp1 = merge(1, j + 1, j == ny)

        ! Flux centré + viscosité numérique (diffusion artificielle)
        F(i, j) = 0.5_wp * cx * (phi(i, j) + phi(ip1, j)) &
                  - (dx / (4.0_wp * dt)) * (phi(ip1, j) - phi(i, j))

        G(i, j) = 0.5_wp * cy * (phi(i, j) + phi(i, jp1)) &
                  - (dy / (4.0_wp * dt)) * (phi(i, jp1) - phi(i, j))
      end do
    end do

    do j = 1, ny
      do i = 1, nx
        im1 = merge(nx, i - 1, i == 1)
        jm1 = merge(ny, j - 1, j == 1)
        phi_new(i, j) = phi(i, j) - (dt / dx) * (F(i, j) - F(im1, j)) &
                                  - (dt / dy) * (G(i, j) - G(i, jm1))
      end do
    end do

    phi = phi_new
    deallocate(phi_new, F, G)
  end subroutine step_lax_friedrichs_2d

  !-----------------------------------------------------------------------------
  ! 3. Schéma Lax-Wendroff 2D (Ordre 2, incluant les termes croisés)
  !-----------------------------------------------------------------------------
  subroutine step_lax_wendroff_2d(nx, ny, dx, dy, dt, phi)
    integer, intent(in) :: nx, ny
    real(wp), intent(in) :: dx, dy, dt
    real(wp), intent(inout) :: phi(nx, ny)
    real(wp), allocatable :: phi_new(:,:), F(:,:), G(:,:)
    integer :: i, j, ip1, jp1, im1, jm1
    real(wp) :: dphi_dy_interface, dphi_dx_interface

    allocate(phi_new(nx, ny), F(nx, ny), G(nx, ny))

    do j = 1, ny
      do i = 1, nx
        ip1 = merge(1, i + 1, i == nx)
        jp1 = merge(1, j + 1, j == ny)
        im1 = merge(nx, i - 1, i == 1)
        jm1 = merge(ny, j - 1, j == 1)

        ! Approximation de la dérivée transverse à l'interface (i+1/2, j)
        dphi_dy_interface = 0.25_wp * ((phi(i, jp1) - phi(i, jm1)) + (phi(ip1, jp1) - phi(ip1, jm1))) / dy

        ! Flux Lax-Wendroff en X (terme centré + antidiffusion + terme croisé)
        F(i, j) = 0.5_wp * cx * (phi(i, j) + phi(ip1, j)) &
                  - 0.5_wp * (cx**2 * dt / dx) * (phi(ip1, j) - phi(i, j)) &
                  - 0.5_wp * cx * cy * dt * dphi_dy_interface

        ! Approximation de la dérivée transverse à l'interface (i, j+1/2)
        dphi_dx_interface = 0.25_wp * ((phi(ip1, j) - phi(im1, j)) + (phi(ip1, jp1) - phi(im1, jp1))) / dx

        ! Flux Lax-Wendroff en Y
        G(i, j) = 0.5_wp * cy * (phi(i, j) + phi(i, jp1)) &
                  - 0.5_wp * (cy**2 * dt / dy) * (phi(i, jp1) - phi(i, j)) &
                  - 0.5_wp * cx * cy * dt * dphi_dx_interface
      end do
    end do

    do j = 1, ny
      do i = 1, nx
        im1 = merge(nx, i - 1, i == 1)
        jm1 = merge(ny, j - 1, j == 1)
        phi_new(i, j) = phi(i, j) - (dt / dx) * (F(i, j) - F(im1, j)) &
                                  - (dt / dy) * (G(i, j) - G(i, jm1))
      end do
    end do

    phi = phi_new
    deallocate(phi_new, F, G)
  end subroutine step_lax_wendroff_2d

end module solver_2d