module parameters
  
   implicit none
   
   integer, parameter :: wp = selected_real_kind(15, 307)
   real(wp), parameter :: x_min = 0.0_wp, x_max = 1.0_wp
   real(wp), parameter :: y_min = 0.0_wp, y_max = 1.0_wp
   real(wp), parameter :: cx = 1.0_wp
   real(wp), parameter :: cy = 1.0_wp
   real(wp), parameter :: cfl = 0.4_wp
   real(wp), parameter :: t_final = 1.0_wp

end module parameters