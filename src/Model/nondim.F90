module non_dim_scalings
use physical_constants, only: R_dry, Earth_radius, Omega_Earth

   real, parameter :: rad_scale  = 1.0/Earth_radius

   real, parameter :: Temp_scale = 288.0
   real, parameter :: P_scale    = R_dry*Temp_scale
   real, parameter :: Vel_scale  = sqrt(P_scale)
   real, parameter :: Time_scale = Earth_Radius/Vel_scale

   real, parameter :: Rossby     = 2.0*Time_scale*Omega_Earth

   real, parameter :: tr_scale   = 1.0

end module non_dim_scalings
