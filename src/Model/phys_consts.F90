module physical_constants
implicit none
   real, parameter :: pi            = 3.14159265358979323846

   real, parameter :: earth_radius  = 6371229.0
   real, parameter :: omega_earth   = 7.292116E-5
   real, parameter :: g             = 9.80665

   real, parameter :: R_dry         = 287.05
   real, parameter :: Cp            = 1005.0
   real, parameter :: kappa         = R_dry/Cp

   real, parameter :: P_zero        = 100000.0

   real, parameter :: gamma         = (1.0-kappa)/kappa

! repsilon, ratio of molecular weights of water and dry air
   real, parameter :: repsilon      = 0.62198
   real, parameter :: c_virtual     = 1.0/repsilon-1.0
   real, parameter :: Rv            = R_dry/repsilon

! Temperature at which sea water freezes
   real, parameter :: Tfs           = 271.35

! Temperature at which fresh water freezes and ice melts
   real, parameter :: Tm            = 273.15

   real, parameter :: rho_water     = 1000.0
   real, parameter :: rhosea        = 1026.0

! latent heat of condensation of water at 0degc
   real, parameter :: Lc            = 2.501E6

! latent heat of fusion of water at 0degc
   real, parameter :: Lf            = 0.334E6

end module physical_constants
