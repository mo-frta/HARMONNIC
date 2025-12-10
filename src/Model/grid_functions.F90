module grid_options
   use module_control, only: STRETCH_GRID_OPTION, VERT_LEV_FILE
   integer, parameter :: read_grid_file    = 0
   integer, parameter :: uniform_grid      = 1
   integer, parameter :: exponential_grid  = 2
   integer, parameter :: quadratic_grid    = 3
   integer, parameter :: quad_linear_grid  = 4
   integer, parameter :: exp_quad_grid     = 5
   integer, parameter :: exp_quad_lin_grid = 6
   integer, parameter :: logarithmic_grid  = 7
   integer, parameter :: log_linear_grid   = 8

   integer, parameter :: grid_to_use       = STRETCH_GRID_OPTION
   real,    parameter :: sig_strect_fact   = 2.0
   real,    parameter :: eta_mid           = 0.5
   real,    parameter :: sigma_mid         = 0.5

contains

   subroutine stretch_grid(eta, sigma, N)
   use params,            only : N_levels, sigma_top
   implicit none
   integer,       intent(in)  :: N
   real,          intent(in)  :: eta(N)
   real,          intent(out) :: sigma(N)
   real                       :: a, b, c, s
   integer                    :: k, k_lev

   select case(grid_to_use)
      case(uniform_grid)
         sigma = 1.0 - (1.0 - sigma_top)*eta
      case(exponential_grid)
         a     = 1.0/( exp(sig_strect_fact) - 1.0 )
         sigma = a*( exp(sig_strect_fact*eta) - 1.0)
         sigma = 1.0 - sigma*(1.0 - sigma_top)
      case(logarithmic_grid)
         a     = log(sigma_top)
         sigma = exp(A*eta)
      case(log_linear_grid)
         a     = log(sigma_top)
         b     = 1.0 - sigma_top
         c     = 0.5
         do k = 1, N
            s        = 0.5*( 1.0 - tanh( 4.0*(c - eta(k)) ) )
            sigma(k) = s*exp(a*eta(k)) + (1.0-s)*(1.0 - b*eta(k))
            enddo
      case(quadratic_grid)
         b     = ( sigma_mid - eta_mid )/( 1.0 - sigma_mid )
         a     = 1.0/( 1.0 + b )
         sigma = a*eta*( eta + b )
         sigma = (1.0 - sigma)*(1.0 - sigma_top)
      case (quad_linear_grid)

! Needs fixing !
         a  = 1.0/(2.0 - 2.0*eta_mid + eta_mid**2)
         c  = a*eta_mid*( 2.0 - eta_mid )
         do k = 1, N
            if( eta(k) <= eta_mid ) then
                  sigma(k) = a*eta(k)**2
               else
                  sigma(k) = 2.0*a*eta(k) - c
               endif
            enddo
         sigma = (1.0 - sigma)*(1.0 - sigma_top)

      case(read_grid_file)
         open(10, file=VERT_LEV_FILE, form="formatted", status="old")
         read(10,*) k_lev
         if( k_lev /= N_levels+1 ) then
            print*,"Wrong number of levels in ", VERT_LEV_FILE
            print*,"  In file  ", k_lev
            print*," expecting ", N_levels+1
            stop
            endif
         read(10,*) a
         if( N == N_levels+1 ) sigma(1) = a
         do k = 1, N_levels
            read(10,*) a, b
            if( N == N_levels+1 ) then
                  sigma(k+1) = a
               else
                  sigma(k) = b
               endif
            enddo
         close(10)
      case default
         print*,"Unknown grid option"
         stop
      end select
      
   end subroutine stretch_grid
end module grid_options
