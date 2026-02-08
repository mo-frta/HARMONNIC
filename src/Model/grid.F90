module grid
   use non_dim_scalings, only: rad_scale, P_scale
   use idealised, only : rotation_angle, restart_dump
   use params
   use physical_constants,  only: g, pi, earth_radius
   use swap_halos
   use module_array_def, only: XDIMS, YDIMS, ZDIMS
   use module_control, only: OROG_FILE

   real,    parameter              :: dlambda = 2.0*pi/N_lambda
   real,    parameter              :: dphi    = pi/N_phi
   real,    parameter              :: deta    = 1.0/N_levels

   real,    allocatable, dimension(:)       :: lambda
   real,    allocatable, dimension(:)       :: phi
   real,    allocatable, dimension(:)       :: phi_v
   real,    allocatable, dimension(:)       :: eta_levs, sigma_levs
   real,    allocatable, dimension(:)       :: w_eta_levs, w_sigma_levs
   real,    allocatable, dimension(:)       :: h3_p
   real,    allocatable, dimension(:)       :: h3_w, mh3_w

   real,    allocatable, dimension(:)       :: cos_phi, sin_phi, sec_phi
   real,    allocatable, dimension(:)       :: cos2_phi, sec2_phi
   real,    allocatable, dimension(:)       :: sin_lambda, cos_lambda
   real,    allocatable, dimension(:)       :: cos_phi_v
   real,    allocatable, dimension(:)       :: r_h1
   real                            :: r_h2
   real,    allocatable, dimension(:,:)     :: f_cor

   real,    dimension(i_start:i_end, j_start:j_end)       :: z_surf, phi_s

   real,    dimension(i_start:i_end, j_start:j_end, N_levels)   :: r_p_levs
   real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels) :: r_w_levs

contains

   subroutine set_grid()
   implicit none
   integer                   :: i, j, k
   real                      :: zt, a
   real                      :: Salf, Calf, alf

   ! Allocate grid arrays
   allocate(lambda(N_lambda))
   allocate(phi(N_phi))
   allocate(phi_v(0:N_phi))
   allocate(eta_levs(N_levels))
   allocate(sigma_levs(N_levels))
   allocate(w_eta_levs(0:N_levels))
   allocate(w_sigma_levs(0:N_levels))
   allocate(h3_p(N_levels))
   allocate(h3_w(0:N_levels))
   allocate(mh3_w(0:N_levels))
   allocate(cos_phi(N_phi))
   allocate(sin_phi(N_phi))
   allocate(sec_phi(N_phi))
   allocate(cos2_phi(N_phi))
   allocate(sec2_phi(N_phi))
   allocate(sin_lambda(N_lambda))
   allocate(cos_lambda(N_lambda))
   allocate(cos_phi_v(0:N_phi))
   allocate(r_h1(N_phi))
   allocate(f_cor(N_lambda,N_phi))

   a    = Earth_radius * rad_scale

   alf  = rotation_angle*pi/180.0
   Calf = cos(alf)
   Salf = sin(alf)

   do i = 1, N_lambda
      lambda(i)     = (i-1)*dlambda

      cos_lambda(i) = cos(lambda(i))
      sin_lambda(i) = sin(lambda(i))
      enddo

   do j = 1, N_phi
      phi(j) = (j-0.5)*dphi - pi/2.0

      cos_phi(j)  = cos(phi(j))
      sin_phi(j)  = sin(phi(j))
      sec_phi(j)  = 1.0/cos_phi(j)

      r_h1(j)     = 1.0/(a * cos_phi(j))

      cos2_phi(j) = cos_phi(j)**2
      sec2_phi(j) = sec_phi(j)**2
      enddo
   r_h2 = 1.0/a

! These are used when calculating div(u)

   do j = 0, N_phi
      phi_v(j)     = j*dphi - pi/2.0
      cos_phi_v(j) = cos(phi_v(j))
      enddo
   cos_phi_v(0)     = 0.0
   cos_phi_v(N_phi) = 0.0

   do j = 1, N_phi
      do i = 1, N_lambda
         f_cor(i,j) = Rossby*(Calf*sin_phi(j) -                                &
                              Salf*sin_lambda(i)*cos_phi(j))
         enddo
      enddo

   call make_vert_levels()

   end subroutine set_grid


   subroutine make_vert_levels()
   use grid_options
   implicit none
   real                        :: zt_p, zt_w
   integer                     :: i, j, k

   w_eta_levs(0) = 0.0
   do k = 1, N_levels
      eta_levs(k)   = (k-0.5)*deta
      w_eta_levs(k) = k*deta
      enddo

! If we're reading the restart dump then the sigma levels
! have already been read in

   if( initial_opt /= restart_dump ) then
      if( grid_to_use == read_grid_file ) then
            open (10, file="vert_levs.dat", status="old", form="formatted")
            read(10,*) k
            if( k /= N_levels ) then
               print*,"Wrong number of levels in file"
               stop
               endif
            read(10,*) w_sigma_levs(0)
            do k = 1, N_levels
               read(10,*) w_sigma_levs(k), sigma_levs(k)
               enddo
            close(10)
         else
            call stretch_grid(eta_levs, sigma_levs, N_levels)
            call stretch_grid(w_eta_levs, w_sigma_levs, N_levels+1)
         endif
      call add_orography()
      endif

! -sign to account for change from sigma to eta.

   do k = 1, N_levels
      h3_p(k) = -(w_sigma_levs(k) - w_sigma_levs(k-1))/deta
      enddo

! For surface and lid metrics use 2nd order backward differences
! otherwise simply use centred ones for the gradients of the grid
! Note the -sign is because we've reorientated the grid to be increasing
! going up rather than decreasing.

   h3_w(0)  =-0.5*(4.0*w_sigma_levs(1) - w_sigma_levs(2)                       &
                   - 3.0*w_sigma_levs(0) )/deta
   mh3_w(0) = h3_w(0)/w_sigma_levs(0)
   print*,'GRID_DEBUG: h3_w(0)=',h3_w(0),' mh3_w(0)=',mh3_w(0),' w_sigma(0)=',w_sigma_levs(0)

   do k = 1, N_levels-1
      h3_w(k)  = -(sigma_levs(k+1) - sigma_levs(k))/deta
      mh3_w(k) = h3_w(k)/w_sigma_levs(k)
      enddo

   h3_w(k)  = 0.5*(4.0*w_sigma_levs(k-1) - w_sigma_levs(k-2)                   &
                   - 3.0*w_sigma_levs(k) )/deta
   mh3_w(k) = h3_w(k)/w_sigma_levs(k)
   print*,'GRID_DEBUG: h3_w(N)=',h3_w(k),' mh3_w(N)=',mh3_w(k),' w_sigma(N)=',w_sigma_levs(k)


   end subroutine make_vert_levels


   subroutine add_orography()
!  use non_dim_scalings
!  use physical_constants, only: g
   implicit none
   real, dimension(N_lambda,N_phi) :: orog

   real                        :: phi_o, lmda_o, rad, S_p, C_p
   real                        :: a, h, z_scale
   integer                     :: i, j

   z_scale = g/P_scale

   select case(use_orog)
      case(no_hill)
         z_surf = 0.0

      case(gauss_hill)
         phi_o  = pi/6.0
         lmda_o = 0.5*pi
         a      = 1500000.0*rad_scale
         h      = 2000.0 * z_scale

         S_p    = sin(phi_o)
         C_p    = cos(phi_o)

         do j = 1, N_phi
            do i = 1, N_lambda
               rad     = S_p*sin_phi(j) + C_p*cos_phi(j)                       &
                            *cos(lambda(i) - lmda_o)
               rad     = acos(rad)*(1.0/a)

               z_surf(i,j) = h*exp(-rad**2)
               enddo
            enddo

      case(real_orog)
         open(8, file = OROG_FILE, status = "old", form = "unformatted")
         read(8) orog
         close(8)
         z_surf = 0.0
         do j = 1, N_phi
            do i = 1, N_lambda 
               z_surf(i,j) = z_scale*orog(i,j)
               enddo
            enddo

      case default
         print*,"Unrecognised orography option"
         stop

      end select

   call wrap(z_surf)

   end subroutine add_orography

end module grid
