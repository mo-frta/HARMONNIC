module diagnostics
   use params
   use module_array_def, only: XDIMS, YDIMS
   use physical_constants, only : p_zero, g

   integer, parameter                     :: dg_u  = 1
   integer, parameter                     :: dg_v  = 2
   integer, parameter                     :: dg_T  = 3
   integer, parameter                     :: dg_H  = 4
   integer, parameter                     :: dg_P  = 5

   integer                                :: num_diags
   real,    allocatable                   :: diags(:,:,:)
   real,    allocatable                   :: diag_level(:)
   integer, allocatable                   :: diag_field(:)
   character(len=16), allocatable         :: diag_label(:)

   integer                                :: start_output
   integer                                :: output_frequency

contains

   subroutine init_diags()
   use module_control, only: DIAGS_FILE
   use time_constants
   use params, only : dt
   implicit none
   integer                                :: opt, strt, freq
   integer                                :: strt_units, freq_units
   integer                                :: k

   open(10, file = DIAGS_FILE, status = "old", form = "formatted")

   num_diags = number_diags()
   allocate(diag_label(num_diags))
   allocate(diag_field(num_diags))
   allocate(diag_level(num_diags))
   allocate(diags(XDIMS, YDIMS, num_diags))

   read(10,*) opt, freq, freq_units, strt, strt_units

   if( opt /= 0 ) then
      print*,"I haven't coded this yet"
      stop
      endif

   select case(freq_units)
      case(1)   ! Timesteps
         output_frequency = freq
      case(2)   ! Minutes
         output_frequency = freq*secs_per_min
      case(3)   ! Hours
         output_frequency = freq*secs_per_hr
      case(4)   ! Days
         output_frequency = freq*secs_per_day
      case default
         print*,"Unrecognised time base for setting output frequency"
         stop
      end select

   if( moddt(output_frequency, dt) ) then
         print*,"Output frequency needs to be an integer number"
         print*,"of time steps"
         stop
      else
         output_frequency = output_frequency/dt
      endif

   select case(strt_units)
      case(1)   ! Timesteps
         start_output = freq
      case(2)   ! Minutes
         start_output = strt*secs_per_min
      case(3)   ! Hours
         start_output = strt*secs_per_hr
      case(4)   ! Days
         start_output = strt*secs_per_day
      case default
         print*,"Unrecognised time base for setting output start time"
         stop
      end select

   if( moddt(start_output, dt) ) then
         print*,"Output start time needs to be an integer number"
         print*,"of time steps"
         stop
      else
         start_output = start_output/dt
      endif

! Now reading the diagnostics 

   do k = 1, num_diags
      read(10,*) diag_field(k), diag_level(k), diag_label(k)
      enddo

   close(10)

   end subroutine init_diags

   function moddt(N,d)
   implicit none
   logical                 :: moddt
   integer, intent(in)     :: N
   real,    intent(in)     :: d

   moddt = .False.
   if( (N/d - int(N/d)) > 1.0e-9 ) moddt = .True.

   end function moddt

   function number_diags()
   implicit none
   integer                             :: number_diags
   character(len=64)                   :: rd_line
   integer                             :: eof

   read(10,*) rd_line

   number_diags = 0
   do
      read(10,*, iostat=eof) rd_line
      if( eof < 0 ) exit
      if( eof > 0 ) then
         print*,"Error reading diagnosics file"
         stop
         endif
      number_diags = number_diags + 1
      enddo

   rewind(10)

   end function number_diags


   subroutine out_diags(fnam, num)
   use primary_fields
   use nc_files
   implicit none
   character(len=*)                   :: fnam
   character(len=4)                   :: cnum
   integer                            :: num
   real,   dimension(XDIMS, YDIMS, num_diags) :: diags
   real                               :: gh_scale
   real                               :: p_lev
   integer                            :: i, j, k
   integer                            :: i_s, j_s, k_s, n_tr

   i_s = i_start
   j_s = j_start
   k_s = 1

   write(cnum,"(I4.4)") num

   call gh_from_p()
   gh_scale = P_scale/(g*1000.0)

   do k = 1, num_diags
      p_lev = diag_level(k)
      select case(diag_field(k))
         case(dg_u)
            call dg_at_p(diags(1,1,k), u,    N_levels,   p_lev, vel_scale)
         case(dg_v)
            call dg_at_p(diags(1,1,k), v,    N_levels,   p_lev, vel_scale)
         case(dg_T)
            call dg_at_p(diags(1,1,k), Temp, N_levels+1, p_lev, Temp_scale)
         case(dg_H)
            call dg_at_p(diags(1,1,k), gh,   N_levels+2, p_lev, gh_scale)
         case(dg_P)
            do j = 1, N_phi
               do i = 1, N_lambda
                  diags(i,j,k) = 0.01*p_zero*exp(log_ps(i,j))
                  enddo
               enddo

         case(101:)  ! Not ideal !!
            n_tr = diag_field(k) - 100
            call dg_at_p(diags(1,1,k), tracers(i_s,j_s,k_s,n_tr),              &
                                       N_levels, p_lev, tr_scale)
         end select

      call nc_out(trim(fnam)//cnum//".nc", diags, diag_label, num_diags)
      enddo

   end subroutine out_diags


   subroutine dg_at_p(dg, fld, N, p_lev, dg_sc)
   use params
   use module_array_def, only: XDIMS, YDIMS
   use non_dim_scalings
   use grid,              only : sigma_levs, w_sigma_levs
   use primary_fields,    only : log_ps
   implicit none
   integer                             :: N
   real,   dimension(XDIMS, YDIMS)            :: dg
   real,   dimension(i_start:i_end, j_start:j_end, N)          :: fld
   real                                :: p_lev, dg_sc
   real,   dimension(N)                :: s_levs
   real                                :: p_n, p_np1
   real                                :: s, p, p_o
   real                                :: p_out
   integer                             :: i, j, k, k_lev

   p_out = p_lev*(100.0/p_zero)

   if( p_out == 0.0 ) then

!$OMP PARALLEL DO
      do j = 1, N_phi
         do i = 1, N_lambda
            dg(i,j)   = fld(i,j,1)*dg_sc
            enddo
         enddo
!$OMP END PARALLEL DO

      return
      endif

   if( N == N_levels ) then
         s_levs = sigma_levs
      else
         if( N == N_levels + 1 ) then
               s_levs = w_sigma_levs
            else
               s_levs(2:N-1) = sigma_levs
               s_levs(1)     = 1.0
               s_levs(N)     = sigma_top
            endif
      endif

!$OMP PARALLEL DO PRIVATE(p_o,k_lev, s, p_n, p_np1, p_out)
   do j = 1, N_phi
      do i = 1, N_lambda
         p_o = exp(log_ps(i,j))
         k_lev = 1
         do k = 1, N-1
            p_n   = p_o*s_levs(k)
            p_np1 = p_o*s_levs(k+1)
            if( p_n >= p_out .and. p_np1 < p_out ) then
               k_lev = k
               s     = p_np1 - p_n
               s     = (p_out - p_n)/s
               exit
               endif
            enddo

         dg(i,j)   = fld(i,j,k_lev) + s*(fld(i,j,k_lev+1) - fld(i,j,k_lev)) 
         dg(i,j)   = dg_sc*dg(i,j)
         enddo
      enddo
!$OMP END PARALLEL DO

   end subroutine dg_at_p

end module diagnostics
