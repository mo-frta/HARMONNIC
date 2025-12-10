module swap_halos

   interface wrap
      module procedure wrap_field, wrap_vels, wrap_2D, wrap_tracer
   end interface

contains

   subroutine wrap_vels(u_fld, v_fld, w_fld)
   use params
   implicit none
   real,              dimension(i_start:i_end, j_start:j_end, N_levels)   :: u_fld, v_fld
   real,    optional, dimension(i_start:i_end, j_start:j_end, 0:N_levels) :: w_fld

   call wrap_field(u_fld,N_levels, is_vector = .true.)
   call wrap_field(v_fld,N_levels, is_vector = .true.)

   if( present(w_fld) ) call wrap_field(w_fld,N_levels+1)

   end subroutine wrap_vels

   subroutine wrap_tracer(fld)
   use params
   implicit none
   real,              dimension(:,:,:,:)          :: fld
   integer                                        :: k

   do k = 1, size(fld,4)
      call wrap_field(fld(:,:,:,k),N_levels)
      enddo

   end subroutine wrap_tracer


   subroutine wrap_field(fld, nlevs, is_vector)
   use params
   implicit none
   integer                         :: nlevs
   real,    dimension(i_start:i_end, j_start:j_end, nlevs) :: fld
   logical, optional               :: is_vector
   real                            :: isgn
   integer                         :: i, j, i_wrap

   isgn = 1.0

   if( present(is_vector) ) then
      if( is_vector ) isgn = -1.0
      endif

! North south - folds around mid point

   i_wrap = N_lambda/2

   do i = 1, N_lambda
      i_wrap = i_wrap + 1
      if( i_wrap > N_lambda ) i_wrap = 1

      do j = 1, halo
         fld(i,1-j,:)     = isgn*fld(i_wrap,j,:)

         fld(i,N_phi+j,:) = isgn*fld(i_wrap,N_phi+1-j,:)
         enddo
      enddo

! East west - simple periodicity

   do j = j_start, j_end
      do i = 1, halo
         fld(1-i,j,:)        = fld(N_lambda+1-i,j,:)
         fld(N_lambda+i,j,:) = fld(i,j,:)
         enddo
      enddo

   end subroutine wrap_field


! This is for use with surface fields such as log_ps and ps

   subroutine wrap_2D(fld)
   use params
   implicit none
   real,    dimension(i_start:i_end, j_start:j_end)  :: fld
   integer                    :: i, j, i_wrap

! North south - folds around mid point

   i_wrap = N_lambda/2
   do i = 1, N_lambda
      i_wrap = i_wrap + 1
      if( i_wrap == N_lambda + 1) i_wrap = 1

      do j = 1, halo
         fld(i,1-j)     = fld(i_wrap,j)

         fld(i,N_phi+j) = fld(i_wrap,N_phi+1-j)
         enddo
      enddo

! East west - simple periodicity

   do j = j_start, j_end
      do i = 1, halo
         fld(1-i,j)        = fld(N_lambda+1-i,j)
         fld(N_lambda+i,j) = fld(i,j)
         enddo
      enddo

   end subroutine wrap_2D

end module swap_halos
