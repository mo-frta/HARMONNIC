subroutine etadot_at_p()
use params
use grid,           only : h3_p
use primary_fields, only : etadot, etadot_p
implicit none
integer                        :: i, j, k
real                           :: r_h3

! Loop into halos to avoid call to wrap
! Note that etadot from the solver is actually 
! h3 * etadot. etadot_p is used for advection which is
! the only place etadot is actually needed!

!$OMP PARALLEL DO PRIVATE(r_h3)
do k = 1, N_levels
   r_h3 = 0.5/h3_p(k)
   do j = j_start, j_end
      do i = i_start, i_end
         etadot_p(i,j,k) = (etadot(i,j,k) + etadot(i,j,k-1))*r_h3
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine etadot_at_p
