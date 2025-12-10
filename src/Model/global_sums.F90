function inner_prod(x,y)
use params
implicit none
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: x, y
real                       :: inner_prod
real                       :: dot_prod
integer                    :: i, j, k

dot_prod = 0.0

!$OMP PARALLEL DO REDUCTION(+:dot_prod)
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         dot_prod = dot_prod + x(i,j,k)*y(i,j,k)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

inner_prod = dot_prod

end function inner_prod


function gmres1_coef(s,t,err)
use params
implicit none
real                             :: gmres1_coef
real                             :: err
real, dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)           :: s, t
real, dimension(3)               :: tmp
integer                          :: i, j, k

tmp(:) = 0.0

!$OMP PARALLEL DO REDUCTION(+:tmp)
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         tmp(1) = tmp(1) + s(i,j,k)*s(i,j,k)
         tmp(2) = tmp(2) + s(i,j,k)*t(i,j,k)
         tmp(3) = tmp(3) + t(i,j,k)*t(i,j,k)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

gmres1_coef = tmp(2)/tmp(3)
err         = abs(tmp(1) - gmres1_coef*tmp(2)) ! correct for rounding error 

end function gmres1_coef

subroutine gmres2_coef(r,s,t, omg1,omg2)
use params
implicit none
real,                   intent(out) :: omg1, omg2
real, dimension(i_start:i_end, j_start:j_end, 0:N_levels+1), intent(in)  :: r, s, t
real, dimension(5)                  :: tmp
real                                :: ss, st, tt
integer                             :: i, j, k

tmp = 0.0

!$OMP PARALLEL DO REDUCTION(+:tmp)
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         tmp(1) = tmp(1) + s(i,j,k)*s(i,j,k)
         tmp(2) = tmp(2) + s(i,j,k)*t(i,j,k)
         tmp(3) = tmp(3) + t(i,j,k)*t(i,j,k)
         tmp(4) = tmp(4) + r(i,j,k)*s(i,j,k)
         tmp(5) = tmp(5) + r(i,j,k)*t(i,j,k)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

ss   = tmp(1)
st   = tmp(2)
tt   = tmp(3)
omg1 = tmp(4)
omg2 = tmp(5)

tt   = tt - st*st/ss
omg2 = ( omg2 - st*omg1/ss )/tt
omg1 = ( omg1 - st*omg2 )/ss

end subroutine gmres2_coef
