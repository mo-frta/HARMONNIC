subroutine step_model()
use params
use timestep_control
use grid
use primary_fields
use sources
use depart_pnts
use held_suarez
use swap_halos
implicit none
integer                  :: number_sub_steps

integer                  :: i, j, k, kk, step
integer                  :: out_loop
integer                  :: cnt
real,  dimension(i_start:i_end, j_start:j_end)  :: diag


do step = 1, call_to_physics
   print*,"   sub step ",step

   u_adv(1,:,:,:) = u(:,:,:)
   u_adv(2,:,:,:) = v(:,:,:)
   u_adv(3,:,:,:) = etadot_p(:,:,:)
!  call convection(Temp)
   call rhs_sources(R_u, R_v, R_t, bet_dt, 1)
   do out_loop = 1, num_iterations

      call advect_fields(out_loop)

      call rhs_sources(R_u_d, R_v_d, R_t_d, alf_dt, 0)
      call solver(out_loop)

      enddo
   enddo

end subroutine step_model
