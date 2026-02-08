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
   print*,"========================================================"
   print*,"STEP_DEBUG: Beginning of timestep ",step
   print*,"========================================================"
   
   ! DEBUG: State at start of timestep
   print*,"State at (1,1,1):"
   print*,"  u =",u(1,1,1)
   print*,"  v =",v(1,1,1)
   print*,"  Temp =",Temp(1,1,1)
   print*,"  P (Exner) =",P(1,1,1)
   print*,"  log_ps(1,1) =",log_ps(1,1)
   print*,"State ranges:"
   print*,"  u: [",minval(u),",",maxval(u),"]"
   print*,"  v: [",minval(v),",",maxval(v),"]"
   print*,"  Temp: [",minval(Temp),",",maxval(Temp),"]"
   print*,"  P: [",minval(P),",",maxval(P),"]"

   u_adv(1,:,:,:) = u(:,:,:)
   u_adv(2,:,:,:) = v(:,:,:)
   u_adv(3,:,:,:) = etadot_p(:,:,:)
!  call convection(Temp)
   
   print*,"--------------------------------------------------------"
   print*,"Calling rhs_sources(Iu=1, bet_dt=",bet_dt,")"
   call rhs_sources(R_u, R_v, R_t, bet_dt, 1)
   
   ! DEBUG: Source terms after first rhs_sources call
   print*,"Source terms at (1,1,1) after rhs_sources(Iu=1):"
   print*,"  R_u =",R_u(1,1,1)
   print*,"  R_v =",R_v(1,1,1)
   print*,"  R_t =",R_t(1,1,1)
   print*,"  R_L =",R_L(1,1,1)
   print*,"Source term ranges:"
   print*,"  R_u: [",minval(R_u),",",maxval(R_u),"]"
   print*,"  R_v: [",minval(R_v),",",maxval(R_v),"]"
   print*,"  R_t: [",minval(R_t),",",maxval(R_t),"]"
   print*,"  R_L: [",minval(R_L),",",maxval(R_L),"]"
   
   do out_loop = 1, num_iterations

      !if (out_loop == 1) then
         print*,"--------------------------------------------------------"
         print*,"Iteration ",out_loop," - Calling advect_fields"
      !endif
      call advect_fields(out_loop)
      
      ! DEBUG: After advection
      !if (out_loop == 1) then
         print*,"Advected source terms at (1,1,1):"
         print*,"  R_u_d =",R_u_d(1,1,1)
         print*,"  R_v_d =",R_v_d(1,1,1)
         print*,"  R_t_d =",R_t_d(1,1,1)
         print*,"  R_L_d =",R_L_d(1,1,1)
         print*,"Advected source ranges:"
         print*,"  R_u_d: [",minval(R_u_d),",",maxval(R_u_d),"]"
         print*,"  R_v_d: [",minval(R_v_d),",",maxval(R_v_d),"]"
         print*,"  R_t_d: [",minval(R_t_d),",",maxval(R_t_d),"]"
         print*,"  R_L_d: [",minval(R_L_d),",",maxval(R_L_d),"]"
      !endif

      !if (out_loop == 1) then
         print*,"--------------------------------------------------------"
         print*,"Calling rhs_sources(Iu=0, alf_dt=",alf_dt,")"
      !endif
      call rhs_sources(R_u_d, R_v_d, R_t_d, alf_dt, 0)
      
      ! DEBUG: After departure point rhs_sources
      !if (out_loop == 1) then
         print*,"Updated advected sources at (1,1,1):"
         print*,"  R_u_d =",R_u_d(1,1,1)
         print*,"  R_v_d =",R_v_d(1,1,1)
         print*,"  R_t_d =",R_t_d(1,1,1)
         print*,"  R_L_d =",R_L_d(1,1,1)
      !endif
      
      !if (out_loop == 1) then
         print*,"--------------------------------------------------------"
         print*,"Calling solver (iteration ",out_loop,")"
      !endif
      call solver(out_loop)
      
      ! DEBUG: After solver
      !if (out_loop == 1) then
         print*,"FORTRAN_DEBUG: After solver"
         print*,"  u(1,1,1)=",u(1,1,1)," v(1,1,1)=",v(1,1,1)
         print*,"  Temp(1,1,1)=",Temp(1,1,1)," P(1,1,1)=",P(1,1,1)
         print*,"  u range:",minval(u),maxval(u)
         print*,"  v range:",minval(v),maxval(v)
      !endif

      enddo
   
   ! DEBUG: After timestep complete
   print*,"========================================================"
   print*,"FORTRAN: After timestep",global_timestep
   print*,"========================================================"
   print*,"State at (1,1,1):"
   print*,"  u(1,1,1) =",u(1,1,1)
   print*,"  v(1,1,1) =",v(1,1,1)
   print*,"  Temp(1,1,1) =",Temp(1,1,1)
   print*,"  log_ps(1,1) =",log_ps(1,1)
   print*,"State ranges:"
   print*,"  u: [",minval(u),",",maxval(u),"]"
   print*,"  v: [",minval(v),",",maxval(v),"]"
   print*,"  Temp: [",minval(Temp),",",maxval(Temp),"]"
   print*,"  log_ps: [",minval(log_ps),",",maxval(log_ps),"]"
   print*,"  etadot: [",minval(etadot_p),",",maxval(etadot_p),"]"
   
   enddo

end subroutine step_model
