
subroutine idl_init(init_option)
use params, only : N_levels, use_orog
use primary_fields, only: u
use idealised
implicit none
integer, intent(in) :: init_option

select case (init_option)
   case(solid_body)
      call idl_sbr()
   case(baroclinic_wave)
      call idl_baro()
   case(mountain_wave)
      call idl_sbr()
      if(use_orog == no_hill ) then
         print*,"Need to specify the hill type:"
         print*,"For example Gaussian"
         stop
         endif
   case(held_suarez_sim)
      call idl_sbr()
      call perturb(u, N_levels, 1.0)
      if(physics_opt == no_physics) then
         print*,"Need to specify Forcing for the model"
         print*,"For example HeldSuarez"
         stop
         endif
   case default
      print*,"Unknown idealised setup option"
      stop
   end select

end subroutine idl_init

! Add idealised setup routines here

#include "idl_sbr.F90"
#include "idl_baro.F90"
