
subroutine idl_init(init_option)
use params, only : N_levels, use_orog
use primary_fields, only: u
use idealised
implicit none
integer, intent(in) :: init_option

print *, "=== idl_init called with init_option =", init_option
print *, "solid_body constant =", solid_body
print *, "baroclinic_wave constant =", baroclinic_wave

select case (init_option)
   case(solid_body)
      print *, "Calling idl_sbr (solid_body)"
      call idl_sbr()
   case(baroclinic_wave)
      print *, "Calling idl_baro (baroclinic_wave)"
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
