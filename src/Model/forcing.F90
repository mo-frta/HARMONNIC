!
! Zero the source terms used to force the model
!

   subroutine init_phys_sources()
   use phys_forcing
   implicit none
   integer                     :: i, j, k

   do k = 1, N_levels
      do j = j_start, j_end
         do i = i_start, i_end
            S_u(i,j,k) = 0.0
            S_v(i,j,k) = 0.0
            S_T(i,j,k) = 0.0
            enddo
         enddo
      enddo

   do j = j_start, j_end
      do i = i_start, i_end
         S_T(i,j,0) = 0.0
         enddo
      enddo

   S_T_conv = 0.0

   end subroutine init_phys_sources


   subroutine slow_phys_forcing()
   use idealised
   use Held_Suarez
   implicit none

   select case(physics_opt)
      case(hs_physics)
         call held_suarez_forcing()
      case(nn_physics)
         call neural_forcing()
      case(no_physics)
         print*,"You should get here !"
      case default
         print*,"Invalid forcing option"
         stop
      end select

   end subroutine slow_phys_forcing
