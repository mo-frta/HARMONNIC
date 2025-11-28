
module autodiff

! Define Dual type : if there are n variables to differentiate
!                    with respect to then need n^2 infinitesimals
!                    to ensure independence of the derivatives.

   type dual
      real              :: Re
      real              :: Inf(DUAL_INF_SIZE)

   contains
      private
      procedure, pass :: write => write_dual
      generic, public :: write(formatted) => write
   end type dual


#include "overload_interface.F90"


contains

#include "overloaded_ops.F90"

! When encoutering a print/write statement for a
! dual number write only the rea; part - so code 
! behaves like it would using reals

  subroutine write_dual (x, unit, iotype, v_list, iostat, iomsg)
    class(dual),  intent(in)    :: x
    integer,      intent(in)    :: unit
    character(*), intent(in)    :: iotype
    integer,      intent(in)    :: v_list(:)
    integer,      intent(out)   :: IOStat
    character(*), intent(inout) :: iomsg

    write (UNIT, *, iostat=IOStat) x%Re
  end subroutine

! This is used to zero the infinitesmals if reuired

   elemental subroutine zero_inf(z)
   implicit none
   type(dual),    intent(inout) :: z
   integer                      :: n, i


   do i = 1, DUAL_INF_SIZE
      z%inf(i) = 0.0
      enddo

   end subroutine zero_inf


! This initiates the infinitesimals to allow differentiation
! with respect to all n variables of z.

   subroutine deriv_init(z)
   implicit none
   type(dual)          :: z(:)
   integer             :: i, j


   do j = 1, DUAL_INF_SIZE
      do i = 1, DUAL_INF_SIZE
         z(j)%inf(i) = 0.0
         enddo
      z(j)%Inf(j) = 1.0
      enddo

   end subroutine deriv_init


! This is for setting the infinitesimal part one value at a time

   subroutine set_inf(z, k, val, reset)
   implicit none
   type(dual)          :: z
   integer             :: k
   real                :: val
   logical, optional   :: reset
   integer             :: n, m, i

   if( k > DUAL_INF_SIZE ) then
      print*,"ERROR: Too few infinitesimals to set:- "
      print*,"       Trying to set ", k
      print*,"          out of     ",DUAL_INF_SIZE
      stop
      endif

   if( present(reset) ) then
      if( reset ) then
         do i = 1, DUAL_INF_SIZE
            z%inf(i) = 0.0
            enddo
         endif
      endif

   z%inf(k) = val

   end subroutine set_inf

end module autodiff
