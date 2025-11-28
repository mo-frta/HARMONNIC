
elemental subroutine dual_eq_real(x, y)
   implicit none
   type(dual),    intent(out)   :: x
   real,          intent(in)    :: y
   integer                      :: n, m, i, j

   n = size(x%Inf)

   x%Re = y
   do j = 1, n
      x%inf(j) = 0.0
      enddo

   end subroutine dual_eq_real


elemental subroutine real_eq_dual(x, y)
   implicit none
   real,          intent(out)   :: x
   type(dual),    intent(in)    :: y
   integer                      :: n, i

   x = y%Re

   end subroutine real_eq_dual


elemental subroutine dual_eq_dual(x, y)
   implicit none
   type(dual),    intent(out)   :: x
   type(dual),    intent(in)    :: y

   x%Re  = y%Re
   x%Inf = y%Inf

   end subroutine dual_eq_dual
