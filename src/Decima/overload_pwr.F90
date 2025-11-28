
elemental function dual_pwr_int(x,n)
   implicit none
   type(dual),    intent(in)   :: x
   integer,       intent(in)   :: n
   type(dual)                  :: dual_pwr_int

   dual_pwr_int%Re  = x%Re ** n
   dual_pwr_int%Inf = x%Inf*n*x%Re**(n-1)

   end function dual_pwr_int

   
elemental function dual_pwr_real(x,n)
   implicit none
   type(dual),    intent(in)   :: x
   real,          intent(in)   :: n
   type(dual)                  :: dual_pwr_real

   dual_pwr_real%Re  = x%Re ** n
   dual_pwr_real%Inf = x%Inf*n*x%Re**(n-1)

   end function dual_pwr_real


elemental function dual_pwr_dual(x,y)
   implicit none
   type(dual),    intent(in)   :: x, y
   type(dual)                  :: dual_pwr_dual
   real                        :: r

   r                 = x%Re ** y%Re
   dual_pwr_dual%Re  = r

   dual_pwr_dual%Inf = y%Re*x%Re*r/x%Re *x%Inf + r*log(x%Re)*y%Inf

   end function dual_pwr_dual
