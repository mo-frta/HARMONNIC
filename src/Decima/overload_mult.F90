
elemental function real_mult_dual(x,y)
   implicit none
   real,          intent(in)   :: x
   type(dual),    intent(in)   :: y
   type(dual)                  :: real_mult_dual

   real_mult_dual%Re  = x*y%Re
   real_mult_dual%Inf = x*y%Inf
   
end function real_mult_dual


elemental function dual_mult_real(x,y)
   implicit none
   type(dual),    intent(in)   :: x
   real,          intent(in)   :: y
   type(dual)                  :: dual_mult_real

   dual_mult_real%Re  = y*x%Re
   dual_mult_real%Inf = y*x%Inf

end function dual_mult_real


elemental function dual_mult_dual(x,y)
   implicit none
   type(dual),    intent(in)   :: x, y
   type(dual)                  :: dual_mult_dual

   dual_mult_dual%Re  = x%Re * y%Re
   dual_mult_dual%Inf = x%Re * y%Inf + y%Re * x%Inf

end function dual_mult_dual
