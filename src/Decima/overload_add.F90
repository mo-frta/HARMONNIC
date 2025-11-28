
elemental function dual_add_real(x,y)
   implicit none
   type(dual),    intent(in)   :: x
   real,          intent(in)   :: y
   type(dual)                  :: dual_add_real

   dual_add_real%Re  = x%Re + y
   dual_add_real%Inf = x%Inf
   
end function dual_add_real


elemental function real_add_dual(x,y)
   implicit none
   real,          intent(in)   :: x
   type(dual),    intent(in)   :: y
   type(dual)                  :: real_add_dual

   real_add_dual%Re  = x + y%Re
   real_add_dual%Inf = y%Inf

end function real_add_dual


elemental function dual_add_dual(x,y)
   implicit none
   type(dual),    intent(in)   :: x, y
   type(dual)                  :: dual_add_dual

   dual_add_dual%Re  = x%Re  + y%Re
   dual_add_dual%Inf = x%Inf + y%Inf

end function dual_add_dual
