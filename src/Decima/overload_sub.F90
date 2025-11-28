
elemental function dual_sub_real(x,y)
   implicit none
   type(dual),    intent(in)   :: x
   real,          intent(in)   :: y
   type(dual)                  :: dual_sub_real

   dual_sub_real%Re  = x%Re - y
   dual_sub_real%Inf = x%Inf
   
end function dual_sub_real


elemental function real_sub_dual(x,y)
   implicit none
   real,          intent(in)   :: x
   type(dual),    intent(in)   :: y
   type(dual)                  :: real_sub_dual

   real_sub_dual%Re  = x - y%Re
   real_sub_dual%Inf = -y%Inf

end function real_sub_dual


elemental function dual_sub_dual(x,y)
   implicit none
   type(dual),    intent(in)   :: x, y
   type(dual)                  :: dual_sub_dual

   dual_sub_dual%Re  = x%Re  - y%Re
   dual_sub_dual%Inf = x%Inf - y%Inf

end function dual_sub_dual


! This is needed when there is a solitary - sign

elemental function neg_dual(x)
   implicit none
   type(dual),    intent(in)   :: x
   type(dual)                  :: neg_dual

   neg_dual%Re  = -x%Re
   neg_dual%Inf = -x%Inf

end function neg_dual
