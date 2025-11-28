
elemental function real_div_dual(x,y)
   implicit none
   real,          intent(in)   :: x
   type(dual),    intent(in)   :: y
   type(dual)                  :: real_div_dual
   real                        :: div


   real_div_dual%Re  = x / y%Re
   div               = -real_div_dual%Re / y%Re
   real_div_dual%Inf = div * y%Inf
   
end function real_div_dual


elemental function dual_div_real(x,y)
   implicit none
   type(dual),    intent(in)   :: x
   real,          intent(in)   :: y
   type(dual)                  :: dual_div_real

   dual_div_real%Re  = x%Re / y
   dual_div_real%Inf = x%Inf / y

end function dual_div_real


elemental function dual_div_dual(x,y)
   implicit none
   type(dual),    intent(in)   :: x, y
   type(dual)                  :: dual_div_dual
   real                        :: d

   d                 = 1.0/(y%Re **2)

   dual_div_dual%Re  = x%Re / y%Re
   dual_div_dual%Inf = d*( y%Re * x%Inf - x%Re * y%Inf )

end function dual_div_dual
