elemental function real_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   real                        :: real_dual

   real_dual = d%Re

   end function real_dual

elemental function int_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   integer                     :: int_dual

   int_dual = int(d%Re)

   end function int_dual


elemental function abs_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: abs_dual

   abs_dual%Re  = abs(d%Re)
   abs_dual%Inf = d%Inf * sign(1.0, d%Re)

   end function abs_dual


elemental function sqrt_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: sqrt_dual

   sqrt_dual%Re  = sqrt(d%Re)
   sqrt_dual%Inf = 0.5*d%Inf/sqrt_dual%Re

   end function sqrt_dual


elemental function exp_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: exp_dual

   exp_dual%Re  = exp(d%Re)
   exp_dual%Inf = d%Inf * exp_dual%Re

   end function exp_dual


elemental function log_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: log_dual

   log_dual%Re  = log(d%Re)
   log_dual%Inf = d%Inf / d%Re

   end function log_dual


elemental function log10_dual(d)
   implicit none
   real,          parameter    :: base = log(10.0)
   type(dual),    intent(in)   :: d
   type(dual)                  :: log10_dual

   log10_dual%Re  = log10(d%Re)
   log10_dual%Inf = d%Inf / (base * d%Re)

   end function log10_dual


elemental function sin_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: sin_dual

   sin_dual%Re  = sin(d%Re)
   sin_dual%Inf = d%Inf*cos(d%Re)

   end function sin_dual

elemental function cos_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: cos_dual

   cos_dual%Re  = cos(d%Re)
   cos_dual%Inf =-d%Inf*sin(d%Re)

   end function cos_dual

elemental function tan_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: tan_dual

   tan_dual%Re  = tan(d%Re)
   tan_dual%Inf = d%Inf*(1.0 + tan_dual%Re**2)

   end function tan_dual


elemental function sinh_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: sinh_dual

   sinh_dual%Re  = sinh(d%Re)
   sinh_dual%Inf = d%Inf*cosh(d%Re)

   end function sinh_dual

elemental function cosh_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: cosh_dual

   cosh_dual%Re  = cosh(d%Re)
   cosh_dual%Inf = d%Inf*sinh(d%Re)

   end function cosh_dual

elemental function tanh_dual(d)
   implicit none
   type(dual),    intent(in)   :: d
   type(dual)                  :: tanh_dual

   tanh_dual%Re  = tan(d%Re)
   tanh_dual%Inf = d%Inf*(1.0 - tanh_dual%Re**2)

   end function tanh_dual
