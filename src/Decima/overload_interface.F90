   public assignment (=)

   public operator   (+)
   public operator   (-)
   public operator   (*)
   public operator   (/)

   public operator   (**)

   public operator (>)
   public operator (>=)
   public operator (<)
   public operator (<=)
   public operator (==)
   public operator (/=)

   
   intrinsic real
   intrinsic int
   intrinsic abs

   intrinsic sqrt
   intrinsic exp
   intrinsic log
   intrinsic log10

   intrinsic sin
   intrinsic cos
   intrinsic tan

   intrinsic sinh
   intrinsic cosh
   intrinsic tanh


   interface assignment (=)
       module procedure dual_eq_real, real_eq_dual, dual_eq_dual
   end interface

   interface operator (+)
      module procedure dual_add_real, real_add_dual, dual_add_dual
   end interface

   interface operator (-)
      module procedure dual_sub_real, real_sub_dual, dual_sub_dual
      module procedure neg_dual
   end interface

   interface operator (*)
      module procedure real_mult_dual, dual_mult_real, dual_mult_dual
   end interface

   interface operator (/)
      module procedure real_div_dual, dual_div_real, dual_div_dual
   end interface

   interface operator (**)
      module procedure dual_pwr_int, dual_pwr_real, dual_pwr_dual
   end interface


   interface operator (>)
      module procedure dual_gt_dual, real_gt_dual, dual_gt_real
   end interface

   interface operator (>=)
      module procedure dual_ge_dual, real_ge_dual, dual_ge_real
   end interface

   interface operator (<)
      module procedure dual_lt_dual, real_lt_dual, dual_lt_real
   end interface

   interface operator (<=)
      module procedure dual_le_dual, real_le_dual, dual_le_real
   end interface

   interface operator (==)
      module procedure dual_eq2_dual, real_eq2_dual, dual_eq2_real
   end interface

   interface operator (/=)
      module procedure dual_neq_dual, real_neq_dual, dual_neq_real
   end interface


#include "intrns_interface.F90"
