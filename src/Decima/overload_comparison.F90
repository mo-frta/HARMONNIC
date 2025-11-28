function real_gt_dual(x, y)
implicit none
logical                     :: real_gt_dual
real,           intent(in)  :: x
type(dual),     intent(in)  :: y

if( x > y%Re ) then
      real_gt_dual = .true.
   else
      real_gt_dual = .false.
   endif

end function real_gt_dual

function real_ge_dual(x, y)
implicit none
logical                     :: real_ge_dual
real,           intent(in)  :: x
type(dual),     intent(in)  :: y

if( x >= y%Re ) then
      real_ge_dual = .true.
   else
      real_ge_dual = .false.
   endif

end function real_ge_dual

function real_lt_dual(x, y)
implicit none
logical                     :: real_lt_dual
real,           intent(in)  :: x
type(dual),     intent(in)  :: y

if( x >= y%Re ) then
      real_lt_dual = .true.
   else  
      real_lt_dual = .false.
   endif

end function real_lt_dual

function real_le_dual(x, y)
implicit none
logical                     :: real_le_dual
real,           intent(in)  :: x
type(dual),     intent(in)  :: y

if( x <= y%Re ) then
      real_le_dual = .true.
   else
      real_le_dual = .false.
   endif

end function real_le_dual

function real_eq2_dual(x, y)
implicit none
logical                     :: real_eq2_dual
real,           intent(in)  :: x
type(dual),     intent(in)  :: y

if( x == y%Re ) then
      real_eq2_dual = .true.
   else
      real_eq2_dual = .false.
   endif

end function real_eq2_dual

function real_neq_dual(x, y)
implicit none
logical                     :: real_neq_dual
real,           intent(in)  :: x
type(dual),     intent(in)  :: y

if( x == y%Re ) then
      real_neq_dual = .true.
   else
      real_neq_dual = .false.
   endif

end function real_neq_dual


function dual_gt_real(x, y)
implicit none
logical                     :: dual_gt_real
type(dual),     intent(in)  :: x
real,           intent(in)  :: y

if( x%Re > y ) then
      dual_gt_real = .true.
   else
      dual_gt_real = .false.
   endif

end function dual_gt_real

function dual_ge_real(x, y)
implicit none
logical                     :: dual_ge_real
type(dual),     intent(in)  :: x
real,           intent(in)  :: y

if( x%Re >= y ) then
      dual_ge_real = .true.
   else
      dual_ge_real = .false.
   endif

end function dual_ge_real

function dual_lt_real(x, y)
implicit none
logical                     :: dual_lt_real
type(dual),     intent(in)  :: x
real,           intent(in)  :: y

if( x%Re < y ) then
      dual_lt_real = .true.
   else
      dual_lt_real = .false.
   endif

end function dual_lt_real

function dual_le_real(x, y)
implicit none
logical                     :: dual_le_real
type(dual),     intent(in)  :: x
real,           intent(in)  :: y

if( x%Re <= y ) then
      dual_le_real = .true.
   else
      dual_le_real = .false.
   endif

end function dual_le_real

function dual_eq2_real(x, y)
implicit none
logical                     :: dual_eq2_real
type(dual),     intent(in)  :: x
real,           intent(in)  :: y

if( x%Re == y ) then
      dual_eq2_real = .true.
   else
      dual_eq2_real = .false.
   endif

end function dual_eq2_real

function dual_neq_real(x, y)
implicit none
logical                     :: dual_neq_real
type(dual),     intent(in)  :: x
real,           intent(in)  :: y

if( x%Re /= y ) then
      dual_neq_real = .true.
   else
      dual_neq_real = .false.
   endif

end function dual_neq_real


function dual_gt_dual(x, y)
implicit none
logical                     :: dual_gt_dual
type(dual),     intent(in)  :: x, y

if( x%Re > y%Re ) then
      dual_gt_dual = .true.
   else
      dual_gt_dual = .false.
   endif

end function dual_gt_dual

function dual_ge_dual(x, y)
implicit none
logical                     :: dual_ge_dual
type(dual),     intent(in)  :: x, y

if( x%Re >= y%Re ) then
      dual_ge_dual = .true.
   else
      dual_ge_dual = .false.
   endif

end function dual_ge_dual

function dual_lt_dual(x, y)
implicit none
logical                     :: dual_lt_dual
type(dual),     intent(in)  :: x, y

if( x%Re < y%Re ) then
      dual_lt_dual = .true.
   else
      dual_lt_dual = .false.
   endif

end function dual_lt_dual

function dual_le_dual(x, y)
implicit none
logical                     :: dual_le_dual
type(dual),     intent(in)  :: x, y

if( x%Re <= y%Re ) then
      dual_le_dual = .true.
   else
      dual_le_dual = .false.
   endif

end function dual_le_dual

function dual_eq2_dual(x, y)
implicit none
logical                     :: dual_eq2_dual
type(dual),     intent(in)  :: x, y

if( x%Re == y%Re ) then
      dual_eq2_dual = .true.
   else
      dual_eq2_dual = .false.
   endif

end function dual_eq2_dual

function dual_neq_dual(x, y)
implicit none
logical                     :: dual_neq_dual
type(dual),     intent(in)  :: x, y

if( x%Re /= y%Re ) then
      dual_neq_dual = .true.
   else
      dual_neq_dual = .false.
   endif

end function dual_neq_dual
