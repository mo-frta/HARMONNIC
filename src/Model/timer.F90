module clock
logical, private, save :: first_call=.true.
integer, private, save :: base_click

contains
  function my_rtc()
   implicit none
   real               :: my_rtc
   integer            :: click_max
   integer            :: clicks, click_rate

   call system_clock(clicks, click_rate, click_max)

   if( first_call ) then
      base_click = clicks
      first_call = .false.
      endif

   my_rtc = clicks-base_click
   if( my_rtc < 0.0 ) my_rtc = my_rtc + click_max

   my_rtc = my_rtc/real(click_rate)

   end function my_rtc

end module clock


module wallclock_timer
   logical                                :: use_timer   = .true.
   logical                                :: full_output = .true.

   integer,          parameter            :: num_subs       = 100
   integer,          parameter            :: name_len       = 16
   integer                                :: num_tim_in_use = 0
   character(len=name_len)                :: routine_name(num_subs)
   real,             dimension(num_subs)  :: tot_time
   real,             dimension(num_subs)  :: prev_time
   integer,          dimension(num_subs)  :: num_calls
   logical,          dimension(num_subs)  :: start_stop

! None of these variables should be accessible from outside of theis module

   private :: num_subs, name_len, num_tim_in_use, routine_name,                &
              tot_time, prev_time, num_calls, start_stop

contains
   subroutine timer(cname)
   use clock
   implicit none
   character(len=*),          intent(in)  :: cname
   character(len=name_len)                :: capname
   integer                                :: k, mpi_err

! check if this is the first call to timer

   if( num_subs == 0 ) start_stop(:) = .false.

! convert canme to caps

   capname = convert_to_upper(cname)

   do k = 1, num_tim_in_use
      if( capname == routine_name(k) ) exit
      enddo

   if( k > num_tim_in_use ) then

! subroutine not in list so initialise

         num_tim_in_use = k
         if( num_tim_in_use > num_subs ) then
            print*,'Run out of timers'
            stop
            endif
         routine_name(k)            = capname
         prev_time(k)  = my_rtc()
         start_stop(k) = .true.
         tot_time(k)   = 0.0
         num_calls(k)  = 1
      else

! Found routine check to see if its the start or end of
! a timing section

         if( start_stop(k) ) then
               tot_time(k)   = tot_time(k) + my_rtc() - prev_time(k)
               start_stop(k) = .false.
            else
               start_stop(k) = .true.
               prev_time(k)  = my_rtc()
               num_calls(k)  = num_calls(k) + 1
            endif
      endif

   end subroutine timer

   subroutine output_timer()
   implicit none
   real,             dimension(num_subs)   :: mean_time
   real,             dimension(num_subs)   :: min_time
   real,             dimension(num_subs)   :: max_time
   integer                                 :: k, mpi_err
   character(len=20)                       :: filename

! check all timers are closes

   do k = 1, num_tim_in_use
      if( start_stop(k) ) then
         print*,'Timer for routine ',trim(routine_name(k)),' not closed'
         print*,'timing information will be incorrect'
         endif
      enddo

   if( full_output ) then
      filename = 'timer_out.dat'
      open(10,file=trim(filename), form='formatted', status='unknown')
      write(10,*) '   Routine nane           Time(s)   No. calls'
      write(10,*) '  ==============         ========= ==========='
      do k = 1, num_tim_in_use
         write(10,('(A20,f14.2,I12)')) trim(routine_name(k)),                  &
                                       tot_time(k), num_calls(k)
         enddo
      close(10)
      endif

   end subroutine output_timer


   function convert_to_upper(cvar)
   implicit none
   character(len=*),          intent(in)  :: cvar
   character(len=name_len)                :: convert_to_upper
   integer                                :: k

   do k = 1, name_len
      if( k <= len_trim(cvar) ) then
            if( cvar(k:k) >= 'a' .and. cvar(k:k) <= 'z' ) then
                 convert_to_upper(k:k) = char(ichar(cvar(k:k))-32)
               else
                  convert_to_upper(k:k) = cvar(k:k)
               endif
         else
            convert_to_upper(k:k) = ' '
         endif
      enddo

   end function convert_to_upper


end module wallclock_timer
