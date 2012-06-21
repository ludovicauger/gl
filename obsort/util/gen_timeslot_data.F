      SUBROUTINE gen_timeslot_data(log_io)

      USE YOMSTDIN , ONLY : NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,
     &            TIME_INIT_HHMMSS,TIME_DELTA_4DVAR
      USE YOMPER   , ONLY : TIME_SLOT_YYYYMMDD,TIME_SLOT_HHMMSS

      implicit none
      integer,       intent(in)  :: log_io
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "updcal2.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "intarr_setparam_obsort.h"
      END INTERFACE

      integer tslot, iret
      integer yyyymmdd(NUM_TIME_SLOTS), hhmmss(NUM_TIME_SLOTS)
      integer end_offset(NUM_TIME_SLOTS) ! In minutes
      integer year, month, day
      integer hour, minute, sec
      integer dayinc

c-----------------------------------------------------------------------
c..   This routine will create timeslots' end dates and times in format
c     YYYYMMDD and HHMMSS, respectively, from a given initial date and
c     time, and (nominal) timeslot's delta time.
c
c     This automatic generation process assumes that the following
c     OBSORT-variables are already set:
c
c     1) TIME_INIT_YYYYMMDD : The starting date for assimilation period
c     2) TIME_INIT_HHMMSS : The starting time (HHMMSS)
c     3) TIME_DELTA_4DVAR : Nominal time delta for each slot (see below)
c     4) NUM_TIME_SLOTS   : No. of time slots
c
c     Furthermore, all timeslots, except the first and the last, are
c     assumed to have the same nominal time length (in minutes).
c     The first and the last will have half of the nominal.
c
c     Please note also that if the TIME_DELTA_4DVAR has negative value,
c     this procedure is skipped, and it is left solely on user's responsi-
c     bility to provide values for timeslots' end dates.
c

      if (NUM_TIME_SLOTS <= 0) return

      if (TIME_DELTA_4DVAR < 0) return

      if (NUM_TIME_SLOTS == 1) then
c..   A special case: 3D-VAR
         end_offset(1) = TIME_DELTA_4DVAR
      else
c..   A general case: 4D-VAR
c     1) The first and the last piece 0.5 of the TIME_DELTA_4DVAR value
c     2) The middle ones exactly equal the TIME_DELTA_4DVAR value

         end_offset(1) = TIME_DELTA_4DVAR/2
         do tslot=2,NUM_TIME_SLOTS-1
            end_offset(tslot) = 
     $      end_offset(1) + (tslot-1) * TIME_DELTA_4DVAR
         enddo
         end_offset(NUM_TIME_SLOTS) =
     $   end_offset(NUM_TIME_SLOTS-1) +
     $   (TIME_DELTA_4DVAR - TIME_DELTA_4DVAR/2) ! Takes care of roundings
      endif

c..   Construct the end dates and times

      do tslot=1,NUM_TIME_SLOTS
         year  = TIME_INIT_YYYYMMDD / 10000
         month = mod(TIME_INIT_YYYYMMDD/100, 100)
         day   = mod(TIME_INIT_YYYYMMDD, 100)

         hour   = TIME_INIT_HHMMSS / 10000
         minute = mod(TIME_INIT_HHMMSS/100, 100)
         sec    = mod(TIME_INIT_HHMMSS, 100)

#ifdef DEBUG
         write(log_io,*)'>>> tslot=',tslot
         write(log_io,*)'start: YYYYMMDD, HHMMSS=',
     $        TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS
         write(log_io,*)'start: year, month, day=',
     $        year, month, day
         write(log_io,*)'start: hour, minute, sec=',
     $        hour, minute, sec
         write(log_io,*)'*** increment offset: ',
     $        end_offset(tslot),' minutes'
#endif

         minute = minute + end_offset(tslot)

         if (minute > 59) then
            hour   = hour + minute/60
            minute = mod(minute,60)
            if (hour > 23) then
               dayinc = hour/24
               hour = mod(hour,24)
               CALL updcal2(
     $              day, month, year,  ! Input
     $              dayinc,            ! Increment "dayinc" days
     $              day, month, year)  ! Output
            endif
         endif

         yyyymmdd(tslot) = year * 10000 + month  * 100 + day
         hhmmss(tslot)   = hour * 10000 + minute * 100 + sec

#ifdef DEBUG
         write(log_io,*)'end: YYYYMMDD, HHMMSS=',
     $        yyyymmdd(tslot), hhmmss(tslot)
         write(log_io,*)'end: year, month, day=',
     $        year, month, day
         write(log_io,*)'end: hour, minute, sec=',
     $        hour, minute, sec
#endif

      enddo

      CALL setparam_obsort(
     $     log_io, 'TIME_SLOT_YYYYMMDD',
     $     yyyymmdd, NUM_TIME_SLOTS,
     $     iret)

      CALL setparam_obsort(
     $     log_io, 'TIME_SLOT_HHMMSS',
     $     hhmmss, NUM_TIME_SLOTS,
     $     iret)

      END SUBROUTINE gen_timeslot_data


