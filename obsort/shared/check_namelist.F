      SUBROUTINE check_namelist(log_io, ret_code)


      USE PARCONST , ONLY : MIN_MSGLEN,MAXTIME_SLOTS,MAXFILES ,
     &            MAXWT    ,MAXWTMETH
      USE YOMPARALLEL, ONLY : NPROC    ,COLLECT_NODE,NPROCA   ,
     &            NPROCB   ,MAX_MSGLEN,MAX_MSGLAG,NTREE
      USE YOMSTDIN , ONLY : RUN_TYPE ,OUT_OF_CORE_ECMA,NUM_INPUT_FILES,
     &            NUM_OUTPUT_FILES,NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,
     &            TIME_INIT_HHMMSS,MIN_YEAR, USE_NEWCMAIO
      USE YOMWT    , ONLY : NWTMETHOD,NWTPARAM ,NWT      ,NWTELEMS ,
     &            LWTMETH  ,LWTINDEP
      USE YOMSIZEOF, ONLY : SIZEOF_INT4,SIZEOF_INT,SIZEOF_REAL,SIZEOF_DP
      USE PARCMA   , ONLY : JPXTSL
      USE yomvirt  , only : vnproc, vnprocA, vnprocB


      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: ret_code
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "print_wtfuncs.h"
      END INTERFACE

      integer YYYY, MM, DD, HH, SS, j
      logical is_leap_year

      integer days_per_month(12)
      data days_per_month/31,28,31,30,31,30,31,31,30,31,30,31/

c-----------------------------------------------------------------------

 1    format(1x,'*** Error in CHECK_NAMELIST: Invalid ',a,' = ',i10,:,
     $     /,20x,a,i10,a,i10,a)
 2    format(1x,'*** Error in CHECK_NAMELIST: Invalid ',a,' = ',
     $     1p,g20.10,:,
     $     /,20x,a,g20.10,a,g20.10,a)
 3    format(1x,'*** Error in CHECK_NAMELIST: Invalid ',a,' = ',L5,:,
     $     /,20x,a)

      ret_code = 0

      if ( RUN_TYPE /= 0 .and. RUN_TYPE /= 1 .and.
     $     RUN_TYPE /= 2 .and. RUN_TYPE /= 3 .and.
     $     RUN_TYPE /= 4) then
         write(log_io,1) 'RUN_TYPE',RUN_TYPE,
     $        'Must be 0 (= BUFRSORT), 1 (= CMA+BUFRSORT), '//
     $        '2 (= CMASORT), 3 (= MATCHUP) or 4 (=VMATCHUP)'
         ret_code = ret_code + 1
      endif

      if (sizeof_int4 < 4) then
         write(log_io,1) 'sizeof_int4',sizeof_int4,
     $   'Got a wrong value from the INQUIRE-statement. Must be >= 4'
         ret_code = ret_code + 1
      endif

      if (sizeof_int < 4) then
         write(log_io,1) 'sizeof_int',sizeof_int,
     $   'Got a wrong value from the INQUIRE-statement. Must be >= 4'
         ret_code = ret_code + 1
      endif

      if (sizeof_real /= 8) then
         write(log_io,1) 'sizeof_real',sizeof_real,
     $   'Got a wrong value from the INQUIRE-statement. Must be == 8'
         ret_code = ret_code + 1
      endif

      if (sizeof_dp < 8) then
         write(log_io,1) 'sizeof_dp',sizeof_dp,
     $   'Got a wrong value from the INQUIRE-statement. Must be >= 8'
         ret_code = ret_code + 1
      endif

      if (vnproc > 1) then
         if (VNPROCA < 1) then
            write(log_io,1)'VNPROCA',VNPROCA
            ret_code = ret_code + 1
         endif
         
         if (VNPROCB < 1) then
            write(log_io,1)'VNPROCB',VNPROCB
            ret_code = ret_code + 1
         endif
         
         if (VNPROCA * VNPROCB /= vnproc) then
            write(log_io,1)'VNPROCA x VNPROCB',VNPROCA * VNPROCB,
     $           'Product not equal to "vnproc" =',vnproc
            ret_code = ret_code + 1
         endif
      endif

      if (nproc > 1) then
         if (NPROCA < 1) then
            write(log_io,1)'NPROCA',NPROCA
            ret_code = ret_code + 1
         endif
         
         if (NPROCB < 1) then
            write(log_io,1)'NPROCB',NPROCB
            ret_code = ret_code + 1
         endif
         
         if (NPROCA * NPROCB /= nproc) then
            write(log_io,1)'NPROCA x NPROCB',NPROCA * NPROCB,
     $           'Product not equal to "nproc" =',nproc
            ret_code = ret_code + 1
         endif
      endif

      if (vnproc < nproc) then
         write(log_io,1)'Virtual no. of. procs "vnproc" =',VNPROC,
     $        'cannot be less than "nproc" =',NPROC
         ret_code = ret_code + 1
      endif

      if (nproc > 1) then
         if (NTREE < 1) then
            write(log_io,1)'NTREE',NTREE,
     $           'Must be >= 1'
            ret_code = ret_code + 1
         endif
         if (NTREE > nproc-1) NTREE = nproc-1
      else
         NTREE = 1
      endif

      if ( NUM_INPUT_FILES < 0 .or. 
     $     NUM_INPUT_FILES > MAXFILES ) then
         write(log_io,1)'NUM_INPUT_FILES',NUM_INPUT_FILES,
     $        'Must be >=',0,' and <=',MAXFILES
         ret_code = ret_code + 1
      endif

      if ( NUM_OUTPUT_FILES < 0 .or.
     $     NUM_OUTPUT_FILES > MAXFILES ) then
         write(log_io,1)'NUM_OUTPUT_FILES',NUM_OUTPUT_FILES,
     $        'Must be >=',0,' and <=',MAXFILES
         ret_code = ret_code + 1
      endif

      if (MAX_MSGLAG < 0) then
         write(log_io,1)'MAX_MSGLAG',MAX_MSGLAG,
     $        'Must be >=',0
         ret_code = ret_code + 1
      endif         

      if (MAX_MSGLEN < MIN_MSGLEN .and. MAX_MSGLEN /= -1) then
         write(log_io,1)'MAX_MSGLEN',MAX_MSGLEN,
     $        'Must be >=',MIN_MSGLEN,
     $        ' or equal to -1 switch the optimal '//
     $        'msglen selection scheme on'
         ret_code = ret_code + 1
      endif

      if (MAXTIME_SLOTS /= JPXTSL) then
         write(log_io,1)'MAXTIME_SLOTS',MAXTIME_SLOTS,
     $        "The hardcoded value inconsistent with OBSPROC's JPXTSL=",
     $        JPXTSL
         ret_code = ret_code + 1
      endif

      if (NUM_TIME_SLOTS < 1 .or. NUM_TIME_SLOTS > MAXTIME_SLOTS) then
         write(log_io,1)'NUM_TIME_SLOTS',NUM_TIME_SLOTS,
     $        'Must be >=',1,' and <=',MAXTIME_SLOTS
         ret_code = ret_code + 1
      endif

      YYYY = TIME_INIT_YYYYMMDD/10000
      min_year = YYYY - 1
      MM   = mod(TIME_INIT_YYYYMMDD/100,100)
      DD   = mod(TIME_INIT_YYYYMMDD,100)

      if ( MM < 1 .or. MM > 12 ) then
         write(log_io,1)'TIME_INIT_YYYYMMDD',TIME_INIT_YYYYMMDD,
     $        'Month must be >= 1 and <= 12'
         ret_code = ret_code + 1        
      endif

      if ( DD < 1 .or. DD > 31 ) then
         write(log_io,1)'TIME_INIT_YYYYMMDD',TIME_INIT_YYYYMMDD,
     $        'Day must be >= 1 and <= 31'
         ret_code = ret_code + 1
      endif 

      if ( YYYY >= min_year .and. MM >= 1 .and. MM <= 12 ) then
         if (MM == 2) then
            is_leap_year = 
     $           (mod(YYYY,4) == 0 .and. mod(YYYY,100) /= 0) .or.
     $           (mod(YYYY,400) == 0)
            if (is_leap_year) days_per_month(2) = 29
         endif
         if ( DD < 1 .or. DD > days_per_month(MM) ) then
            write(log_io,1)'TIME_INIT_YYYYMMDD',TIME_INIT_YYYYMMDD,
     $           'Day must be >= 1 and <=',days_per_month(MM)
            ret_code = ret_code + 1
         endif 
      endif

      HH = TIME_INIT_HHMMSS / 10000
      MM = mod(TIME_INIT_HHMMSS/100, 100)
      SS = mod(TIME_INIT_HHMMSS,100)

      if ( HH < 0 .or. HH > 23 ) then
         write(log_io,1)'TIME_INIT_HHMMSS',TIME_INIT_HHMMSS,
     $        'Hour must be >= 0 and <= 23'
         ret_code = ret_code + 1
      endif

      if ( MM < 0 .or. MM > 59 ) then
         write(log_io,1)'TIME_INIT_HHMMSS',TIME_INIT_HHMMSS,
     $        'Minute must be >= 0 and <= 59'
         ret_code = ret_code + 1
      endif

      if ( SS < 0 .or. SS > 59 ) then
         write(log_io,1)'TIME_INIT_HHMMSS',TIME_INIT_HHMMSS,
     $        'Seconds must be >= 0 and <= 59'
         ret_code = ret_code + 1
      endif

c--   The following became obsolete, since the negative
c     value now has a specific meaning
c      if (TIME_DELTA_4DVAR < 0) then
c         write(log_io,1)'TIME_DELTA_4DVAR',TIME_DELTA_4DVAR,
c     $        'Must be >= 0 (in minutes)'
c         ret_code = ret_code + 1
c      endif

c      if ( RUN_TYPE == 3 .and. NUM_INPUT_FILES < 2 ) then
c         write(log_io,1)'NUM_INPUT_FILES',NUM_INPUT_FILES,
c     $        'Must be at least 2 in MATCHUP-run'
c         ret_code = ret_code + 1
c      endif
      
      if ( RUN_TYPE == 3 .and. OUT_OF_CORE_ECMA .and. 
     $     NUM_INPUT_FILES /= 2) then
         write(log_io,1)'NUM_INPUT_FILES',NUM_INPUT_FILES,
     $   'Must be 2 when using out-of-core ECMA in MATCHUP-run'
         ret_code = ret_code + 1
      endif

      if ( RUN_TYPE == 3 .and. OUT_OF_CORE_ECMA .and. 
     $     NUM_OUTPUT_FILES > 1) then
         write(log_io,1)'NUM_OUTPUT_FILES',NUM_OUTPUT_FILES,
     $   'Must be 0 or 1 when using out-of-core ECMA in MATCHUP-run'
         ret_code = ret_code + 1
      endif

      if ( RUN_TYPE == 3 .and. OUT_OF_CORE_ECMA .and. 
     $     USE_NEWCMAIO ) then
c--   From 21/11/97, by Sami Saarinen, ECMWF any attempts
c     to use out-of-core MATCHUP with the new CMA I/O are
c     prevented by this test
         write(log_io,3) 'OUT_OF_CORE_ECMA',OUT_OF_CORE_ECMA
         write(log_io,3) 'USE_NEWCMAIO',USE_NEWCMAIO,
     $   'Cannot mix out-of-core MATCHUP-scheme with the new CMA I/O'
         ret_code = ret_code + 1
      endif

      if (COLLECT_NODE > 0) then
         COLLECT_NODE = min(COLLECT_NODE,nproc)
         NWTMETHOD    = 0       ! To keep things simple enough
      endif

      NWTELEMS = NWT * NWTPARAM
      if (NWTELEMS < 0 .or. NWTELEMS >= MAXWT) then
         write(log_io,1)'NWT',NWT,' or'
         write(log_io,1)'NWTPARAM',NWTPARAM
         write(log_io,1)'NWTELEMS',NWTELEMS,
     $        'Must be >= 0 and <=',MAXWT
         ret_code = ret_code + 1
      endif

      LWTINDEP = .FALSE.  ! To be in a safe side
      if (NWTMETHOD < 0 .or. NWTMETHOD > MAXWTMETH) then
         write(log_io,1)'NWTMETHOD',NWTMETHOD,
     $        'Must be >= 0 and <=',MAXWTMETH
         ret_code = ret_code + 1
      else
         if ( NWTMETHOD == 100 .and. 
     $        (RUN_TYPE >= 0 .and. RUN_TYPE <= 2) ) then
            LWTINDEP = .TRUE.   ! Trigger independent sort per obstype
         endif
         if (.not.LWTMETH(NWTMETHOD)) then
            write(log_io,1)'NWTMETHOD',NWTMETHOD,
     $           'Not implemented. Implemented methods are :'
            do j=1,MAXWTMETH
               if (LWTMETH(j)) then
                  call PRINT_WTFUNCS(log_io, j)
               endif
            enddo
            ret_code = ret_code + 1
         endif
      endif

      END SUBROUTINE check_namelist
