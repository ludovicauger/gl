      SUBROUTINE init_common(log_io, CDNAME)


      USE PARCONST , ONLY : MIN_MSGLEN,MAXTIME_SLOTS,MIN_OBSTYPE,
     &            MIN_OBSTYPE_BUFR,MAX_OBSTYPE_BUFR,DEFWTMETHOD
      USE YOMSTDIN , ONLY : NULOUT   ,NIN5     ,NOUT6    ,RUN_TYPE ,
     &            VERIFY_RUN,DUPLICATE_CHECK,TIMERANGE_CHECK,
     &            CLUSTER_CHECK,TIMECLUSTER_CHECK,OUT_OF_CORE_ECMA,
     &            SHUFFLE_CMA,SHUFFLE_BUFR,SORT_DATA,MATCHUP_DATA,
     &            INCREMENTAL_RUN,CANARI_RUN,MAX_IOBUFLEN,
     &            NUM_INPUT_FILES,NUM_OUTPUT_FILES,NUM_TIME_SLOTS,
     &            TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,TIME_DELTA_4DVAR,
     &            WRITE_IFS,WRITE_MAP,PRINT_NFIRST_OBS,BACKWARD_TIME,
     &            FORWARD_TIME,CMA_DDRLEN,CMA_DATALEN,CMA_NOBS ,
     &            CMA_TOTAL_LEN,CMA_TOTAL_NOBS,CMA_GLOBAL_LEN,
     &            CMA_GLOBAL_NOBS,BUFR_DATALEN,BUFR_NOBS,BUFR_TOTAL_LEN,
     &            BUFR_TOTAL_NOBS,BUFR_GLOBAL_LEN,BUFR_GLOBAL_NOBS,
     &            TSCALE   ,MAXREPLEN,UPDATE_COUNT,MIN_YEAR ,
     &            NOBS_FROM_BUFR,LOG_FILE ,NMLFILE  ,CMA_INPUT,
     &            BUFR_INPUT,CMA_OUTPUT,BUFR_OUTPUT,IFS_FILE ,MAP_FILE ,
     &            PS_MACROS, CLUSTER_TOL
      USE YOMWT    , ONLY : CWTLABEL ,NWTMETHOD,NWTPARAM ,NWT      ,
     &            WTSCALING,WTLIST   ,NWTELEMS ,NWT1,NWT2,LWTMETH  ,
     &            LWTINDEP ,WT1      ,WT2
      USE YOMSIZEOF, ONLY : SIZEOF_INT4,SIZEOF_INT,SIZEOF_REAL,
     &            SIZEOF_DP,SIZEOF_LOGICAL,SOME_INT ,SOME_REAL,
     &            SOME_DP  ,SOME_LOGICAL, SOME_INT4
      USE YOMKEYS  , ONLY : JP_KEY_MAXKEY,JP_KEY_LAT,JP_KEY_PTR,
     &            JP_KEY_LON,JP_KEY_LEN,JP_KEY_SEQNO,JP_KEY_PROC,
     &            JP_KEY_WT,JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC,JP_KEY_J ,JP_KEY_OBSTYPE,
     &            JP_KEY_OBS_SUBTYPE,JP_KEY_STATID_PART1,
     &            JP_KEY_STATID_PART2
      USE YOMPARALLEL, ONLY : MYPROCA  ,MYPROCB  ,NPROC    ,
     &            COLLECT_NODE,NPROCA   ,NPROCB   ,MAX_MSGLEN,
     &            MAX_MSGLAG,NTREE    ,LBARRIER ,LMERGE
      USE YOMPER   , ONLY : PER_PROC ,PER_TSLOT,PER_TSLOT_OBSTYPE,
     &            PER_TSLOT_OBSTYPE_LOCAL,TIME_SLOT_YYYYMMDD,
     &            TIME_SLOT_HHMMSS,TIME_SLOT_DATALEN,TIME_SLOT_NOBS,
     &            TIME_SLOT_WEIGHT,TIME_SLOT_PART_CORNERS
      USE YOMSEQNO , ONLY : L_CMP_SEQNO_LIST,NUM_CMP_SEQNO_LIST,
     &            CMP_SEQNO_LIST, NSEQNO_OBSORT
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMNUMC  , ONLY : NMDI


      implicit none
      integer, intent(in)       :: log_io
      character*(*), intent(in) :: CDNAME
! === END OF INTERFACE BLOCK ===



      INTERFACE
#include "allocate_msg.h"
#include "memory_usage.h"
      END INTERFACE

      integer, parameter :: max_obstype    = JPMXOTP

      integer j, k
      integer IBIGVALU,ISPEEDUP,INEWKEY
      logical LL_allocate, LL_read_namelist

      LL_allocate = .FALSE.

      if (log_io >= 0) write(log_io,*)'INIT_COMMON: '//CDNAME//' ...'

      if (CDNAME == 'STDIN_DEFAULTS') then

c-----------------------------------------------------------------------
c**   Defaults before the very first NAMELIST-read from "fort.4"

         LOG_FILE = 'logfile.%p'
         NMLFILE  = 'fort.4'
         NULOUT   = 0
         NIN5     = 5
         NOUT6    = 6

         L_CMP_SEQNO_LIST   = .FALSE.
         NUM_CMP_SEQNO_LIST = 0

c-----------------------------------------------------------------------
c**   General default setting

      else if (CDNAME == 'STDIN') then

         RUN_TYPE = 0

         VERIFY_RUN = .FALSE.
         DUPLICATE_CHECK = .TRUE.
         TIMERANGE_CHECK = .TRUE.
         CLUSTER_CHECK = .TRUE.
         TIMECLUSTER_CHECK = .FALSE.

c--   Proper defaults to be passed to the SUCMA in the very first go
         INCREMENTAL_RUN = .TRUE.
         CANARI_RUN = .FALSE.
c------------------------------------

         SHUFFLE_CMA = .TRUE.
         SHUFFLE_BUFR = .TRUE.

         NPROCA = 0
         NPROCB = 0

         myprocA = -1
         myprocB = -1

         MAX_MSGLEN = MIN_MSGLEN
         MAX_MSGLAG = 0

         NTREE    = 2
         LBARRIER = .FALSE.
         LMERGE   = .TRUE.   ! Set default based on the H/W ?

         MAX_IOBUFLEN = 0
         OUT_OF_CORE_ECMA = .FALSE.

         CMA_DDRLEN(:,:) = 0
         CMA_DATALEN(:,:) = 0
         CMA_NOBS(:,:) = 0
         CMA_TOTAL_LEN(:) = 0
         CMA_TOTAL_NOBS(:) = 0
         CMA_GLOBAL_LEN = 0
         CMA_GLOBAL_NOBS = 0

         BUFR_DATALEN(:,:) = 0
         BUFR_NOBS(:,:) = 0
         BUFR_TOTAL_LEN(:) = 0
         BUFR_TOTAL_NOBS(:) = 0
         BUFR_GLOBAL_LEN = 0
         BUFR_GLOBAL_NOBS = 0

         NUM_INPUT_FILES = 0
         CMA_INPUT(:) = ' '
         BUFR_INPUT(:) = ' '

         NUM_OUTPUT_FILES = 0
         CMA_OUTPUT(:) = ' '
         BUFR_OUTPUT(:) = ' '

         CLUSTER_TOL = 10 000

         PRINT_NFIRST_OBS = 0

         TSCALE = 0
         maxreplen = 0
         update_count = 0
         nobs_from_bufr = 0

      else if (CDNAME == 'TIMESLOT') then

c-----------------------------------------------------------------------
c**   Timeslot specific stuff initialization
c     Note: Must be called AFTER the OBSPROC init to get the
c     proper NMDI in effect

         NUM_TIME_SLOTS = 1

         min_year = 1970
         TIME_INIT_YYYYMMDD = min_year * 1 00 00 + 0101
         TIME_INIT_HHMMSS   = 000000
         TIME_DELTA_4DVAR = 0

         BACKWARD_TIME = NMDI
         FORWARD_TIME  = NMDI

         TIME_SLOT_YYYYMMDD(:) = TIME_INIT_YYYYMMDD
         TIME_SLOT_HHMMSS(:)   = TIME_INIT_HHMMSS
         TIME_SLOT_DATALEN(:)  = NMDI
         TIME_SLOT_NOBS(:)     = NMDI
         TIME_SLOT_WEIGHT(:)   = NMDI
         TIME_SLOT_PART_CORNERS(:,:) = NMDI

         if (ALLOCATED(PER_TSLOT_OBSTYPE_LOCAL)) then
            PER_TSLOT_OBSTYPE_LOCAL(:,:) = NMDI
         endif

      else if (CDNAME == 'SORT') then
         
c-----------------------------------------------------------------------
c**   SORT-specific stuff

         SORT_DATA= .FALSE.
         COLLECT_NODE = -1

         WRITE_IFS = .TRUE.
         IFS_FILE = 'obs_boxes'

         WRITE_MAP = .FALSE.
         MAP_FILE = 'obs_map_T=%t.ps'
         PS_MACROS(1) = 'ps_header'
         PS_MACROS(2) = 'ps_coast'

      else if (CDNAME == 'MATCHUP') then
         
c-----------------------------------------------------------------------
c**   MATCHUP-specific stuff

         MATCHUP_DATA = .FALSE.

      else if (CDNAME == 'BUFRSORT') then
         
c-----------------------------------------------------------------------
c**   BUFRSORT-specific stuff

         SORT_DATA= .FALSE.
         COLLECT_NODE = -1

         WRITE_IFS = .TRUE.
         IFS_FILE = 'obs_boxes'

         WRITE_MAP = .FALSE.
         MAP_FILE = 'obs_map_T=%t.ps'
         PS_MACROS(1) = 'ps_header'
         PS_MACROS(2) = 'ps_coast'

      else if (CDNAME == 'SIZEOF') then

c-----------------------------------------------------------------------
c**   Get storage size (in bytes) of the basic data types used
c     mainly in the message passing
c
c     A note for Digital Alpha users: compile with "-assume byterecl"
c

         some_int4 = 0
         inquire(iolength=sizeof_int4) some_int4
         some_int = 0
         inquire(iolength=sizeof_int) some_int
         some_real = 0
         inquire(iolength=sizeof_real) some_real
         some_dp = 0
         inquire(iolength=sizeof_dp) some_dp
         some_logical = .FALSE.
         inquire(iolength=sizeof_logical) some_logical

         write(log_io,*)'!!! Integer(4)   storage size (in bytes): ',
     $        sizeof_int4
         write(log_io,*)'!!! Integer      storage size (in bytes): ',
     $        sizeof_int
         write(log_io,*)'!!! Real         storage size (in bytes): ',
     $        sizeof_real
         write(log_io,*)'!!! Double prec. storage size (in bytes): ',
     $        sizeof_dp
         write(log_io,*)'!!! Logical      storage size (in bytes): ',
     $        sizeof_logical

c-----------------------------------------------------------------------
c**   Set up pointers to CMA- and BUFR-structures
c     Initialize all the necessary internal tables used in OBSPROC

      else if (CDNAME == 'OBSPROC') then

         LL_read_namelist = .FALSE.
         call SUNUMC(log_io, LL_read_namelist) ! From OBSPROC

         call SETCOMBU(log_io)                 ! From OBSPROC

         call SUBUOCTP(log_io)                 ! From OBSPROC

         call SETBUFR(log_io)                  ! From OBSPROC

         IBIGVALU = 0
         ISPEEDUP = 0
         INEWKEY  = 0
         call BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY) ! From EMOSLIB

         call SETCOMCM(log_io)                 ! From OBSPROC

         call SUCMA(INCREMENTAL_RUN, CANARI_RUN, NMDI) ! From OBSPROC

         call SUCMOCTP(log_io)                 ! From OBSPROC

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for SORT

      else if (CDNAME == 'SORT_RUN') then

         jp_key_maxkey     = 7

         jp_key_lat        = 1
         jp_key_ptr        = jp_key_lat
         jp_key_lon        = 2
         jp_key_len        = jp_key_lon
         jp_key_seqno      = 3
         jp_key_proc       = 4
         jp_key_owner_proc = jp_key_proc
         jp_key_wt         = jp_key_proc
         jp_key_time       = 5
         jp_key_dest_proc  = jp_key_time
         jp_key_j          = 6
         jp_key_obstype    = 7
         jp_key_obs_subtype= jp_key_obstype

         if (TIMECLUSTER_CHECK) then
            jp_key_statid_part1 = jp_key_maxkey + 1
            jp_key_statid_part2 = jp_key_maxkey + 2
            jp_key_maxkey = jp_key_maxkey + 2
         else
            jp_key_statid_part1 = -1
            jp_key_statid_part2 = -1
         endif

         write(log_io,*)'!!! jp_key_maxkey      =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_lat         =',jp_key_lat        
         write(log_io,*)'!!! jp_key_ptr         =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_lon         =',jp_key_lon        
         write(log_io,*)'!!! jp_key_len         =',jp_key_len        
         write(log_io,*)'!!! jp_key_seqno       =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_proc        =',jp_key_proc       
         write(log_io,*)'!!! jp_key_wt          =',jp_key_wt         
         write(log_io,*)'!!! jp_key_owner_proc  =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_time        =',jp_key_time       
         write(log_io,*)'!!! jp_key_dest_proc   =',jp_key_dest_proc  
         write(log_io,*)'!!! jp_key_j           =',jp_key_j          
         write(log_io,*)'!!! jp_key_obstype     =',jp_key_obstype    
         write(log_io,*)'!!! jp_key_obs_subtype =',jp_key_obs_subtype    
         write(log_io,*)'!!! jp_key_statid_part1=',jp_key_statid_part1
         write(log_io,*)'!!! jp_key_statid_part2=',jp_key_statid_part2
         
         LL_allocate = .TRUE.

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for MATCHUP

      else if (CDNAME == 'MATCHUP_RUN') then

         jp_key_maxkey     = 5

         jp_key_seqno      = 1
         jp_key_ptr        = 2
         jp_key_len        = 3
         jp_key_owner_proc = 4
         jp_key_dest_proc  = 5
         
         write(log_io,*)'!!! jp_key_maxkey     =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_seqno      =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_ptr        =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_len        =',jp_key_len        
         write(log_io,*)'!!! jp_key_owner_proc =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_dest_proc  =',jp_key_dest_proc  

c..   The following has to be set to maximum possible value because
c     we don't know in advance what the size will be before
c     the CMA/DDR#1 timeslot data section(s) are read in.

         NUM_TIME_SLOTS = MAXTIME_SLOTS

         write(log_io,*)'!!! New NUM_TIME_SLOTS=',NUM_TIME_SLOTS

         LL_allocate = .TRUE.

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for BUFRSORT

      else if (CDNAME == 'BUFRSORT_RUN') then

         jp_key_maxkey     = 7

         jp_key_lat        = 1
         jp_key_ptr        = jp_key_lat
         jp_key_lon        = 2
         jp_key_len        = jp_key_lon
         jp_key_seqno      = 3
         jp_key_proc       = 4
         jp_key_owner_proc = jp_key_proc
         jp_key_wt         = jp_key_proc
         jp_key_time       = 5
         jp_key_dest_proc  = jp_key_time
         jp_key_j          = 6
         jp_key_obstype    = 7
         jp_key_obs_subtype= jp_key_obstype

         write(log_io,*)'!!! jp_key_maxkey     =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_lat        =',jp_key_lat        
         write(log_io,*)'!!! jp_key_ptr        =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_lon        =',jp_key_lon        
         write(log_io,*)'!!! jp_key_len        =',jp_key_len        
         write(log_io,*)'!!! jp_key_seqno      =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_proc       =',jp_key_proc       
         write(log_io,*)'!!! jp_key_wt         =',jp_key_wt         
         write(log_io,*)'!!! jp_key_owner_proc =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_time       =',jp_key_time       
         write(log_io,*)'!!! jp_key_dest_proc  =',jp_key_dest_proc  
         write(log_io,*)'!!! jp_key_j          =',jp_key_j          
         write(log_io,*)'!!! jp_key_obstype    =',jp_key_obstype    
         write(log_io,*)'!!! jp_key_obs_subtype=',jp_key_obs_subtype    
         
         NUM_TIME_SLOTS = 1

         write(log_io,*)'!!! New NUM_TIME_SLOTS=',NUM_TIME_SLOTS

         LL_allocate = .TRUE.

c-----------------------------------------------------------------------
c**   Weight function

      else if (CDNAME == 'WT') then

c--   No. 100 became default on June 8, 1997 by S.Saarinen
c        CWTLABEL  = 'Default weighting function'
c        NWTMETHOD = 0
         CWTLABEL  = 'Weighting per observation type'
         NWTMETHOD = DEFWTMETHOD

         NWTPARAM  = 0
         NWT       = 0
         NWTELEMS  = NWT * NWTPARAM
         WTSCALING = 1.0D0
         WTLIST(:) = 0
         NWT1      = 0
         NWT2      = 0
         LWTMETH(:) = .FALSE.
         LWTINDEP   = .FALSE.
         LWTMETH(0) = .TRUE.
         LWTMETH(1) = .TRUE.
         LWTMETH(2) = .TRUE.
         LWTMETH(3) = .TRUE.
         LWTMETH(4) = .TRUE.
         LWTMETH(5) = .TRUE.
         LWTMETH(100) = .TRUE.
         LWTMETH(101) = .TRUE.
         LWTMETH(102) = .TRUE.
         LWTMETH(103) = .TRUE.
         LWTMETH(104) = .TRUE.
         LWTMETH(105) = .TRUE.

c-----------------------------------------------------------------------
c**   Deallocate some memory

      else if (CDNAME == 'DEALLOCATE') then

         if (ALLOCATED(PER_PROC)) then
            call memory_usage(log_io,'PER_PROC',
     $           -size(PER_PROC),sizeof_int)
            DEALLOCATE(PER_PROC)
         endif

         if (ALLOCATED(PER_TSLOT)) then
            call memory_usage(log_io,'PER_TSLOT',
     $           -size(PER_TSLOT),sizeof_int)
            DEALLOCATE(PER_TSLOT)
         endif

         if (ALLOCATED(PER_TSLOT_OBSTYPE)) then
            call memory_usage(log_io,'PER_TSLOT_OBSTYPE',
     $           -size(PER_TSLOT_OBSTYPE),sizeof_int)
            DEALLOCATE(PER_TSLOT_OBSTYPE)
         endif

         if (ALLOCATED(PER_TSLOT_OBSTYPE_LOCAL)) then
            call memory_usage(log_io,'PER_TSLOT_OBSTYPE_LOCAL',
     $           -size(PER_TSLOT_OBSTYPE_LOCAL),sizeof_int)
            DEALLOCATE(PER_TSLOT_OBSTYPE_LOCAL)
         endif

         if (ALLOCATED(WT1)) then
            call memory_usage(log_io,'WT1',
     $           -size(WT1),sizeof_int)
            DEALLOCATE(WT1)
            NWT1 = 0
         endif

         if (ALLOCATED(WT2)) then
            call memory_usage(log_io,'WT2',
     $           -size(WT2),sizeof_real)
            DEALLOCATE(WT2)
            NWT2 = 0
         endif

      endif

c-----------------------------------------------------------------------
c**   Allocate memory for couple of work arrays and remove
c     that burden from the main-stream routines 
c     MAPSORT, MATCHUP and BUFRSORT

      if (LL_allocate) then

         ALLOCATE(PER_PROC(2,nproc))

         call ALLOCATE_MSG(log_io,
     $        'PER_PROC',sizeof_int,
     $        size(PER_PROC), shape(PER_PROC))

         ALLOCATE(PER_TSLOT(2,NUM_TIME_SLOTS))

         call ALLOCATE_MSG(log_io,
     $        'PER_TSLOT', sizeof_int,
     $        size(PER_TSLOT), shape(PER_TSLOT))

         if (RUN_TYPE == 0) then
            ALLOCATE(PER_TSLOT_OBSTYPE(
     $           min_obstype_bufr:max_obstype_bufr,NUM_TIME_SLOTS))
         else
            ALLOCATE(PER_TSLOT_OBSTYPE(
     $           min_obstype:max_obstype,NUM_TIME_SLOTS))
         endif

         call ALLOCATE_MSG(log_io,
     $        'PER_TSLOT_OBSTYPE', sizeof_int,
     $        size(PER_TSLOT_OBSTYPE), 
     $        shape(PER_TSLOT_OBSTYPE))

         if (RUN_TYPE == 0) then
            ALLOCATE(PER_TSLOT_OBSTYPE_LOCAL(
     $           min_obstype_bufr:max_obstype_bufr,NUM_TIME_SLOTS))
         else
            ALLOCATE(PER_TSLOT_OBSTYPE_LOCAL(
     $           min_obstype:max_obstype,NUM_TIME_SLOTS))
         endif

         call ALLOCATE_MSG(log_io,
     $        'PER_TSLOT_OBSTYPE_LOCAL', sizeof_int,
     $        size(PER_TSLOT_OBSTYPE_LOCAL), 
     $        shape(PER_TSLOT_OBSTYPE_LOCAL))

      endif

      END SUBROUTINE init_common
