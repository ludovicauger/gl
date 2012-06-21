      SUBROUTINE init_common(log_io, CDNAME)


      USE PARCONST , ONLY : MIN_MSGLEN,MAXTIME_SLOTS,MIN_OBSTYPE,
     &            MIN_OBSTYPE_BUFR,MAX_OBSTYPE_BUFR,DEFWTMETHOD,
     &            JP_BIGNUM
      USE YOMSTDIN
      USE YOMWT
      USE YOMSIZEOF
      USE YOMKEYS
      USE YOMPARALLEL
      USE YOMPER
      USE YOMSEQNO
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMNUMC  , ONLY : NMDI
      USE yomvirt
      USE yomobsmap
      USE strhandler, only : toupper

      implicit none
      integer, intent(in)       :: log_io
      character*(*), intent(in) :: CDNAME
! === END OF INTERFACE BLOCK ===

      integer  mpe_myrank, mpe_nproc
      external mpe_myrank, mpe_nproc


      INTERFACE
#include "allocate_msg.h"
#include "memory_usage.h"
      END INTERFACE

      integer, parameter :: max_obstype    = JPMXOTP

      integer j, k, ilen, itmp
      integer IBIGVALU,IBIGVALUE,ISPEEDUP,INEWKEY
      integer IDUMMY1 ,IDUMMY2  ,IDUMMY3 ,IDUMMY4
      logical LL_allocate, LL_read_namelist

      character(len=len(CDNAME)) CLNAME

#include "physproc.h"

      CLNAME = CDNAME
      call toupper(CLNAME)

      LL_allocate = .FALSE.

      if (log_io >= 0) write(log_io,*)'INIT_COMMON: '//CLNAME//' ...'

      if (CLNAME == 'STDIN_DEFAULTS') then

c-----------------------------------------------------------------------
c**   Defaults before the very first NAMELIST-read from "fort.4"

c        LOG_FILE = 'logfile.%p'
c        call util_cgetenv('PARALLEL_LOGFILE','logfile.%p',
c    $                     LOG_FILE,ilen)
         call util_cgetenv('PARALLEL_LOGFILE','-',
     $                     LOG_FILE,ilen)
         NMLFILE  = 'fort.4'
         NULOUT   = 0
         NIN5     = 5
         NOUT6    = 6

         L_CMP_SEQNO_LIST   = .FALSE.
         NUM_CMP_SEQNO_LIST = 0

      else if (CLNAME == 'PARPROC') then

c-----------------------------------------------------------------------
c**   Minimum initialization for parallel processing

         if (.not. INIT_PARPROC) then
            MYPROC = MPE_MYRANK()
            NPROC  = MPE_NPROC()
            COMMUNICATOR = 0
            NTREE = 2
            INIT_PARPROC = .TRUE.
         endif

      else if (CLNAME == 'STDIN') then

c-----------------------------------------------------------------------
c**   General defaults

         RUN_TYPE = 0

         VERIFY_RUN = .FALSE.
         DUPLICATE_CHECK = .TRUE.
         TIMERANGE_CHECK = .TRUE.
         CLUSTER_CHECK = .TRUE.
         TIMECLUSTER_CHECK = .FALSE.

c--   Proper defaults to be passed to the SUCMA in the very first go
c**   Note: These two lines have been made obsolete on 3/8/98 by Sami Saarinen
c     because of apparent problems in ARPEGE/CANARI/OBSORT section
c     Instead, the "factory defaults" in yomstdin.F have been introduced.
c         INCREMENTAL_RUN = .TRUE.
c         CANARI_RUN = .FALSE.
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

         USE_NEWCMAIO  = .TRUE.
         USE_NEWBUFRIO = .FALSE.

         SYNC_WRITE = .TRUE.
         SYNC_READ  = .TRUE.

         obsmap_write = .FALSE.
         obsmap_read  = .FALSE.

         OBSMAP_INPUT = 'OBSMAP_INPUT'
         OBSMAP_OUTPUT = 'OBSMAP_OUTPUT'

         WRITE_ZERO_BUFR = .TRUE.

      else if (CLNAME == 'TIMESLOT_PHASE#1') then

c-----------------------------------------------------------------------
c**   Timeslot specific stuff initialization, Phase#1 : Static stuff
c     Note: Must be called AFTER the OBSPROC init to get
c           a correct NMDI assigned

         NUM_TIME_SLOTS = 1

         SYNC_TIMESLOTS = .TRUE.

         min_year = 1970
         TIME_INIT_YYYYMMDD = min_year * 1 00 00 + 0101
         TIME_INIT_HHMMSS   = 000000
         TIME_DELTA_4DVAR = 0

         BACKWARD_TIME = NMDI
         FORWARD_TIME  = NMDI

         TIME_SLOT_YYYYMMDD(:) = TIME_INIT_YYYYMMDD
         TIME_SLOT_HHMMSS(:)   = TIME_INIT_HHMMSS
         TIME_SLOT_WEIGHT(:)   = NMDI
         TIME_SLOT_PART_CORNERS(:,:) = NMDI

         if (ALLOCATED(PER_TSLOT_OBSTYPE_LOCAL)) then
            PER_TSLOT_OBSTYPE_LOCAL(:,:) = NMDI
         endif

      else if (CLNAME == 'TIMESLOT_PHASE#2') then

c-----------------------------------------------------------------------
c**   Timeslot specific stuff initialization, Phase#2 : Dynamic stuff
c     Note: Must be allocated AFTER the VPROC_PHASE#2 to get a correct
c           VNPROC assigned

         if (allocated(TIME_SLOT_DATALEN)) then
            call memory_usage(log_io,'TIME_SLOT_DATALEN',
     $           -size(TIME_SLOT_DATALEN),sizeof_int)
            deallocate(TIME_SLOT_DATALEN)
         endif

         if (allocated(TIME_SLOT_NOBS   )) then
            call memory_usage(log_io,'TIME_SLOT_NOBS',
     $           -size(TIME_SLOT_NOBS),sizeof_int)
            deallocate(TIME_SLOT_NOBS   )
         endif

         allocate(TIME_SLOT_DATALEN(vnproc, NUM_TIME_SLOTS))
         call ALLOCATE_MSG(log_io,
     $        'TIME_SLOT_DATALEN', sizeof_int,
     $        size(TIME_SLOT_DATALEN), 
     $        shape(TIME_SLOT_DATALEN))

         allocate(TIME_SLOT_NOBS   (vnproc, NUM_TIME_SLOTS))
         call ALLOCATE_MSG(log_io,
     $        'TIME_SLOT_NOBS', sizeof_int,
     $        size(TIME_SLOT_NOBS), 
     $        shape(TIME_SLOT_NOBS))

         TIME_SLOT_DATALEN(:,:)  = 0
         TIME_SLOT_NOBS(:,:)     = 0

      else if (CLNAME == 'SORT') then
         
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

      else if (CLNAME == 'MATCHUP') then
         
c-----------------------------------------------------------------------
c**   MATCHUP-specific stuff

         MATCHUP_DATA = .FALSE.
         FINTRAJ_ECMA = .FALSE.

      else if (CLNAME == 'BUFRSORT') then
         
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

      else if (CLNAME == 'SIZEOF') then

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

      else if (CLNAME == 'OBSPROC') then

c-----------------------------------------------------------------------
c**   Set up pointers to CMA- and BUFR-structures
c     Initialize all the necessary internal tables used in OBSPROC

         LL_read_namelist = .FALSE.
         call SUNUMC(log_io, LL_read_namelist) ! From OBSPROC

         call SETCOMBU(log_io)                 ! From OBSPROC

         call SUBUOCTP(log_io)                 ! From OBSPROC

         call SETBUFR(log_io)                  ! From OBSPROC

         IBIGVALU = 0
         ISPEEDUP = 0
         INEWKEY  = 0
         IBIGVALUE= 0
         IDUMMY1  = 0
         IDUMMY2  = 0
         IDUMMY3  = 0
         IDUMMY4  = 0
!        call BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY) ! From EMOSLIB
         call BUSET(IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE,
     &              IDUMMY1 ,IDUMMY2 ,IDUMMY3,IDUMMY4   ) ! From EMOSLIB

         call SETCOMCM(log_io)                 ! From OBSPROC

         call SUCMOCTP(log_io)                 ! From OBSPROC

         call SUCMA(INCREMENTAL_RUN, CANARI_RUN, NMDI) ! From OBSPROC

      else if (CLNAME == 'CMASORT_RUN') then

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for pure CMASORT

         if (is_virtual) obsmap_write = .TRUE.
         
         jp_key_maxkey     = 8

         jp_key_lat        = 1
         jp_key_lon        = 2
         jp_key_seqno      = 3
         jp_key_proc       = 4
         jp_key_owner_proc = jp_key_proc
         jp_key_wt         = jp_key_proc
         jp_key_time       = 5
         jp_key_dest_proc  = jp_key_time
         jp_key_ptr        = 6
         jp_key_len        = 7
         jp_key_obstype    = 8
         jp_key_obs_subtype= jp_key_obstype

         if (TIMECLUSTER_CHECK) then
            jp_key_statid_part1 = jp_key_maxkey + 1
            jp_key_statid_part2 = jp_key_maxkey + 2
            jp_key_maxkey = jp_key_maxkey + 2
         else
            jp_key_statid_part1 = -1
            jp_key_statid_part2 = -1
         endif

         jp_key_j          = -1

#ifndef FUJITSU
         write(log_io,*)'!!! jp_key_maxkey      =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_lat         =',jp_key_lat        
         write(log_io,*)'!!! jp_key_lon         =',jp_key_lon        
         write(log_io,*)'!!! jp_key_seqno       =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_proc        =',jp_key_proc       
         write(log_io,*)'!!! jp_key_wt          =',jp_key_wt         
         write(log_io,*)'!!! jp_key_owner_proc  =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_time        =',jp_key_time       
         write(log_io,*)'!!! jp_key_dest_proc   =',jp_key_dest_proc  
         write(log_io,*)'!!! jp_key_ptr         =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_len         =',jp_key_len        
         write(log_io,*)'!!! jp_key_obstype     =',jp_key_obstype    
         write(log_io,*)'!!! jp_key_obs_subtype =',jp_key_obs_subtype    
         write(log_io,*)'!!! jp_key_statid_part1=',jp_key_statid_part1
         write(log_io,*)'!!! jp_key_statid_part2=',jp_key_statid_part2
         write(log_io,*)'!!! jp_key_j           =',jp_key_j          
#endif

         LL_allocate = .TRUE.

      else if (CLNAME == 'CMA+BUFRSORT_RUN') then

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for CMA- and CMA-driven BUFRSORT

         jp_key_maxkey     = 9

         jp_key_lat        = 1
         jp_key_lon        = 2
         jp_key_seqno      = 3
         jp_key_proc       = 4
         jp_key_owner_proc = jp_key_proc
         jp_key_wt         = jp_key_proc
         jp_key_time       = 5
         jp_key_dest_proc  = jp_key_time
         jp_key_ptr        = 6
         jp_key_len        = 7
         jp_key_obstype    = 8
         jp_key_obs_subtype= jp_key_obstype
         jp_key_j          = 9

         if (TIMECLUSTER_CHECK) then
            jp_key_statid_part1 = jp_key_maxkey + 1
            jp_key_statid_part2 = jp_key_maxkey + 2
            jp_key_maxkey = jp_key_maxkey + 2
         else
            jp_key_statid_part1 = -1
            jp_key_statid_part2 = -1
         endif

#ifndef FUJITSU
         write(log_io,*)'!!! jp_key_maxkey      =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_lat         =',jp_key_lat        
         write(log_io,*)'!!! jp_key_lon         =',jp_key_lon        
         write(log_io,*)'!!! jp_key_seqno       =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_proc        =',jp_key_proc       
         write(log_io,*)'!!! jp_key_wt          =',jp_key_wt         
         write(log_io,*)'!!! jp_key_owner_proc  =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_time        =',jp_key_time       
         write(log_io,*)'!!! jp_key_dest_proc   =',jp_key_dest_proc  
         write(log_io,*)'!!! jp_key_ptr         =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_len         =',jp_key_len        
         write(log_io,*)'!!! jp_key_obstype     =',jp_key_obstype    
         write(log_io,*)'!!! jp_key_obs_subtype =',jp_key_obs_subtype    
         write(log_io,*)'!!! jp_key_statid_part1=',jp_key_statid_part1
         write(log_io,*)'!!! jp_key_statid_part2=',jp_key_statid_part2
         write(log_io,*)'!!! jp_key_j           =',jp_key_j          
#endif
         
         LL_allocate = .TRUE.

      else if (CLNAME == 'MATCHUP_RUN') then

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for MATCHUP

!         SYNC_TIMESLOTS = .TRUE.
         SYNC_TIMESLOTS = .FALSE.

         jp_key_maxkey     = 5

         jp_key_seqno      = 1
         jp_key_ptr        = 2
         jp_key_len        = 3
         jp_key_owner_proc = 4
         jp_key_dest_proc  = 5
         
#ifndef FUJITSU
         write(log_io,*)'!!! jp_key_maxkey     =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_seqno      =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_ptr        =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_len        =',jp_key_len        
         write(log_io,*)'!!! jp_key_owner_proc =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_dest_proc  =',jp_key_dest_proc 
#endif 

c..   The following has to be set to maximum possible value because
c     we don't know in advance what the size will be before
c     the CMA/DDR#1 timeslot data section(s) are read in.

         NUM_TIME_SLOTS = MAXTIME_SLOTS

         write(log_io,*)'!!! New NUM_TIME_SLOTS=',NUM_TIME_SLOTS

         LL_allocate = .TRUE.

      else if (CLNAME == 'VMATCHUP_RUN') then

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for Virtual MATCHUP (VMATCHUP)

         SYNC_TIMESLOTS = .FALSE.
         obsmap_read = .TRUE.

         jp_key_maxkey     = 5

         jp_key_seqno      = 1
         jp_key_ptr        = 2
         jp_key_len        = 3
         jp_key_owner_proc = 4
         jp_key_dest_proc  = 4
         jp_key_proc       = 5
         jp_key_obstype    = 5

         bypass_vproc_checking = .FALSE.
         
#ifndef FUJITSU
         write(log_io,*)'!!! jp_key_maxkey     =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_seqno      =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_ptr        =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_len        =',jp_key_len        
         write(log_io,*)'!!! jp_key_owner_proc =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_dest_proc  =',jp_key_dest_proc 
         write(log_io,*)'!!! jp_key_proc       =',jp_key_proc 
         write(log_io,*)'!!! jp_key_obstype    =',jp_key_proc 
#endif 

c..   The following has to be set to maximum possible value because
c     we don't know in advance what the size will be before
c     the CMA/DDR#1 timeslot data section(s) are read in.

         NUM_TIME_SLOTS = MAXTIME_SLOTS

         write(log_io,*)'!!! New NUM_TIME_SLOTS=',NUM_TIME_SLOTS

         LL_allocate = .TRUE.

      else if (CLNAME == 'BUFRSORT_RUN') then

c-----------------------------------------------------------------------
c**   Initialize jp_key_*'s for BUFRSORT

         jp_key_maxkey     = 9

         jp_key_lat        = 1
         jp_key_lon        = 2
         jp_key_seqno      = 3
         jp_key_proc       = 4
         jp_key_owner_proc = jp_key_proc
         jp_key_wt         = jp_key_proc
         jp_key_time       = 5
         jp_key_dest_proc  = jp_key_time
         jp_key_ptr        = 6
         jp_key_len        = 7
         jp_key_obstype    = 8
         jp_key_obs_subtype= jp_key_obstype
         jp_key_j          = 9

#ifndef FUJITSU
         write(log_io,*)'!!! jp_key_maxkey     =',jp_key_maxkey     
         write(log_io,*)'!!! jp_key_lat        =',jp_key_lat        
         write(log_io,*)'!!! jp_key_lon        =',jp_key_lon        
         write(log_io,*)'!!! jp_key_seqno      =',jp_key_seqno      
         write(log_io,*)'!!! jp_key_proc       =',jp_key_proc       
         write(log_io,*)'!!! jp_key_wt         =',jp_key_wt         
         write(log_io,*)'!!! jp_key_owner_proc =',jp_key_owner_proc 
         write(log_io,*)'!!! jp_key_time       =',jp_key_time       
         write(log_io,*)'!!! jp_key_dest_proc  =',jp_key_dest_proc  
         write(log_io,*)'!!! jp_key_ptr        =',jp_key_ptr        
         write(log_io,*)'!!! jp_key_len        =',jp_key_len        
         write(log_io,*)'!!! jp_key_obstype    =',jp_key_obstype    
         write(log_io,*)'!!! jp_key_obs_subtype=',jp_key_obs_subtype    
         write(log_io,*)'!!! jp_key_j          =',jp_key_j          
#endif 

         NUM_TIME_SLOTS = 1
         write(log_io,*)'!!! New NUM_TIME_SLOTS=',NUM_TIME_SLOTS

         LL_allocate = .TRUE.

      else if (CLNAME == 'WT') then

c-----------------------------------------------------------------------
c**   Weight function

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
         LWTREMAP   = .FALSE.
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
         LWTMETH(107) = .TRUE.

      else if (CLNAME == 'VPROC_PHASE#1') then

c-----------------------------------------------------------------------
c**   Initialize virtual PE handling (phase#1) : VNPROC* -values

c     Get the default VNPROCA & VNPROCB from the environment variables

         CALL util_igetenv('VNPROCA', nprocA, vnprocA) ! Default = nprocA
         CALL util_igetenv('VNPROCB', nprocB, vnprocB) ! Default = nprocB

c     Get the default FORCED_VIRTUAL value from the environment
         
         CALL util_igetenv('FORCED_VIRTUAL', 0, itmp)  ! Default = 0 (false)
         forced_virtual = (itmp /= 0)

         vnproc = vnprocA * vnprocB
         is_virtual = (
     $        forced_virtual .or.
     $        vnprocA /= nprocA .or. vnprocB /= nprocB)

      else if (CLNAME == 'VPROC_PHASE#2') then

c-----------------------------------------------------------------------
c**   Initialize virtual PE handling (phase#2) : Local "round-robin" PEs

         vnproc = vnprocA * vnprocB
         is_virtual = (
     $        forced_virtual .or.
     $        vnprocA /= nprocA .or. vnprocB /= nprocB)

         if (allocated(myrrpe)) then
            call memory_usage(log_io,'MYRRPE',
     $           -size(myrrpe),sizeof_int)
            deallocate(myrrpe)
         endif

         nrrpes = 0
         do pe=1,vnproc
            if (myproc == physproc(pe)) nrrpes = nrrpes + 1
         enddo

         allocate(myrrpe(nrrpes))
         call ALLOCATE_MSG(log_io,
     $        'MYRRPE', sizeof_int,
     $        size(myrrpe), 
     $        shape(myrrpe))

         k = 0
         do pe=1,vnproc
            if (myproc == physproc(pe)) then
               k = k + 1
               myrrpe(k) = pe
            endif
         enddo

         if (allocated(nrridx)) then
            call memory_usage(log_io,'NRRIDX',
     $           -size(nrridx),sizeof_int)
            deallocate(nrridx)
         endif

         allocate(nrridx(vnproc))
         call ALLOCATE_MSG(log_io,
     $        'NRRIDX', sizeof_int,
     $        size(nrridx), 
     $        shape(nrridx))

         nrridx(:) = jp_bignum
         do k=1,nrrpes
            pe = myrrpe(k)
            nrridx(pe) = k
         enddo

         if (allocated(is_myrrpe)) then
            call memory_usage(log_io,'IS_MYRRPE',
     $           -size(is_myrrpe),sizeof_logical)
            deallocate(is_myrrpe)
         endif

         allocate(is_myrrpe(vnproc+1))
         call ALLOCATE_MSG(log_io,
     $        'IS_MYRRPE', sizeof_logical,
     $        size(is_myrrpe), 
     $        shape(is_myrrpe))

         is_myrrpe(:) = .FALSE.
         do k=1,nrrpes
            pe = myrrpe(k)
            is_myrrpe(pe) = .TRUE.
         enddo

      else if (CLNAME == 'DEALLOCATE') then

c-----------------------------------------------------------------------
c**   Deallocate some memory

         if (allocated(myrrpe)) then
            call memory_usage(log_io,'MYRRPE',
     $           -size(myrrpe),sizeof_int)
            deallocate(myrrpe)
         endif

         if (allocated(nrridx)) then
            call memory_usage(log_io,'NRRIDX',
     $           -size(nrridx),sizeof_int)
            deallocate(nrridx)
         endif

         if (allocated(is_myrrpe)) then
            call memory_usage(log_io,'IS_MYRRPE',
     $           -size(is_myrrpe),sizeof_logical)
            deallocate(is_myrrpe)
         endif

         if (allocated(TIME_SLOT_DATALEN)) then
            call memory_usage(log_io,'TIME_SLOT_DATALEN',
     $           -size(TIME_SLOT_DATALEN),sizeof_int)
            deallocate(TIME_SLOT_DATALEN)
         endif

         if (allocated(TIME_SLOT_NOBS   )) then
            call memory_usage(log_io,'TIME_SLOT_NOBS',
     $           -size(TIME_SLOT_NOBS),sizeof_int)
            deallocate(TIME_SLOT_NOBS   )
         endif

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

      if (LL_allocate) then

c-----------------------------------------------------------------------
c**   Allocate memory for couple of work arrays and remove
c     that burden from the main-stream routines 
c     MAPSORT, MATCHUP and BUFRSORT

         ALLOCATE(PER_PROC(2,vnproc))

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
