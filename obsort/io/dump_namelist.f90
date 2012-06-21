      SUBROUTINE dump_namelist(log_io, CDNAME)
      USE PARCONST , ONLY : MAXFILES
      USE YOMSTDIN
      USE YOMPARALLEL
      USE YOMWT
      USE yomvirt

      implicit none
      integer, intent(in)                 :: log_io
      character*(*), intent(in), optional :: CDNAME
! === END OF INTERFACE BLOCK ===

#include "namstdin.h"
#include "namsort.h"
#include "nammatchup.h"
#include "namwt.h"

      integer max_name_list, j, j1, j2, i
      parameter (max_name_list = 4)
      character*32 name_list(max_name_list)
      character*64 fmt4002

      write(log_io,'(/,1x,a)')'DUMP_NAMELIST: Begin ...'
      
      name_list(1) = 'NAM_STDIN'
      name_list(2) = 'NAM_SORT'
      name_list(3) = 'NAM_MATCHUP'
      name_list(4) = 'NAM_WT'

      j1 = 1
      j2 = max_name_list

      if (present(CDNAME)) then
            write(log_io,*)
     $           '   Namelist "'//CDNAME//'"'
         j1 = 0
         j2 = 0
         do j=1,max_name_list
            if (CDNAME == name_list(j)) then
               j1 = j
               j2 = j
               exit             ! do j=1,max_name_list
            endif
         enddo
         if (j1 == 0) then
            write(log_io,*)
     $           '   Namelist "'//CDNAME//'" not found'
            goto 9999
         endif
      endif
         
      do j=j1,j2
         if (j == 1) then
c--         write(log_io, NML=NAM_STDIN)
            write(log_io,1001)
     $           RUN_TYPE,         
     $           nproc, NPROCA, NPROCB,
     $           myproc, myprocA, myprocB,
     $           NIN5, NULOUT, NOUT6,
     $           trim(LOG_FILE), trim(NMLFILE),
     $           USE_NEWCMAIO, USE_NEWBUFRIO,
     $           SYNC_WRITE, SYNC_READ,
     $           WRITE_ZERO_BUFR

 1001       format(
     $             10x,'RUN TYPE NUMBER            (RUN_TYPE) : ',i5
     $           ,/10x,'NO. OF PROCESSORS             (nproc) : ',i5
     $           ,/10x,'NO. OF PROCESSORS IN LAT-dir (NPROCA) : ',i5
     $           ,/10x,'NO. OF PROCESSORS IN LON-dir (NPROCB) : ',i5
     $           ,/10x,'MY IFS PROC-id               (myproc) : ',i5
     $           ,/10x,'MY IFS PROC-id IN LAT-dir   (myprocA) : ',i5
     $           ,/10x,'MY IFS PROC-id IN LON-dir   (myprocB) : ',i5
     $           ,/10x,' STDIN FORTRAN-INPUT  UNIT     (NIN5) : ',i5
     $           ,/10x,'STDERR FORTRAN-OUTPUT UNIT   (NULOUT) : ',i5
     $           ,/10x,'STDOUT FORTRAN-OUTPUT UNIT    (NOUT6) : ',i5
     $           ,/10x,'STDOUT LOG. FILE NAME      (LOG_FILE) : ',A
     $           ,/10x,'NAMELIST FILE NAME          (NMLFILE) : ',A
     $           ,/10x,'USE NEW CMA I/O-lib    (USE_NEWCMAIO) : ',L5
     $           ,/10x,'USE NEW BUFR I/O-lib  (USE_NEWBUFRIO) : ',L5
     $           ,/10x,'SYNCHR. CMA/BUFR WRITE   (SYNC_WRITE) : ',L5
     $           ,/10x,'SYNCHR. CMA/BUFR READ     (SYNC_READ) : ',L5
     $           ,/10x,'ZERO LENGTH BUFRs ARE WRITTEN IN BUFRSORT'
     $           ,/10x,'                    (WRITE_ZERO_BUFR) : ',L5
     $           )

            write(log_io,10015)
     $           MAX_MSGLEN, MAX_MSGLAG, NTREE,         
     $           LBARRIER, LMERGE

10015       format(
     $             10x,'MAX. MSG. LENGTH, BYTES  (MAX_MSGLEN) : ',i12
     $           ,/10x,'MAX. (RECV vs. SEND) LAG (MAX_MSGLAG) : ',i5
     $           ,/10x,'NO. OF LEAFS IN COMM. TREE    (NTREE) : ',i5
     $           ,/10x,'SYNCHRONIZATION IN SHUFFLE (LBARRIER) : ',L5
     $           ,/10x,'MERGE METHOD FOR OBS. TABLES (LMERGE) : ',L5
     $           )

            if (allocated(myrrpe)) then
               write(log_io,10016)
     $              is_virtual, forced_virtual,
     $              vnproc, vnprocA, vnprocB, nrrpes, myrrpe(:)
            else
               write(log_io,10016)
     $              is_virtual,
     $              vnproc, vnprocA, vnprocB, nrrpes
            endif

10016       format(
     $             10x,'VIRTUAL PE HANDLING FLAG (IS_VIRTUAL) : ',L5
     $           ,/10x,'  ... ENFORCING FLAG (FORCED_VIRTUAL) : ',L5
     $           ,/10x,'VIRTUAL NO. OF PROCESSORS    (VNPROC) : ',i5
     $           ,/10x,'VIRT. NO. OF PROCS, LAT-dir (VNPROCA) : ',i5
     $           ,/10x,'VIRT. NO. OF PROCS, LON-dir (VNPROCB) : ',i5
     $           ,/10x,'NO. OF "round-robin" MYPROCS (NRRPES) : ',i5,:
     $           ,/10x,'"Round-robin" PROCESSOR(s)   (MYRRPE) : ',4i5,:,
     $           /(10x,'                                        ',4i5))
                             
            write(log_io,1002)
     $           NUM_TIME_SLOTS,
     $           TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS,
     $           TIME_DELTA_4DVAR,
     $           TIMERANGE_CHECK,
     $           BACKWARD_TIME, FORWARD_TIME,
     $           SYNC_TIMESLOTS
 
 1002       format(
     $             10x,'NO. OF TIME SLOTS    (NUM_TIME_SLOTS) : ',i5
     $           ,/10x,'      START DATE (TIME_INIT_YYYYMMDD) : ',i12.8
     $           ,/10x,'      START TIME   (TIME_INIT_HHMMSS) : ',i12.6
     $           ,/10x,'DELTATIME IN MINS. (TIME_DELTA_4DVAR) : ',i5
     $           ,/10x,'CHK. OBS. TIMERANGE (TIMERANGE_CHECK) : ',L5
     $           ,/10x,'BACKWARD TIME MARGIN  (BACKWARD_TIME) : ',i12
     $           ,/10x,'FORWARD  TIME MARGIN   (FORWARD_TIME) : ',i12
     $           ,/10x,'TIMESLOTSYNC ENABLED (SYNC_TIMESLOTS) : ',L5
     $           )

            write(log_io,1003)
     $           DUPLICATE_CHECK, CLUSTER_CHECK,
     $           CLUSTER_TOL, TIMECLUSTER_CHECK,
     $           SHUFFLE_CMA, SHUFFLE_BUFR,
     $           OUT_OF_CORE_ECMA,
     $           MAX_IOBUFLEN,
     $           PRINT_NFIRST_OBS

 1003       format(
     $             10x,'CHK. DUPL. SEQNOS   (DUPLICATE_CHECK) : ',L5
     $           ,/10x,'SPATIALLY CLUSTERED OBS. GO INTO THE SAME PROC.'
     $           ,/10x,'                      (CLUSTER_CHECK) : ',L5
     $           ,/10x,'TOLERANCE FOR THE SPATIAL CLUSTER CHECKING'
     $           ,/10x,'      IN MICRODEGREES   (CLUSTER_TOL) : ',i12
     $           ,/10x,'TIMECLUSTER CHECK (TIMECLUSTER_CHECK) : ',L5
     $           ,/10x,'SHUFFLE CMA-DATA        (SHUFFLE_CMA) : ',L5
     $           ,/10x,'SHUFFLE BUFR-DATA      (SHUFFLE_BUFR) : ',L5
     $           ,/10x,'OUT-OF-CORE SCHEME FOR ECMA-FILE IN MATCHUP'
     $           ,/10x,'                   (OUT_OF_CORE_ECMA) : ',L5
     $           ,/10x,'MAX. I/O-BUFFER LEN. IN MATCHUP FOR'
     $           ,/10x,'    OUT-OF-CORE SCHEME (MAX_IOBUFLEN) : ',i12
     $           ,/10x,'NO. OF FIRST OBS. ; A DEBUG INFO TO BE PRINTED'
     $           ,/10x,'                   (PRINT_NFIRST_OBS) : ',i12
     $           ,/10x,'     0 : No debug info will be printed'
     $           ,/10x,' N > 0 : "N" first from the internal OBS-tables'
     $           ,/10x,'    -1 : Full output of the internal OBS-tables'
     $           )

            write(log_io,1004)
     $           VERIFY_RUN,
     $           INCREMENTAL_RUN, CANARI_RUN,
     $           OBSMAP_WRITE, OBSMAP_READ,
     $           trim(OBSMAP_INPUT), trim(OBSMAP_OUTPUT)

 1004       format(
     $             10x,'              VERIFY RUN (VERIFY_RUN) : ',L5
     $           ,/10X,'INCREMENTAL RUN FLAG (INCREMENTAL_RUN): ',L5
     $           ,/10X,'         CANARI RUN FLAG  (CANARI_RUN): ',L5
     $           ,/10X,'WRITE OBSERVATION TABLE (OBSMAP_WRITE): ',L5
     $           ,/10X,' READ OBSERVATION TABLE  (OBSMAP_READ): ',L5
     $           ,/10x,'   OBSMAP-OUTPUT FILE (OBSMAP_OUTPUT) : ',A
     $           ,/10x,'     OBSMAP-INPUT FILE (OBSMAP_INPUT) : ',A
     $           )

c234567890c234567890c234567890c234567890c234567890c234567890c234567890--

            write(log_io,1010) MAXFILES
 1010       format(
     $             10x,'COMPILE-TIME NO. OF FILES  (MAXFILES) : ',i5)

            write(log_io,1011) NUM_INPUT_FILES
            if (NUM_INPUT_FILES > 0) then
               write(log_io,10111)
     $              (trim(CMA_INPUT(i)),
     $              i=1,max(0,min(MAXFILES,NUM_INPUT_FILES)))
               write(log_io,10112)
     $              (trim(BUFR_INPUT(i)),
     $              i=1,max(0,min(MAXFILES,NUM_INPUT_FILES)))
            endif

 1011       format(
     $             10x,'NO. OF INPUT FILES  (NUM_INPUT_FILES) : ',i5)
10111       format(
     $             10x,'  CMA-INPUT FILES FOLLOW  (CMA_INPUT) : '
     $           /(15x,A))
10112       format(
     $             10x,' BUFR-INPUT FILES FOLLOW (BUFR_INPUT) : '
     $           /(15x,A))

            write(log_io,1012) NUM_OUTPUT_FILES
            if (NUM_OUTPUT_FILES > 0) then
               write(log_io,10121)
     $              (trim(CMA_OUTPUT(i)), 
     $              i=1,max(0,min(MAXFILES,NUM_OUTPUT_FILES)))
               write(log_io,10122)
     $              (trim(BUFR_OUTPUT(i)),
     $              i=1,max(0,min(MAXFILES,NUM_OUTPUT_FILES)))
            endif

 1012       format(
     $             10x,'NO. OF OUTPUT FILES(NUM_OUTPUT_FILES) : ',i5)
10121       format(
     $             10x,'CMA-OUTPUT FILES FOLLOW  (CMA_OUTPUT) : '
     $           /(15x,A))
10122       format(
     $             10x,'BUFR-OUTPUT FILES FOLLOW(BUFR_OUTPUT) : '
     $           /(15x,A))

         elseif (j==2) then
c--         write(log_io, NML=NAM_SORT)
            write(log_io,2001)
     $           SORT_DATA,
     $           COLLECT_NODE,
     $           WRITE_IFS,
     $           trim(IFS_FILE),
     $           WRITE_MAP,
     $           trim(MAP_FILE),
     $           (trim(PS_MACROS(i)),i=1,size(PS_MACROS))

 2001       format(
     $             10x,'PERFORM SORTING OF DATA  (SORT_DATA)  : ',L5
     $           ,/10x,'COLLECT DATA TO NODE# (COLLECT_NODE)  : ',i5
     $           ,/10x,'      -1 : all NODEs receive data'
     $           ,/10x,'   N > 0 : only NODE "N" receives data'
     $           ,/10x,'WRITE OBS. DISTR. INFO   (WRITE_IFS)  : ',L5
     $           ,/10x,'  THE NAME OF THE FILE    (IFS_FILE)  : ',A
     $           ,/10x,'WRITE PS-FILE FOR xpsview (WRITE_MAP) : ',L5
     $           ,/10x,'  THE NAME OF PS-FILE      (MAP_FILE) : ',A
     $           ,/10x,'  SOME PS-MACROFILES USED (PS_MACROS) : '
     $           ,/(15x,A))

         elseif (j==3) then
c--         write(log_io, NML=NAM_MATCHUP)
            write(log_io,3001)
     $           MATCHUP_DATA,
     $           FINTRAJ_ECMA

 3001       format(
     $             10x,'PERFORM MATCHUP OF DATA (MATCHUP_DATA) : ',L5
     $           ,/10x,'Ecma USED IN FINAL TRAJ (FINTRAJ_ECMA) : ',L5
     $           )

         elseif (j==4) then
c--         write(log_io, NML=NAM_WT)
            write(log_io,4001)
     $           trim(CWTLABEL),
     $           NWTMETHOD,
     $           LWTREMAP,
     $           NWTPARAM,
     $           NWT,
     $           WTSCALING
            write(fmt4002,'("((10x,",i1,"f15.6))")') 
     $           max(1,min(NWTPARAM,9))
            write(log_io,fmt=fmt4002)
     $           WTLIST(1:max(0,min(NWT * NWTPARAM,size(WTLIST))))

 4001       format(
     $             10x,'WEIGHT FUNC. LABEL        (CWTLABEL) : '
     $           ,/15x,'"',A,'"'
     $           ,/10x,'WEIGHTING METHOD         (NWTMETHOD) : ',i5
     $           ,/10x,'RE-MAP OBS. AFTER SORT ?  (LWTREMAP) : ',L5
     $           ,/10x,'NO. OF PARAMS. PER WEIGHT (NWTPARAM) : ',i5
     $           ,/10x,'NO. OF WEIGHTS                 (NWT) : ',i5
     $           ,/10x,'WEIGHT SCALING FACTOR    (WTSCALING) : ',f15.6
     $           ,:
     $           ,/10x,'LIST OF THE GIVEN WEIGHTS            : ')

         endif
      enddo

 9999 continue

      write(log_io,'(1x,a)')'DUMP_NAMELIST: End.'

      END SUBROUTINE dump_namelist



