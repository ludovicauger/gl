      SUBROUTINE setup_obsort(
     I     LD_open_logfile, LD_lib_option, LD_parallel_proc,
     B     klog_io, CD_logfile,
     B     kprocA, kprocB,
     O     kmyproc, kproc, kcommunicator,
     O     kerror_code)



      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMPARALLEL, ONLY : MYPROC   ,MYPROCA  ,MYPROCB  ,NPROC    ,
     &            COMMUNICATOR,NPROCA   ,NPROCB   ,MAX_MSGLEN,
     &            MAX_MSGLAG,NTREE    ,LBARRIER ,LMERGE
      USE YOMSTDIN , ONLY : NULOUT   ,NIN5     ,NOUT6    ,RUN_TYPE ,
     &            VERIFY_RUN,DUPLICATE_CHECK,TIMERANGE_CHECK,
     &            CLUSTER_CHECK,TIMECLUSTER_CHECK,OUT_OF_CORE_ECMA,
     &            SHUFFLE_CMA,SHUFFLE_BUFR,INCREMENTAL_RUN,CANARI_RUN,
     &            MAX_IOBUFLEN,NUM_INPUT_FILES,NUM_OUTPUT_FILES,
     &            NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,
     &            TIME_DELTA_4DVAR,PRINT_NFIRST_OBS,BACKWARD_TIME,
     &            FORWARD_TIME,LOG_FILE ,NMLFILE  ,CMA_INPUT,BUFR_INPUT,
     &            CMA_OUTPUT,BUFR_OUTPUT, CLUSTER_TOL
      USE YOMIOD   , ONLY : NOUT     ,NAMLIS   ,NSTDERR


      implicit none

      logical, intent(in)    :: LD_open_logfile
      logical, intent(in)    :: LD_lib_option, LD_parallel_proc
      integer, intent(inout) :: kprocA, kprocB, klog_io
      character*(*), intent(inout) :: CD_logfile
      integer, intent(out)   :: kmyproc, kproc, kcommunicator
      integer, intent(out)   :: kerror_code
! === END OF INTERFACE BLOCK ===

#include "namstdin.h"


      INTERFACE
#include "posnam3.h"
#include "endrun.h"
#include "init_common.h"
#include "read_namelist.h"
#include "check_namelist.h"
#include "memory_usage.h"
#include "expand_string.h"
#include "get_freeunit.h"
#include "wtfunc_obsort.h"
      END INTERFACE

      integer log_io, error_code
      logical LL_mpptrace
      character(len=MAXFILENAME_LEN) filename(1)
      character(len=MAXFILENAME_LEN) namelists_to_read
      logical, save :: LL_parallel_init = .TRUE.
      integer nml_in
      integer  mpe_myrank, mpe_nproc
      external mpe_myrank, mpe_nproc

      integer t1, t2, iusrcl
      common/yom_obsort_timer/ t1, t2
      external iusrcl
      double precision timediff
      timediff(t1,t2) = dble(t2-t1)/1000.0D0

c-----------------------------------------------------------------------

      t1 = iusrcl()

      error_code = 0
      nml_in = 4                             ! Ok for standalone jobs

      if (LD_parallel_proc) then

c-----------------------------------------------------------------------
c**   Begin parallel processing if required

         if (LL_parallel_init) then
            LL_mpptrace = .FALSE.
            CALL mpe_init(LL_mpptrace, error_code)
            LL_parallel_init = .FALSE.
         endif

      endif

      myproc = mpe_myrank()
      nproc  = mpe_nproc()
      communicator = 0

      if (myproc <= 0) myproc = 1
      if (nproc  <= 0) nproc  = 1

      kmyproc = myproc
      kproc   = nproc
      kcommunicator = communicator

      kerror_code = error_code
      if (kerror_code /= 0) goto 9999
      
      log_io = -1
      CALL init_common(log_io, 'STDIN_DEFAULTS')

      if (.not. LD_lib_option) then
c-----------------------------------------------------------------------
c**   Read the name of the LOG_FILE etc. from NAMELIST 'NAM_STDIN'

         open(nml_in, file=NMLFILE, status='old', 
     $        err=99, iostat=error_code)
         CALL posnam3(6, nml_in,'NAM_STDIN')
         read(nml_in, NML=NAM_STDIN, err=99, iostat=error_code)
c         if (myproc == 1) then
c            write(*,NML=NAM_STDIN)
c         endif
         close(nml_in)
         if (NOUT6 >= 0)      klog_io    = NOUT6
         if (LOG_FILE /= ' ') CD_logfile = LOG_FILE
         goto 100

 99      continue
         write(*,'(1x,i5,a,i10)')
     $        myproc,
     $        "SETUP_OBSORT: Error while reading "//
     $        "NAMELIST 'NAM_STDIN': iostat=",
     $        error_code

      else
         NMLFILE = '<not defined>'
      endif

c-----------------------------------------------------------------------
c**   Open logfiles

 100  continue

      log_io  = klog_io

      call SUINOUT              ! From OBSPROC

      if (LD_open_logfile) then
         filename(1) = CD_logfile
         CALL expand_string(myproc, nproc, 0, 0, filename, 1)
         LOG_FILE = trim(adjustl(filename(1)))

         if (LOG_FILE == '/dev/null') then
            if (myproc == 1) then
               write(*,*)
     $'SETUP_OBSORT: STDOUT/STDERR-outputs suppressed for all procs'
            endif
            open(log_io, file='/dev/null', status='unknown')
            NULOUT = log_io
         else if (LOG_FILE /= '-') then
c--            open(log_io, file=LOG_FILE, status='new')
            open(log_io, file=LOG_FILE, status='unknown')
            write(log_io,'(1x,a,i5,a,i5)')
     $           '>>> LOG_FILE="'//trim(adjustl(LOG_FILE))//
     $           '" : Proc#',myproc,'; NOUT6=',log_io
         else                   ! LOG_FILE is '-'
            if (myproc == 1) then
               write(*,*)
     $'SETUP_OBSORT: STDOUT/STDERR-outputs suppressed for procs > 1'
               log_io = 6
            else
               open(log_io, file='/dev/null', status='unknown')
               NULOUT = log_io
            endif
         endif
      else
         LOG_FILE = '<not defined>'
      endif

      klog_io = log_io
      CD_logfile = LOG_FILE
      NOUT6 = log_io

      if (LD_lib_option .and. .not. LD_open_logfile) then
         NULOUT = NOUT6
      endif

c-----------------------------------------------------------------------
c**   Pass information to OBSPROC's yomiod-commons
c     to make them consistent with the OBSORT definitions
c

      NSTDERR = NULOUT
      NOUT    = NOUT6

c-----------------------------------------------------------------------
c**   Print a sort of a banner
c     Include date & version , if provided.
c     And if provided, then give them correctly !!
c
c     -D__DATE__=\"`date +"%d-%b-%Y"`\"
c     -D__VERSION__=\"CY15R4\"
c

#if defined(__VERSION__) && defined(__DATE__)
      write(log_io,'(//,10x,a,2x,a,2x,a//)') 
     $     '*** SETUP_OBSORT : ',
     $     __VERSION__,
     $     __DATE__
#else
      write(log_io,'(//,10x,a,//)') '*** SETUP_OBSORT ***'
#endif
      CALL memory_usage(log_io,'SETUP_OBSORT',0,0)

c-----------------------------------------------------------------------

      kerror_code = error_code
      if (kerror_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   Initialization of some COMMON-blocks and variables

      CALL init_common(log_io, 'SIZEOF')
      CALL init_common(log_io, 'STDIN')
      CALL init_common(log_io, 'OBSPROC')
      CALL init_common(log_io, 'TIMESLOT')
      CALL init_common(log_io, 'WT')
      CALL init_common(log_io, 'SORT')
      CALL init_common(log_io, 'MATCHUP')
      CALL init_common(log_io, 'BUFRSORT')

      if (.not. LD_lib_option) then
c-----------------------------------------------------------------------
c**   Read ALL DATA from the NAMELIST-file

         CALL read_namelist(log_io, nml_in, '*')

      else
c-----------------------------------------------------------------------
c**   Get NPROCA & NPROCB from the environment variables

         CALL util_igetenv('NPROCA', kprocA, nprocA) ! Default = kprocA
         CALL util_igetenv('NPROCB', kprocB, nprocB) ! Default = kprocB

      endif

      kprocA = nprocA
      kprocB = nprocB

      if (nprocA > 0) then
         myprocA = mod(myproc-1,nprocA) + 1
         myprocB = (myproc-1)/nprocA + 1
      else
         myprocA = -1
         myprocB = -1
      endif

c-----------------------------------------------------------------------
c**   Check validity of namelist input and abort if necessary

      CALL check_namelist(log_io, error_code)

      if (error_code > 0) then
         write(log_io,*)
     $        'SETUP_OBSORT: There were ',error_code,
     $        ' problems in some NAMELIST variables'
      endif

      kerror_code = error_code
      if (kerror_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   Initialize & setup weighting table

      
      if (.not. LD_lib_option) then

         CALL wtfunc_obsort(log_io, ' ', error_code)

      endif

      kerror_code = error_code
      if (kerror_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   Common return path

 9999 continue

      END SUBROUTINE setup_obsort
