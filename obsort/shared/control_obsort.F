      SUBROUTINE control_obsort

      USE PARCONST , ONLY : MAXFILES
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COMMUNICATOR,
     &            COLLECT_NODE,NPROCA   ,NPROCB
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_INPUT_FILES,
     &            LOG_FILE ,CMA_INPUT,BUFR_INPUT,CMA_OUTPUT,BUFR_OUTPUT

      implicit none
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "setup_obsort.h"
#include "lib_obsort.h"
#include "finish_obsort.h"
#include "getinfo_obsort.h"
#include "endrun.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "bool_setparam_obsort.h"
#include "string_setparam_obsort.h"
      END INTERFACE

      integer log_io, error_code, iflag
      logical open_logfile, close_logfile
      logical lib_option, parallel_proc
      character*40 run_id
      integer info(8)

      integer t1, t2, iusrcl
      external iusrcl
      double precision timediff
      timediff(t1,t2) = dble(t2-t1)/1000.0D0

c-----------------------------------------------------------------------

      error_code = 0

c-----------------------------------------------------------------------
c**   Start timer

      t1 = iusrcl()

c-----------------------------------------------------------------------
c**   Initialize the environment

c--   Input parameters
      open_logfile  = .TRUE.
      lib_option    = .FALSE.
      parallel_proc = .TRUE.

c--   Input/Output parameters
      log_io             = 6
      LOG_FILE           = 'logfile.%p'
      nprocA             = 1
      nprocB             = 1

      CALL setup_obsort(
     I     open_logfile, lib_option, parallel_proc,
     B     log_io, LOG_FILE,
     B     nprocA, nprocB,
     O     myproc, nproc, communicator,
     O     error_code)

      if (error_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   Branch-off
c

      run_id = 'Unknown'
      if (RUN_TYPE == 0) run_id = 'BUFRSORT'
      if (RUN_TYPE == 1) run_id = 'CMA+BUFRSORT'
      if (RUN_TYPE == 2) run_id = 'CMASORT'
      if (RUN_TYPE == 3) run_id = 'MATCHUP'

      CALL lib_obsort(
c--   Compulsory part:
     $     trim(run_id),
     $     log_io, COLLECT_NODE,
     $     info, size(info),
     $     error_code,
c--   Optional part:
     $     bufrfile_in=BUFR_INPUT(1:min(NUM_INPUT_FILES,MAXFILES)),
     $     bufrfile_out=BUFR_OUTPUT(1),
     $     cmafile_in=CMA_INPUT(1:min(NUM_INPUT_FILES,MAXFILES)),
     $     cmafile_out=CMA_OUTPUT(1))

      if (error_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   A temporary check
c
c      CALL getinfo_obsort(log_io, info, size(info), error_code,
c     $     cmafile=CMA_OUTPUT(1), bufrfile=BUFR_OUTPUT(1))
c
c-----------------------------------------------------------------------
c**   Finish processing

      t2 = iusrcl()
      write(log_io,9000) timediff(t1,t2)
 9000 format(1x,'*** Total time : ',f10.4,' sec.')

      if (myproc == 1) write(NULOUT,9000) timediff(t1,t2)

c--   Input parameters
      close_logfile = .TRUE.
      lib_option    = .FALSE.
      parallel_proc = .TRUE.

      CALL finish_obsort(
     I     log_io, 
     I     close_logfile, lib_option, parallel_proc,
     O     error_code)

      if (error_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   That's it

 9999 continue
      if (error_code /= 0) call ENDRUN

      END SUBROUTINE control_obsort


