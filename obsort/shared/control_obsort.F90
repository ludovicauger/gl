SUBROUTINE control_obsort

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH

USE PARCONST , ONLY : MAXFILES
USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COMMUNICATOR,&
            &COLLECT_NODE,NPROCA   ,NPROCB
USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_INPUT_FILES,&
            &LOG_FILE ,CMA_INPUT,BUFR_INPUT,CMA_OUTPUT,BUFR_OUTPUT


IMPLICIT NONE



! === END OF INTERFACE BLOCK ===
INTERFACE
#include "setup_obsort.h"
#include "lib_obsort.h"
#include "finish_obsort.h"
#include "getinfo_obsort.h"
END INTERFACE

INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "bool_setparam_obsort.h"
#include "string_setparam_obsort.h"
END INTERFACE

INTEGER(KIND=JPIM) :: log_io, error_code, iflag
logical open_logfile, close_logfile
logical lib_option, parallel_proc
character*40 run_id
INTEGER(KIND=JPIM) :: info(8)

INTEGER(KIND=JPIM) :: t1, t2, iusrcl
external iusrcl
REAL(KIND=JPRH) :: timediff
timediff(t1,t2) = dble(t2-t1)/1000.0_JPRB

!-----------------------------------------------------------------------

error_code = 0

!-----------------------------------------------------------------------
!**   Start timer

t1 = iusrcl()

!-----------------------------------------------------------------------
!**   Initialize the environment

!--   Input parameters
open_logfile  = .TRUE.
lib_option    = .FALSE.
parallel_proc = .TRUE.

!--   Input/Output parameters
log_io             = 6
LOG_FILE           = 'logfile.%p'
nprocA             = 1
nprocB             = 1
myproc             = 0
nproc              = 0

CALL setup_obsort(&
     &open_logfile, lib_option, parallel_proc,&
     &log_io, LOG_FILE,&
     &nprocA, nprocB,&
     &myproc, nproc, communicator,&
     &error_code)

if (error_code /= 0) goto 9999

!-----------------------------------------------------------------------
!**   Branch-off


run_id = 'Unknown'
if (RUN_TYPE == 0) run_id = 'BUFRSORT'
if (RUN_TYPE == 1) run_id = 'CMA+BUFRSORT'
if (RUN_TYPE == 2) run_id = 'CMASORT'
if (RUN_TYPE == 3) run_id = 'MATCHUP'

CALL lib_obsort(&
!--   Compulsory part:
     &trim(run_id),&
     &log_io, COLLECT_NODE,&
     &info, size(info),&
     &error_code,&
!--   Optional part:
     &bufrfile_in=BUFR_INPUT(1:min(NUM_INPUT_FILES,MAXFILES)),&
     &bufrfile_out=BUFR_OUTPUT(1),&
     &cmafile_in=CMA_INPUT(1:min(NUM_INPUT_FILES,MAXFILES)),&
     &cmafile_out=CMA_OUTPUT(1))

if (error_code /= 0) goto 9999

!-----------------------------------------------------------------------
!**   Finish processing

t2 = iusrcl()
write(log_io,9000) timediff(t1,t2)
9000 format(1x,'*** Total time : ',f10.4,' sec.')

if (myproc == 1) write(NULOUT,9000) timediff(t1,t2)

!--   Input parameters
close_logfile = .TRUE.
lib_option    = .FALSE.
parallel_proc = .TRUE.

CALL finish_obsort(&
     &log_io, &
     &close_logfile, lib_option, parallel_proc,&
     &error_code)

if (error_code /= 0) goto 9999

!-----------------------------------------------------------------------
!**   That's it

9999 continue
if (error_code /= 0) call ENDRUN

END SUBROUTINE control_obsort



