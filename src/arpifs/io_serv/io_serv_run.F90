SUBROUTINE IO_SERV_RUN(YDIOS)

!**** *IO_SERV_RUN*  - Runs IO server

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 10-06-2013

!     Modifications.
!     --------------
!      P. Marguinaud : 10-10-2014 : Use IO_SERV_RECV_REQ


USE PARKIND1,       ONLY : JPRB, JPIM
USE YOMHOOK,        ONLY : DR_HOOK, LHOOK
USE YOMIO_SERV,     ONLY : IO_SERV
USE MPL_INIT_MOD,   ONLY : MPL_INIT
USE MPL_BUFFER_METHOD_MOD, ONLY : MPL_BUFFER_METHOD
USE MPL_DATA_MODULE, ONLY : JP_BLOCKING_BUFFERED

IMPLICIT NONE

TYPE (IO_SERV), INTENT (INOUT) :: YDIOS

#include "io_serv_recv_setup.intfb.h"
#include "io_serv_recv_cleanup.intfb.h"
#include "io_serv_run_mf.intfb.h"
#include "io_serv_run_ec.intfb.h"
#include "io_serv_suiosctmpl.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_RUN',0,ZHOOK_HANDLE)

! Init MPL for the IO server

CALL MPL_INIT (KOUTPUT=1, LDENV=.FALSE.)

! Receive model parameters; the model call this very same routine when the setup 
! is finished (end of su0yomb)
! we call IO_SERV_SUIOSCTMPL without optional geometry and rip arguments, since IO_SERV_INIT_PART2 is called from MASTER
CALL IO_SERV_SUIOSCTMPL(YDIOS)


CALL IO_SERV_RECV_SETUP (YDIOS)

IF (YDIOS%MODELPAR%LARPEGEF) THEN
  CALL IO_SERV_RUN_MF (YDIOS)
ELSEIF (YDIOS%MODELPAR%LECMWF) THEN
  CALL IO_SERV_RUN_EC (YDIOS)
ELSE
  CALL ABOR1 ('IO_SERV_RUN: LARPEGEF OR LECMWF SHOULD BE TRUE')
ENDIF

CALL IO_SERV_RECV_CLEANUP (YDIOS)

IF (LHOOK) CALL DR_HOOK('IO_SERV_RUN',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RUN

