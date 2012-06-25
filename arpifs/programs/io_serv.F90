PROGRAM IO_SERV

!**** *IO_SERV*  - Standalone IO server

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV_C001

IMPLICIT NONE

! P. Marguinaud : 01-Jan-2011 : Standalone IO server

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "io_serv_open.intfb.h"
#include "io_serv_close.intfb.h"
#include "io_serv_recv_run.intfb.h"

IF (LHOOK) CALL DR_HOOK('IO_SERV',0,ZHOOK_HANDLE)

CALL IO_SERV_OPEN (IO_SERV_C001)
CALL IO_SERV_RECV_RUN (IO_SERV_C001)
CALL IO_SERV_CLOSE (IO_SERV_C001)

IF (LHOOK) CALL DR_HOOK('IO_SERV',1,ZHOOK_HANDLE)

END PROGRAM IO_SERV
