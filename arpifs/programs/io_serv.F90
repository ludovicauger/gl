PROGRAM IO_SERV

!**** *IO_SERV*  - Standalone IO server

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV_C001

IMPLICIT NONE

! P. Marguinaud : 01-Jan-2011 : Standalone IO server
! P. Marguinaud : 10-Oct-2013 : Change IO server init & exit routines

TYPE(GEOMETRY)  :: YDGEOMETRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: INEMOCOMM
LOGICAL :: LLNEMOIOSERVER

#include "io_serv_init.intfb.h"
#include "io_serv_exit.intfb.h"
#include "io_serv_run.intfb.h"

#define LHOOK .FALSE.
IF (LHOOK) CALL DR_HOOK('IO_SERV',0,ZHOOK_HANDLE)

LLNEMOIOSERVER=.FALSE.
CALL IO_SERV_INIT(IO_SERV_C001,LLNEMOIOSERVER,INEMOCOMM)
CALL IO_SERV_RUN (IO_SERV_C001)
CALL IO_SERV_EXIT (IO_SERV_C001)

IF (LHOOK) CALL DR_HOOK('IO_SERV',1,ZHOOK_HANDLE)

END PROGRAM IO_SERV
