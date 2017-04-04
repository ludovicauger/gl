PROGRAM IO_SERV(YDRIP)

!**** *IO_SERV*  - Standalone IO server

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011

USE YOMRIP   , ONLY : TRIP
USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE MPL_MPIF, ONLY : MPI_COMM_WORLD

IMPLICIT NONE

! P. Marguinaud : 01-Jan-2011 : Standalone IO server
! P. Marguinaud : 10-Oct-2013 : Change IO server init & exit routines

TYPE(TRIP),INTENT(INOUT):: YDRIP
INTEGER (KIND=JPIM) :: ICOMM_WORLD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "io_serv_init_part1.intfb.h"
#include "io_serv_init_part2.intfb.h"
#include "io_serv_exit.intfb.h"
#include "io_serv_run.intfb.h"

#define LHOOK .FALSE.
IF (LHOOK) CALL DR_HOOK('IO_SERV',0,ZHOOK_HANDLE)

ICOMM_WORLD = MPI_COMM_WORLD

CALL IO_SERV_INIT_PART1 (IO_SERV_C001, ICOMM_WORLD)
CALL IO_SERV_INIT_PART2 (IO_SERV_C001, ICOMM_WORLD)
CALL IO_SERV_RUN(YDRIP,IO_SERV_C001)
CALL IO_SERV_EXIT(YDRIP,IO_SERV_C001)

IF (LHOOK) CALL DR_HOOK('IO_SERV',1,ZHOOK_HANDLE)

END PROGRAM IO_SERV

