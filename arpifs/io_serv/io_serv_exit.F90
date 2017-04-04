SUBROUTINE IO_SERV_EXIT(YDRIP,YDIOS)

!**** *IO_SERV_EXIT*  - Shutdown io_serv & deallocate all data

!**   Interface.
!     ----------
!        *CALL* *IO_SERV_EXIT (YDIOS)

!        Explicit arguments :
!        --------------------
!        YDIOS : io_serv struct

!     Externals.
!     ----------
!        IO_SERV_FLUSH
!        IO_SERV_SYNC      
!        

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Cleaning
!      P.Marguinaud : 10-10-2014 : Cleaning


USE YOMRIP         , ONLY : TRIP
USE MPL_MPIF,        ONLY : MPI_COMM_NULL
USE MPL_MODULE,      ONLY : LMPLUSERCOMM, MPLUSERCOMM
USE PARKIND1,        ONLY : JPIM, JPRB
USE YOMHOOK,         ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV,      ONLY : IO_SERV, IO_SERV_FAFRAME
USE YOMIO_SERV_HDR,  ONLY : NIO_SERV_HDR_TYPE_STO

IMPLICIT NONE

TYPE(TRIP)    ,INTENT(INOUT)  :: YDRIP
TYPE(IO_SERV), INTENT (INOUT) :: YDIOS

#include "io_serv_flush.intfb.h"
#include "io_serv_sync.intfb.h"
#include "io_serv_free.intfb.h"

INTEGER(KIND=JPIM)  :: IER

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_EXIT',0,ZHOOK_HANDLE)

IF (YDIOS%NPROC_IO > 0) THEN

  IF (.NOT. YDIOS%LIO_SERVER) THEN

! flush pending requests
    CALL IO_SERV_FLUSH (YDIOS)

! stop the server
    CALL IO_SERV_SYNC(YDRIP,YDIOS,NIO_SERV_HDR_TYPE_STO,'exit')

  ENDIF

  IF (YDIOS%NCOMM_W1IO /= MPI_COMM_NULL) THEN
    CALL MPI_COMM_FREE (YDIOS%NCOMM_W1IO, IER)
    IF (IER /= 0) CALL ABOR1 ('MPI_COMM_FREE FAILED IN IO_SERV_EXIT')
    YDIOS%NCOMM_W1IO = MPI_COMM_NULL
  ENDIF

  CALL MPI_COMM_FREE (MPLUSERCOMM, IER)
  IF (IER /= 0) CALL ABOR1 ('MPI_COMM_FREE FAILED IN IO_SERV_EXIT')
  
  MPLUSERCOMM  = YDIOS%NCOMM_WRIO
  LMPLUSERCOMM = .FALSE.
  YDIOS%NCOMM_WRIO = MPI_COMM_NULL

  CALL IO_SERV_FREE (YDIOS)

ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_EXIT',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_EXIT

