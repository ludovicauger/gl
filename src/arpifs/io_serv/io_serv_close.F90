SUBROUTINE IO_SERV_CLOSE (YDIOS, YDREQ)

!**** *IO_SERV_CLOSE*  - Close IO server files

!**   Interface.
!     ----------
!        *CALL* *IO_SERV_CLOSE (YDIOS)

!        Explicit arguments :
!        --------------------
!        YDIOS : io_serv struct

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 06-06-2013

!      Modifications :
!      M.Hamrud : 01-Jan-2015 : Add support for ECMWF usage


USE PARKIND1,        ONLY : JPRB, JPIM
USE YOMHOOK,         ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV,      ONLY : IO_SERV
USE YOMIO_SERV_REQ,  ONLY : IO_SERV_REQ
USE YOMLUN,          ONLY : NULHWF

IMPLICIT NONE

TYPE(IO_SERV),              INTENT (INOUT) :: YDIOS
TYPE (IO_SERV_REQ),         INTENT (INOUT) :: YDREQ

#include "io_serv_inc.intfb.h"

CHARACTER(LEN=16)   :: CLINC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_CLOSE',0,ZHOOK_HANDLE)

CALL IO_SERV_INC (YDIOS, YDREQ%YHDR%YH1, CLINC)

OPEN (NULHWF, FILE='ECHIS', FORM='FORMATTED')
REWIND (NULHWF)
WRITE (NULHWF, '(A)') TRIM (CLINC)
CLOSE (NULHWF)

IF (YDIOS%MODELPAR%NFPDOM > 0) THEN
  OPEN (NULHWF, FILE='ECHFP', FORM='FORMATTED')
  REWIND (NULHWF)
  WRITE (NULHWF, '("00",A)') TRIM(CLINC)
  CLOSE (NULHWF)
ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_CLOSE',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_CLOSE

