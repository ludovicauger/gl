SUBROUTINE IO_SERV_SUMPIOH (YDIOS, KPROC, KPRIO, KMYPROC, KFLG, KFLD, KFLDOFF, KPRIOS)

!**** *IO_SERV_SUMPIOH*  - Select tasks for field gathering (model side) 
!                          + usual SUMPIOH parameters

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011

!      Modifications : 
!      P.Marguinaud : 11-Sep-2012 : Use regular SUMPIOH


USE PARKIND1,   ONLY : JPIM,  JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV

IMPLICIT NONE
! IO server
TYPE (IO_SERV),      INTENT (INOUT)         :: YDIOS
! Total number of processors
INTEGER (KIND=JPIM), INTENT (IN)            :: KPROC
! Number of processors to be used for IO
INTEGER (KIND=JPIM), INTENT (IN)            :: KPRIO
INTEGER (KIND=JPIM), INTENT (IN)            :: KMYPROC
! Number of fields to distribute
INTEGER (KIND=JPIM), INTENT (IN)            :: KFLG
! Number of fields per processor
INTEGER (KIND=JPIM), INTENT (OUT)           :: KFLD (KPROC)
! Field offset
INTEGER (KIND=JPIM), INTENT (OUT)           :: KFLDOFF (KPROC)
! IO server task to send data to
INTEGER (KIND=JPIM), INTENT (OUT), OPTIONAL :: KPRIOS

#include "sumpioh.intfb.h"

INTEGER (KIND=JPIM) :: IROC

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!IDIST123 (I1, I2, I3) = 1 + ((I3 * MODULO (I1-1, I2)) / I2)

IF (LHOOK) CALL DR_HOOK ('IO_SERV_SUMPIOH',0,ZHOOK_HANDLE)

CALL SUMPIOH (KPROC, KPRIO, KFLG, KFLD, KFLDOFF, KMYPROC=KMYPROC)

IF (PRESENT (KPRIOS)) THEN
  
  DO IROC = 1, KPROC
    IF (IROC == KMYPROC) THEN
      IF (KFLD (IROC) > 0) THEN
        KPRIOS = YDIOS%NPROC_IO_CURRENT+1
      ELSE
        KPRIOS = -1
      ENDIF
    ENDIF
    IF (KFLD (IROC) > 0) THEN
      YDIOS%NPROC_IO_CURRENT = MODULO (YDIOS%NPROC_IO_CURRENT+1, YDIOS%NPROC_IO)
    ENDIF
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_SUMPIOH',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_SUMPIOH
