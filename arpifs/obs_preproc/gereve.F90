SUBROUTINE GEREVE(PREPORT,KRLN,KEVENT,KLIST)

!**** SUBROUTINE GEREVE - GET ALL REPORT EVENTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET ALL REPORT EVENTS

!**   INTERFACE
!     ---------

!     ***CALL GEREVE(PREPORT,KRLN,KEVENT,KLIST)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KEVENT  = NUMBER OF REPORT EVENTS FOUND
!           KLIST   = BINARY LIST OF REPORT EVENTS

!        GEREVE IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : Renew the subroutine call
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCMHDR , ONLY : NCMREV1

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KRLN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREPORT(KRLN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KEVENT 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLIST(32) 
INTEGER(KIND=JPIM) :: ICMREV1, IEVE, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

IF (LHOOK) CALL DR_HOOK('GEREVE',0,ZHOOK_HANDLE)
KEVENT = 0
DO J = 1, 32
  KLIST(J) = 0
ENDDO
!*
!     ------------------------------------------------------------------

!        2.       GET REPORT EVENTS
!                 -----------------

ICMREV1 = INTREA(PREPORT(NCMREV1))
IF(ICMREV1 == 0) GOTO 3
DO J = 1, 32
  IEVE = IBITS(ICMREV1, J-1, 1)
  IF(IEVE == 1) THEN
    KEVENT   = KEVENT +1
    KLIST(J) = 1
  ENDIF
ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
3 CONTINUE
IF (LHOOK) CALL DR_HOOK('GEREVE',1,ZHOOK_HANDLE)
END SUBROUTINE GEREVE

