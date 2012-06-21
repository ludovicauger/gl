SUBROUTINE NGEDEVE(KOBS,KEVENT,KLIST)

!**** SUBROUTINE NGEDEVE - GET ALL DATUM EVENTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL NGEDEVE(KOBS,KEVENT,KLIST)
!     WHERE KOBS    = CURRENT OBSERVATION
!           KEVENT  = NUMBER OF DATUM EVENTS FOUND
!           KLIST   = BINARY LIST OF DATUM EVENTS

!        NGEDEVE IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARCMA   , ONLY : JPMXDE1
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KEVENT 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLIST(JPMXDE1) 
INTEGER(KIND=JPIM) :: J, IEVE, IDEVEN1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   INITIALIZE EVENT LIST

IF (LHOOK) CALL DR_HOOK('NGEDEVE',0,ZHOOK_HANDLE)
KEVENT = 0
KLIST(:) = 0
!*
!     ------------------------------------------------------------------

!        2.       GET DATUM EVENTS
!                 -----------------

IDEVEN1 = MOBODY(KOBS,MDBDEV1)
IF(IDEVEN1 == 0) GOTO 3
DO J = 1, JPMXDE1
  IEVE = IBITS(IDEVEN1, J-1, 1)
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
IF (LHOOK) CALL DR_HOOK('NGEDEVE',1,ZHOOK_HANDLE)
END SUBROUTINE NGEDEVE
