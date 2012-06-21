SUBROUTINE GEDEVE(PREPORT,KRLN,KSQN,KEVENT,KLIST)

!**** SUBROUTINE GEDEVE - GET ALL DATUM EVENTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL GEDEVE(PREPORT,KRLN,KSQN,KEVENT,KLIST)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KEVENT  = NUMBER OF DATUM EVENTS FOUND
!           KLIST   = BINARY LIST OF DATUM EVENTS

!        GEDEVE IS CALLED BY SUBROUTINES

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

USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
USE YOMCMBDY , ONLY : NCMDEV1  ,NCMESQN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KRLN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREPORT(KRLN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSQN 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KEVENT 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLIST(32) 
INTEGER(KIND=JPIM) :: IBLN, ICMDEV1, IEVE, IHLN, INLV, IPOS, ISQN, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   INITIALIZE EVENT LIST

IF (LHOOK) CALL DR_HOOK('GEDEVE',0,ZHOOK_HANDLE)
KEVENT = 0
KLIST(:) = 0

!*          1.2   POINTERS

IHLN = INTREA(PREPORT(NCMHLN))
IBLN = INTREA(PREPORT(NCMBLN))
INLV = INTREA(PREPORT(NCMNLV))

!*          1.3   FOR EXTENDED CMA

IF(KSQN <= INLV) THEN
  IPOS = IHLN + (KSQN-1)*IBLN
  ISQN = INTREA(PREPORT(IPOS+NCMESQN))
  IF(ISQN == KSQN) GOTO 2
ENDIF

!*          1.4   FOR COMPRESSED CMA

DO J = 1, INLV
  IPOS = IHLN + (J-1)*IBLN
  ISQN = INTREA(PREPORT(IPOS+NCMESQN))
  IF(ISQN == KSQN) GOTO 2
ENDDO

!*          1.5   SOMETHING IS WRONG

CALL ABOR1(' GEDEVE : SEQUENCE NUMBER NOT FOUND ')
!*
!     ------------------------------------------------------------------

!        2.       GET DATUM EVENTS
!                 -----------------

2 CONTINUE
ICMDEV1 = INTREA(PREPORT(IPOS+NCMDEV1))
IF(ICMDEV1 == 0) GOTO 3
DO J = 1, 32
  IEVE = IBITS(ICMDEV1, J-1, 1)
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
IF (LHOOK) CALL DR_HOOK('GEDEVE',1,ZHOOK_HANDLE)
END SUBROUTINE GEDEVE

