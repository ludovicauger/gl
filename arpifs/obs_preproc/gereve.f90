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


#include "tsmbkind.h"

USE YOMCMHDR , ONLY : NCMREV1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEVENT
INTEGER_M :: KRLN




REAL_B :: PREPORT(KRLN)
INTEGER_M :: KLIST(32)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMREV1, IEVE, J


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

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
RETURN
END SUBROUTINE GEREVE


