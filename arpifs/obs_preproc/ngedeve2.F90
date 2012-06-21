SUBROUTINE NGEDEVE2(KCURPO,KEVENT,KLIST)

!**** SUBROUTINE NGEDEVE2 - GET ALL DATUM EVENTS FROM EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL NGEDEVE2(KCURPO,KEVENT,KLIST)
!     WHERE KCURPO  = CURRENT REPORT POINTER
!           KEVENT  = NUMBER OF DATUM EVENTS FOUND
!           KLIST   = BINARY LIST OF DATUM EVENTS

!        NGEDEVE2 IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXDE2
USE YOMDB    , ONLY : MOBODY   ,MDBDEV2


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCURPO
INTEGER_M :: KEVENT

INTEGER_M :: KLIST(JPMXDE2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, IEVE, IDEVEN2


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------


!*          1.1   INITIALIZE EVENT LIST

KEVENT = 0
KLIST(:) = 0

!*
!     ------------------------------------------------------------------

!        2.       GET DATUM EVENTS 2
!                 ------------------

IDEVEN2 = MOBODY(KCURPO,MDBDEV2)
IF(IDEVEN2 == 0) GOTO 3
DO J = 1, JPMXDE2
  IEVE = IBITS(IDEVEN2, J-1, 1)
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
END SUBROUTINE NGEDEVE2


