SUBROUTINE NGEDEVE(KCURPO,KEVENT,KLIST)

!**** SUBROUTINE NGEDEVE - GET ALL DATUM EVENTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL NGEDEVE(KCURPO,KEVENT,KLIST)
!     WHERE KCURPO  = CURRENT POINTER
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


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXDE1
USE YOMDB    , ONLY : MOBODY   ,MDBDEV1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEVENT
INTEGER_M :: KCURPO




INTEGER_M :: KLIST(JPMXDE1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, IEVE, IDEVEN1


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

!        2.       GET DATUM EVENTS
!                 -----------------

IDEVEN1 = MOBODY(KCURPO,MDBDEV1)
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
RETURN
END SUBROUTINE NGEDEVE


