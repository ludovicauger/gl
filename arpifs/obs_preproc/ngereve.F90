SUBROUTINE NGEREVE(KCURPO,KEVENT,KLIST)

!**** SUBROUTINE NGEREVE - GET ALL REPORT EVENTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        GET ALL REPORT EVENTS

!**   INTERFACE
!     ---------

!     ***CALL NGEREVE(KCURPO,KEVENT,KLIST)
!     WHERE KCURPO  = CURRENT POINTER
!           KEVENT  = NUMBER OF REPORT EVENTS FOUND
!           KLIST   = BINARY LIST OF REPORT EVENTS

!        NGEREVE IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : Renew the subroutine call
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDB    , ONLY : MOBHDR   ,MDBREV1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEVENT
INTEGER_M :: KCURPO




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

ICMREV1 = MOBHDR(KCURPO,MDBREV1)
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
END SUBROUTINE NGEREVE


