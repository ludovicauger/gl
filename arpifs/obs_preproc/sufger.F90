SUBROUTINE SUFGER(KTSLOT)

!**** SUBROUTINE SUFGER - SETUP THE FIRST GUESS ERRORS INTO OBSERVATIONS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1996
!          DRASKO VASILJEVIC ECMWF          01/NOV/1999

!*    METHOD
!     ------

!        THE FIRST GUESS ERRORS, AS PRODUCED BY OI OR BY THE CONJUGATE
!     GRADIENT METHOD INBEDDED INTO IFS, ARE READ IN AND INTERPOLATED
!     INTO OBSERVATION LOCATIONS.

!*    INTERFACE
!     ---------

!     ***CALL*SUFGER(KTSLOT)
!     WHERE KTSLOT = TIME SLOT

!*    EXTERNALS
!     ---------

!        GETDB  - GET DB
!        GEFGER  - FIRST GUESS ERRORS
!        PUTDB  - STORE DB

!        SUFGER IS CALLED BY SUBROUTINE SCREEN

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KTSLOT

INTEGER_M :: INFO(1), IRET

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLGEFGER

REAL_B :: ZINFO(1)

INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.       GET THE FIRST GUESS ERRORS
!                 --------------------------

!*          1.0   INFORM

WRITE(NULOUT,'('' *** SUFGER; FIRST GUESS ERRORS'')')
WRITE(NULOUT,'(''     ALL SETS'')')
LLGEFGER= .TRUE.

!*          1.1   INITIALIZE DB (LOCALL; ALL REPs)

IRET = 0
CALL GSTATS(1774,0)
CALL GETDB('SUFGER',1,IRET,INFO,0,ZINFO,0,&
            -1, KTSLOT, -1, -1, -1, -1)
CALL GSTATS(1774,1)

IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO REPORTS (ANY TYPE) AVAILABLE '')')
ELSE
  WRITE(NULOUT,'(''     REPORTS (ALL TYPES) FOUND: '',I10)') IRET
ENDIF
ILEN = IRET

!*          1.2   READ AND INTERPOLATE THE FIRST GUESS ERRORS

IF(LLGEFGER) THEN
  CALL GSTATS(1928,0)
  CALL GEFGER(ILEN)
  CALL GSTATS(1928,1)
ENDIF

!           1.3   PUT THE DB AWAY

CALL GSTATS(1775,0)
CALL PUTDB('SUFGER',1,IRET,INFO,0,ZINFO,0)
CALL GSTATS(1775,1)

!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE SUFGER
