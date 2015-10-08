SUBROUTINE SUFGER(YDDIMV,KTSLOT)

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
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------

!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN) :: KTSLOT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IRET

LOGICAL :: LLGEFGER

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "gefger.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFGER',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.       GET THE FIRST GUESS ERRORS
!                 --------------------------

!*          1.0   INFORM

WRITE(NULOUT,'('' *** SUFGER; FIRST GUESS ERRORS'')')
WRITE(NULOUT,'(''     ALL SETS'')')
LLGEFGER= .TRUE.

!*          1.1   INITIALIZE DB (LOCALL; ALL REPs)

IRET = 0
!CALL GETDB('SUFGER',1,IRET,INFO,0,ZINFO,0,&
! & -1, KTSLOT, -1, -1, -1, -1)  

!IF(IRET == 0) THEN
!  WRITE(NULOUT,'(''     NO REPORTS (ANY TYPE) AVAILABLE '')')
!ELSE
!  WRITE(NULOUT,'(''     REPORTS (ALL TYPES) FOUND: '',I10)') IRET
!ENDIF
!ILEN = IRET

!*          1.2   READ AND INTERPOLATE THE FIRST GUESS ERRORS

IF(LLGEFGER) THEN
  CALL GEFGER(YDDIMV,KTSLOT)
ENDIF

!           1.3   PUT THE DB AWAY

!CALL PUTDB('SUFGER',1,IRET,INFO,0,ZINFO,0)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFGER',1,ZHOOK_HANDLE)
END SUBROUTINE SUFGER
