SUBROUTINE OBSV(YDGEOMETRY,YDVARBC,CDOBJOB)
!----------------------------------------------------------------------------
!**** *OBSV* - VERTICAL PART OF THE OBSERVATION OPERATORS.
!**
!**   PURPOSE.
!**   -------
!**   PREPARE THE OBSERVATIONS SETS (CASTOR AND ECSET).
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* *OBSV(...)*
!**         CDOBJOB = switch to select direct/TL/AD obs computations
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.
!**         THE COMMON YOMOBSET (SET UP BY ECSET OR CASTOR) IS THE ONE
!**         CONTAINING THE DESCRIPTION OF THE OBS SETS, FOR OI AND FOR
!**         THE NON-CORREL OBS IN VAR ANALYSIS.

!     AUTHOR: JEAN PAILLEUX
!     DATE  : 90-02-01

!     MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Kathib  :  28-Aug-2009 Optimization.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMO  , ONLY : NACTIM, NOBTOT
USE YOMLUN   , ONLY : NULOUT   
USE YOMMP0   , ONLY : NPRINTLEV 
USE YOMCT0   , ONLY : LECMWF, NCONF, LCANARI, LSCREEN, LOBSC1, LOBSREF
USE YOMCOSJO , ONLY : LTC
USE YOMECTAB , ONLY : YECVAR, NTSLTOB, NTSLTOBOFF
USE YOMOBSET , ONLY : NSETOT, MMAPOMM
USE YOMVAR   , ONLY : NSIM4D, NDIAG, NSIM4DL
USE GOM_MOD  , ONLY : GOM, GOM_PRINT_RMS
USE VARBC_CLASS, ONLY : CLASS_VARBC

!----------------------------------------------------------------------------

IMPLICIT NONE

#include "user_clock.h"

#include "castor.intfb.h"
#include "comtc.intfb.h"
#include "ecset.intfb.h"
#include "taskob.intfb.h"

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDOBJOB 
INTEGER(KIND=JPIM) :: IOBTOT,IOFFTOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSV',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------------

WRITE(NULOUT,*) ' START JO COMPUTATIONS   config=',CDOBJOB

CALL GSTATS(40,0)

!*    ------------------------------------------------------------------
!*    1. MOST OBS TYPES
!        --------------

!*      1.1. COMPUTATION OF THE OBSERVATION SETS

IF(LCANARI)THEN
  CALL CASTOR
ELSEIF(LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))) THEN
  CALL ECSET(-1,NOBTOT,0)
ELSE
  IOBTOT = NTSLTOB(YECVAR%NTSLOTNO)
  IOFFTOT = NTSLTOBOFF(YECVAR%NTSLOTNO)
  CALL ECSET(YECVAR%NTSLOTNO,IOBTOT,IOFFTOT)
ENDIF

WRITE(NULOUT,*) ' Total number of observation sets: ',NSETOT

!*      1.2. MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!       PRESET CURRENT OBS SET NUMBER (NUMERO)
!       THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!       AND THE RELATIVELY INEXPENSIVE SCAT WILL BE DONE LAST

CALL TASKOB(YDGEOMETRY,YDVARBC,CDOBJOB)

! Ultimately ECSET should be an object and this is where we should call its
! destruction operator (or use the  "final" method when it goes out of scope)
DEALLOCATE(MMAPOMM)

CALL GSTATS(40,1)

!*    ------------------------------------------------------------------
!*    2. CORRELATED OBSERVATION ERRORS
!        -----------------------------

!*      2.1. TIME CORRELATED SYNOP/DRIBU

IF(YECVAR%NTSLOTNO == NACTIM .AND. NACTIM > 1 .AND. LTC) THEN
  CALL GSTATS(90,0)
  CALL COMTC
  CALL GSTATS(90,1)
ENDIF

!*    ------------------------------------------------------------------
!*    3. Diagnostic print of the GOM arrays (Useful for debugging).
!*       In the normal incremental 3D-Var this will give three
!*       sets of output:
!*       1) RMS of FG at observation points (model levels)
!*       2) RMS of gradient, first simulation
!*       3) RMS of gradient, last  simulation
!*       NDIAG.NE.0 avoids print during GRTEST
!        ---------------------------------------------------------

!      CALL USER_CLOCK(PELAPSED_TIME=ZTIME2)
!      ZTIME=ZTIME2-ZTIME1
!!mf  IF(MOD(NSIM4D,10).EQ.0) WRITE(NULERR,*) ' OBSV TIMING: '
!!mf &         ,MYPROC,ZTIME,(NOOPOT(J),J=1,10)

IF((NCONF/100 == 1 .OR. LSCREEN) .AND. NDIAG /= 0 .AND. (&
   & NSIM4D == 0 .OR. NSIM4D == NSIM4DL) ) THEN  
  IF(LECMWF.OR.NPRINTLEV/= 0) THEN

    WRITE(NULOUT,*) '------------------------------------------------------'
    WRITE(NULOUT,*)'OBSERVATION POOL TRAJECTORY GOM ARRAYS'
    CALL GOM_PRINT_RMS(GOM)

  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSV',1,ZHOOK_HANDLE)
END SUBROUTINE OBSV
