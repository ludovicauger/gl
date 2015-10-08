SUBROUTINE OBSVTL(YDGEOMETRY,YDVARBC)
!-----------------------------------------------------------------------
!**** *OBSVTL* - VERTICAL PART OF THE OBSERVATION OPERATORS(t.l.).
!**
!**   PURPOSE.
!**   -------
!**   PREPARE THE OBSERVATIONS SETS (CASTOR AND ECSET).
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* * OBSVTL*
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.
!**         THE COMMON YOMOBSET (SET UP BY ECSET OR CASTOR) IS THE ONE
!**         CONTAINING THE DESCRIPTION OF THE OBS SETS, FOR OI AND FOR
!**         THE NON-CORREL OBS IN VAR ANALYSIS.

!     AUTHOR: Mats Hamrud (From OBSV, tangent linear option) 
!     DATE  : 97-02-21

!     MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Kathib     28-Aug-2009 Optimizations.
!      LF. Meunier   14-Apr-2014 During the H op. adj. test, don't use time correlated obs errors
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMDIMO     , ONLY : NACTIM, NOBTOT
USE YOMLUN      , ONLY : NULOUT   
USE YOMMP0      , ONLY : NPRINTLEV
USE YOMCT0      , ONLY : LECMWF, NCONF
USE YOMCOSJO    , ONLY : LTC
USE YOMECTAB    , ONLY : YECVAR
USE YOMOBSET    , ONLY : NSETOT
USE YOMVAR      , ONLY : NSIM4D, NDIAG, NSIM4DL
USE TESTVAR_MIX , ONLY: LTESTADJH
USE GOM_MOD     , ONLY : GOM, GOM_PRINT_RMS
USE VARBC_CLASS, ONLY : CLASS_VARBC

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "comtc.intfb.h"
#include "ecset.intfb.h"
#include "taskobtl.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSVTL',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

CALL GSTATS(41,0)

!*    ------------------------------------------------------------------

!*      1 . MOST OBS TYPES
!       ------------------

!*      1.1. COMPUTATION OF THE OBSERVATION SETS

IF(NSIM4D == 0) THEN
  CALL ECSET(-1,NOBTOT,0)
  WRITE(NULOUT,*) ' Total number of observation sets: ',NSETOT
ENDIF

!*    1.2.MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!     PRESET CURRENT OBS SET NUMBER (NUMERO)
!     THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!     AND THE RELATIVELY INEXPENSIVE SCAT WILL BE DONE LAST

CALL TASKOBTL(YDGEOMETRY,YDVARBC)

CALL GSTATS(41,1)
!*    ------------------------------------------------------------------

!*    2. CORRELATED OBSERVATION ERRORS
!        -----------------------------

!*      2.1. TIME CORRELATED SYNOP/DRIBU
IF(YECVAR%NTSLOTNO == NACTIM .AND. NACTIM > 1 .AND. LTC .AND. (&
 & .NOT. LTESTADJH)) THEN
  CALL GSTATS(91,0)
  CALL COMTC
  CALL GSTATS(91,1)
ENDIF

!*    ------------------------------------------------------------------

!*    5. Diagnostic print of the GOM arrays (Useful for debugging).

!        ---------------------------------------------------------

IF(NCONF/100 == 1.AND. NDIAG /= 0.AND. (&
   & NSIM4D == 1.OR. NSIM4D == NSIM4DL) ) THEN 

  WRITE(NULOUT,*) '------------------------------------------------------'
  WRITE(NULOUT,*)'OBSERVATION POOL TL GOM ARRAYS, NSIM4D=',NSIM4D
  IF(LECMWF.OR.NPRINTLEV/= 0) CALL GOM_PRINT_RMS(GOM)

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSVTL',1,ZHOOK_HANDLE)
END SUBROUTINE OBSVTL

