SUBROUTINE OBSVTL(YDEPHY,YDML_PHY_MF,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB,KSLOT)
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
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      A. Geer      19-Feb-2015   Supergom encapsulates GOM

!-----------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY               , ONLY : TEPHY
USE PARKIND1             , ONLY : JPIM, JPRB
USE YOMHOOK              , ONLY : LHOOK, DR_HOOK
USE YOMDIMO              , ONLY : NACTIM, NOBTOT
USE YOMLUN               , ONLY : NULOUT   
USE YOMMP0               , ONLY : NPRINTLEV
USE YOMCT0               , ONLY : LECMWF, NCONF
USE YOMCOSJO             , ONLY : LTC
USE JO_TABLE_MOD         , ONLY : JO_TABLE
USE YOMOBSET             , ONLY : YTLAD_SETS ! AJGDB needs to be improved for OOPS but currently this sends set data to adjoint
USE YOMVAR               , ONLY : NSIM4D, NDIAG, NSIM4DL
USE TESTVAR_MIX          , ONLY : LTESTADJH
USE VARBC_CLASS          , ONLY : CLASS_VARBC
USE TOVSCV_MOD           , ONLY : TOVSCV
USE SUPERGOM_CLASS       , ONLY : CLASS_SUPERGOM
USE DBASE_MOD            , ONLY : DBASE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEPHY)                ,INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(INOUT) :: YDML_PHY_MF
TYPE(JO_TABLE)             ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)          ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)               ,INTENT(IN)    :: YDTCV5
TYPE(CLASS_SUPERGOM)       ,INTENT(IN)    :: YDGOM5
TYPE(CLASS_SUPERGOM)       ,INTENT(IN)    :: YDGOM
TYPE(TOVSCV)               ,INTENT(IN)    :: YDTCV
CLASS(DBASE)               ,INTENT(INOUT) :: YDODB
INTEGER(KIND=JPIM)         ,INTENT(IN)    :: KSLOT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "comtc.intfb.h"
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
  CALL YTLAD_SETS%MAKE_SETS(YDODB,-1,NOBTOT,0)
  WRITE(NULOUT,*) ' Total number of observation sets: ',YTLAD_SETS%NUMBER_OF_SETS()
ENDIF

!*    1.2.MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!     PRESET CURRENT OBS SET NUMBER (NUMERO)
!     THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!     AND THE RELATIVELY INEXPENSIVE SCAT WILL BE DONE LAST

CALL TASKOBTL(YDEPHY,YDML_PHY_MF,YTLAD_SETS,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,YDODB)

CALL GSTATS(41,1)
!*    ------------------------------------------------------------------

!*    2. CORRELATED OBSERVATION ERRORS
!        -----------------------------

!*      2.1. TIME CORRELATED SYNOP/DRIBU
IF (KSLOT == NACTIM .AND. NACTIM > 1 .AND. LTC .AND. (&
 & .NOT. LTESTADJH)) THEN
  CALL GSTATS(91,0)
  CALL COMTC(YDJOT)
  CALL GSTATS(91,1)
ENDIF

!*    ------------------------------------------------------------------

!*    5. Diagnostic print of the GOM arrays (Useful for debugging).

!        ---------------------------------------------------------

IF(NCONF/100 == 1.AND. NDIAG /= 0.AND. (&
   & NSIM4D == 1.OR. NSIM4D == NSIM4DL) ) THEN 

  WRITE(NULOUT,*) '------------------------------------------------------'
  WRITE(NULOUT,*)'OBSERVATION POOL TL GOM ARRAYS, NSIM4D=',NSIM4D
  IF(LECMWF.OR.NPRINTLEV/= 0) CALL YDGOM%PRINT_RMS

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSVTL',1,ZHOOK_HANDLE)
END SUBROUTINE OBSVTL

