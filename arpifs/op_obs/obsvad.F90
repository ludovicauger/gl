SUBROUTINE OBSVAD(YDEPHY,YDML_PHY_MF,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB)
!-----------------------------------------------------------------------
!**** *OBSVAD* - VERTICAL PART OF THE OBSERVATION OPERATORS(adjoint).
!**
!**   PURPOSE.
!**   -------
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* *OBSVAD*

!     AUTHOR: Mats Hamrud (From OBSV adjoint option) 
!     DATE  : 97-02-21

!     MODIFICATIONS
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Kathib     28-Aug-2009 Optimizations.
!      K. Yessad (July 2014): Move some variables.
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      A. Geer      12-Oct-2015   Encapsulate observation sets (but global data in TL/AD not yet fully solved)
!      A. Geer      19-Feb-2015   Supergom encapsulates GOM; remove need for geometry
!-----------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY               , ONLY : TEPHY
USE PARKIND1             , ONLY : JPRB
USE YOMHOOK              , ONLY : LHOOK, DR_HOOK
USE YOMMP0               , ONLY : NPRINTLEV
USE JO_TABLE_MOD         , ONLY : JO_TABLE
USE YOMCT0               , ONLY : LECMWF, NCONF
USE YOMVAR               , ONLY : NSIM4D, NDIAG, NSIM4DL
USE YOMLUN               , ONLY : NULOUT 
USE VARBC_CLASS          , ONLY : CLASS_VARBC
USE TOVSCV_MOD           , ONLY : TOVSCV
USE YOMOBSET             , ONLY : YTLAD_SETS ! AJGDB needs to be improved for OOPS but currently this gets data to adjoint
USE SUPERGOM_CLASS       , ONLY : CLASS_SUPERGOM
USE DBASE_MOD            , ONLY : DBASE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEPHY)                , INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE), INTENT(INOUT) :: YDML_PHY_MF
TYPE(JO_TABLE)             , INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)          , INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)               , INTENT(IN)    :: YDTCV5
TYPE(CLASS_SUPERGOM)       , INTENT(INOUT) :: YDGOM
TYPE(TOVSCV)               , INTENT(INOUT) :: YDTCV
TYPE(CLASS_SUPERGOM)       , INTENT(IN)    :: YDGOM5
CLASS(DBASE)               , INTENT(INOUT) :: YDODB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "taskobad.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSVAD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

CALL GSTATS(42,0)

!*    ------------------------------------------------------------------

!*      1 . MOST OBS TYPES
!       ------------------

!*      1.1. COMPUTATION OF THE OBSERVATION SETS

!IF(NCONF/100==1.AND. NDIAG/=0.AND. NSIM4D==0 ) THEN
!  IF(LECMWF.OR.NPRINTLEV/= 0) THEN

    WRITE(NULOUT,*) '------------------------------------------------------'
    WRITE(NULOUT,*)' Thib: OBSERVATION POOL TRAJECTORY GOM ARRAYS, NSIM4D=',NSIM4D
    CALL YDGOM5%PRINT_RMS

!  ENDIF 
!ENDIF

!*    1.2.MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!     PRESET CURRENT OBS SET NUMBER (NUMERO)
!     THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!     AND THE RELATIVELY INEXPENSIVE SCAT WILL BE DONE LAST

CALL TASKOBAD(YDEPHY,YDML_PHY_MF,YTLAD_SETS,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,YDODB)

!*    ------------------------------------------------------------------

!*    3. WRITE OUT THE COST FUNCTION
!        ---------------------------

!*    ------------------------------------------------------------------

!*    4. No JO in adjoint
!        ----------------

!*    ------------------------------------------------------------------

!*    5. Diagnostic print of the GOM arrays (Useful for debugging).
!*       NDIAG.NE.0 avoids print during GRTEST
!        ---------------------------------------------------------

CALL GSTATS(42,1)
IF(NCONF/100 == 1.AND. NDIAG /= 0.AND. (&
   & NSIM4D == 0.OR. NSIM4D == NSIM4DL) ) THEN  

  WRITE(NULOUT,*) '------------------------------------------------------'
  WRITE(NULOUT,*) ' OBSERVATION POOL ADJOINT GOM ARRAYS, NSIM4D=',NSIM4D
  CALL YDGOM%PRINT_RMS

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSVAD',1,ZHOOK_HANDLE)
END SUBROUTINE OBSVAD
