SUBROUTINE OBSV(YDEPHY,YDML_PHY_MF,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDODB,KSLOT,CDOBJOB)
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
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC
!      A. Geer        12-Oct-2015 Encapsulate sets in an object
!      A. Geer        31-Mar-2016 Supergom, remove need for geometry
!----------------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY               , ONLY : TEPHY
USE PARKIND1             , ONLY : JPIM, JPRB
USE YOMHOOK              , ONLY : LHOOK, DR_HOOK
USE YOMDIMO              , ONLY : NACTIM, NOBTOT
USE YOMLUN               , ONLY : NULOUT   
USE YOMMP0               , ONLY : NPRINTLEV 
USE YOMCT0               , ONLY : LECMWF, NCONF, LCANARI, LSCREEN, LOBSC1, LOBSREF
USE YOMCOSJO             , ONLY : LTC
USE JO_TABLE_MOD         , ONLY : JO_TABLE
USE YOMECTAB             , ONLY : NTSLTOB, NTSLTOBOFF
USE YOMVAR               , ONLY : NSIM4D, NDIAG, NSIM4DL
USE TOVSCV_MOD           , ONLY : TOVSCV
USE VARBC_CLASS          , ONLY : CLASS_VARBC
USE OBSOP_SETS           , ONLY : CLASS_OBSOP_SETS
USE SUPERGOM_CLASS       , ONLY : CLASS_SUPERGOM
USE DBASE_MOD            , ONLY : DBASE

!----------------------------------------------------------------------------

IMPLICIT NONE

#include "user_clock.h"

#include "comtc.intfb.h"
#include "taskob.intfb.h"

TYPE(TEPHY)                , INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE), INTENT(INOUT) :: YDML_PHY_MF
TYPE(JO_TABLE)             , INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)          , INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)               , INTENT(IN)    :: YDTCV5
TYPE(CLASS_SUPERGOM)       , INTENT(IN)    :: YDGOM5
CLASS(DBASE)               , INTENT(INOUT) :: YDODB
INTEGER(KIND=JPIM)         , INTENT(IN)    :: KSLOT
CHARACTER(LEN=2)           , INTENT(IN)    :: CDOBJOB

INTEGER(KIND=JPIM) :: IOBTOT,IOFFTOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(CLASS_OBSOP_SETS)  :: YOBSET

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
  CALL YOBSET%MAKE_SETS(YDODB,-1,NOBTOT,0)
ELSEIF(LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))) THEN
  CALL YOBSET%MAKE_SETS(YDODB,-1,NOBTOT,0)
ELSE
  IOBTOT = NTSLTOB(KSLOT)
  IOFFTOT = NTSLTOBOFF(KSLOT)
  CALL YOBSET%MAKE_SETS(YDODB,KSLOT,IOBTOT,IOFFTOT)
ENDIF

WRITE(NULOUT,*) ' Total number of observation sets: ',YOBSET%NUMBER_OF_SETS()

!*      1.2. MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!       PRESET CURRENT OBS SET NUMBER (NUMERO)
!       THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!       AND THE RELATIVELY INEXPENSIVE SCAT WILL BE DONE LAST

CALL TASKOB(YDEPHY,YDML_PHY_MF,YOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDODB,CDOBJOB)

! Sets are automatically deallocated by Fortran automatic "finalise" except for: 
#if defined (__GFORTRAN__)
CALL YOBSET%DESTROY
#endif

CALL GSTATS(40,1)

!*    ------------------------------------------------------------------
!*    2. CORRELATED OBSERVATION ERRORS
!        -----------------------------

!*      2.1. TIME CORRELATED SYNOP/DRIBU

IF(KSLOT == NACTIM .AND. NACTIM > 1 .AND. LTC) THEN
  CALL GSTATS(90,0)
  CALL COMTC(YDJOT)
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
    CALL YDGOM5%PRINT_RMS

  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSV',1,ZHOOK_HANDLE)
END SUBROUTINE OBSV
