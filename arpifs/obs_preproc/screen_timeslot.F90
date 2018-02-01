SUBROUTINE SCREEN_TIMESLOT(YDEPHY,YDDIMF,YDML_PHY_MF,KNCHEM_ASSIM,YDODB,YDGOM5,KTSLOT,KOBTOT,KOFFTOT,LDPRINT,LD_F_SCR_WORK_TS,YDJOT)

! Parallel part of the screening: one timeslot

! Modifications.
! --------------
! 05-Apr-2016  Alan Geer        First version, exported from "screen" to avoid
!                               Cray/OMP threadprivate/object clashes and because 
!                               it's much nicer to subroutine threaded code anyway.

USE YOMDIMF               , ONLY : TDIMF 
USE MODEL_PHYSICS_MF_MOD  , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY                , ONLY : TEPHY
USE PARKIND1              , ONLY : JPIM     ,JPRB
USE YOMHOOK               , ONLY : LHOOK,   DR_HOOK
USE JO_TABLE_MOD          , ONLY : JO_TABLE
USE YOMLUN                , ONLY : NULOUT
USE OBSOP_SETS            , ONLY : CLASS_OBSOP_SETS
USE SUPERGOM_CLASS        , ONLY : CLASS_SUPERGOM
USE DBASE_MOD             , ONLY : DBASE
USE YOMDB

IMPLICIT NONE

TYPE(TEPHY)                 ,INTENT(INOUT) :: YDEPHY
TYPE(TDIMF)                 ,INTENT(INOUT) :: YDDIMF
TYPE(MODEL_PHYSICS_MF_TYPE) ,INTENT(INOUT) :: YDML_PHY_MF
INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KNCHEM_ASSIM
CLASS(DBASE)                ,INTENT(INOUT) :: YDODB
TYPE(CLASS_SUPERGOM)        ,INTENT(IN)    :: YDGOM5
INTEGER(KIND=JPIM)          ,INTENT(IN)    :: KTSLOT,KOBTOT,KOFFTOT
LOGICAL                     ,INTENT(IN)    :: LDPRINT,LD_F_SCR_WORK_TS
TYPE(JO_TABLE)              ,INTENT(INOUT) :: YDJOT

INTEGER(KIND=JPIM) :: IRET, INFO(1), ILEN
TYPE(CLASS_OBSOP_SETS)  :: YOBSET

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "decis.intfb.h"
#include "prsta.intfb.h"
#include "gefger.intfb.h"
#include "screen_final.intfb.h"

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('SCREEN_TIMESLOT',0,ZHOOK_HANDLE)

CALL YOBSET%MAKE_SETS(YDODB,KTSLOT,KOBTOT,KOFFTOT,LDTHSAFE_REPLICATION=.TRUE.)
WRITE(NULOUT,'(A,I3)')' SCREENING TIMESLOT ',KTSLOT

! Compute first guess errors in observation space
CALL GEFGER(YDEPHY,YDDIMF,YDML_PHY_MF,YDGOM5,KTSLOT,YOBSET)

! Make screening decisions
CALL DECIS(YDEPHY,YDDIMF,YDML_PHY_MF,KNCHEM_ASSIM,YDGOM5,KTSLOT,YOBSET)

! Collect and print screening statistics
IF(LDPRINT) THEN

  WRITE(NULOUT,'('' *** SCREEN_1; STATISTICS FOR ALL REPORTS'')')
  WRITE(NULOUT,'(''     ALL SETS'')')

  CALL GETDB('SCREEN',1,IRET,INFO,0, -1, KTSLOT, -1, -1, -1, -1)  
  IF(IRET == 0) THEN
    WRITE(NULOUT,'(''     NO (ANY) REPORTS AVAILABLE '')')
  ELSE
    WRITE(NULOUT,'(''     REPORTS (ANY) FOUND: '',I10)') IRET
  ENDIF
  ILEN = IRET

  CALL PRSTA(KTSLOT,.FALSE.,ILEN)

  CALL PUTDB('SCREEN',1,IRET,INFO,0)

ENDIF

IF(LD_F_SCR_WORK_TS) CALL SCREEN_FINAL(YOBSET,KTSLOT,YDJOT,LDBYTIMESLOT=.TRUE.)

! Sets are automatically deallocated by Fortran automatic "finalise" except for: 
#if defined (__GFORTRAN__)
CALL YOBSET%DESTROY
#endif

IF (LHOOK) CALL DR_HOOK('SCREEN_TIMESLOT',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SCREEN_TIMESLOT
