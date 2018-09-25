SUBROUTINE TASKOBTL(YDEPHY,YDML_PHY_MF,YDOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,YDODB)
!****-------------------------------------------------------------------
!**** *TASKOBTL* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBTL*
!**   ---------   OR *CALL TSKSTART(.,TASKOBTL)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS.  
!     ----------

!     Author: Mats Hamrud 
!     Date  : 97-02-21   (from TASKOB, tangent linear option)

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Burton   :  09/11/04 Thread-safe LVARBC code
!        S. Healy   :  14/03/05 Changes for 2d operators
!        G. Radnoti :  21/02/06 Double scan for correlated obs error model
!     S. Saarinen   :  26-Sep-2007 Obs. group based Dr.Hook'ing in KSET-loop
!     S. Saarinen   :  16-Nov-2007 Added ZTIMER to dynamically load balance the KSET-loop
!     A. Geer       :  05-Jan-2012 New allsky obstype / remove hardcoded obstypes
!        J Hague    :  02-May-2012 Updated for new_gom
!      C. Lupu        :  19-Nov-2014 Updates to sensors and platform lists from rttov_consts
!     A. Geer          27-Apr-2015 Pre-OOPS restructuring of observations
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      A. Geer       12 Oct 2015  Encapsulate observation sets
!      T. Montmerle  20 Oct 2015: Add departure_jotl, Implementation of the call to the new HOPTL
!     A. Geer        11-Feb-2016 Supergom object for model<->observation space interpolation
!-----------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY               , ONLY : TEPHY
USE PARKIND1             , ONLY : JPIM, JPRB
USE YOMHOOK              , ONLY : LHOOK, DR_HOOK
USE YOMDIMO              , ONLY : L_TASKOBTL_USE_SORTED_TIMES
USE OML_MOD              , ONLY : OML_MAX_THREADS, OML_INIT_LOCK, OML_MY_THREAD
USE YOMCOSJO             , ONLY : LOBSCOR, OBSCOR_AUX, NBCORBLK
USE JO_TABLE_MOD         , ONLY : JO_TABLE
USE ECSORT_MIX           , ONLY : KEYSORT
USE YOMMP0               , ONLY : MYPROC
USE YOMLUN               , ONLY : NULOUT
USE SUPERGOM_CLASS       , ONLY : CLASS_SUPERGOM
USE VARBC_CLASS          , ONLY : CLASS_VARBC
USE TOVSCV_MOD           , ONLY : TOVSCV
USE OBSOP_SETS           , ONLY : CLASS_OBSOP_SETS
USE YOMVAR               , ONLY : NSIM4D, NUPTRA
USE TESTVAR_MIX          , ONLY : LGOM_PLUS_DUMP, LHOP_RESULTS
USE YOMHOP_RESULTS       , ONLY : THOP_RESULTS
USE DBASE_MOD            , ONLY : DBASE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEPHY)                , INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE), INTENT(INOUT) :: YDML_PHY_MF
TYPE(CLASS_OBSOP_SETS)     , INTENT(IN)    :: YDOBSET
TYPE(JO_TABLE)             , INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)          , INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)               , INTENT(IN)    :: YDTCV5
TYPE(CLASS_SUPERGOM)       , INTENT(IN)    :: YDGOM5
TYPE(CLASS_SUPERGOM)       , INTENT(IN)    :: YDGOM
TYPE(TOVSCV)               , INTENT(IN)    :: YDTCV
CLASS(DBASE)               , INTENT(INOUT) :: YDODB

REAL(KIND=JPRB) :: ZHOOK_KSET_LOOP
REAL(KIND=JPRB) :: TIMEF, ZT
REAL(KIND=JPRB), ALLOCATABLE, SAVE :: ZTIMER(:,:)
INTEGER(KIND=JPIM) :: ICSET,JSET,ISCAN
INTEGER(KIND=JPIM) :: IRET, ISETOT, ITHRMAX
LOGICAL :: LL_DEBUG_DUMP
TYPE(THOP_RESULTS) :: YHOP_RESULTS ! For offline test harness

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------

#include "taskobtl_thread.intfb.h"
#include "obscor_sumup_scalp.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOBTL',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

ISETOT=YDOBSET%NUMBER_OF_SETS()

ITHRMAX = OML_MAX_THREADS()
IF (ITHRMAX > 1 .AND. L_TASKOBTL_USE_SORTED_TIMES) THEN
  IF (ALLOCATED(ZTIMER)) THEN
    CALL KEYSORT(IRET, ZTIMER, ISETOT, KEY=2) ! "2" := smallest time at the top
    IF(MYPROC==1)THEN
      DO JSET=1,ISETOT
        ICSET=ZTIMER(JSET,1)
        WRITE(NULOUT,'("TASKOBTL: SET=",I6," TIME=",F10.3)')ICSET,ZTIMER(JSET,2)
      ENDDO
    ENDIF
  ELSE
    !$ CALL OML_INIT_LOCK()
    ZT = TIMEF() ! Make sure the timer has been initialized outside the OpenMP-region
    ALLOCATE(ZTIMER(ISETOT,2))
    DO JSET=1,ISETOT
      ZTIMER(JSET,1) = JSET
      ZTIMER(JSET,2) = 0.0_JPRB
    ENDDO
  ENDIF
ENDIF

CALL GSTATS(1061,0)
ISCAN=1
IF (LOBSCOR) THEN
  ISCAN=2
  ALLOCATE(OBSCOR_AUX(ISETOT,NBCORBLK))
ENDIF

LL_DEBUG_DUMP=LGOM_PLUS_DUMP .AND. NSIM4D==1 .AND. NUPTRA==0
IF(LL_DEBUG_DUMP.AND.LHOP_RESULTS) CALL YHOP_RESULTS%CREATE(YDOBSET)

!!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!!$OMP& PRIVATE(JSET,ICSET,ZT)
DO JSET=ISETOT,1,-1

  IF (ITHRMAX > 1 .AND. L_TASKOBTL_USE_SORTED_TIMES) THEN
    ZT = TIMEF()
    ICSET = ZTIMER(JSET,1)
  ELSE
    ICSET = JSET
  ENDIF

  CALL TASKOBTL_THREAD(YDEPHY,YDML_PHY_MF,YDODB,YDOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,ICSET,YHOP_RESULTS)

  IF (ITHRMAX > 1 .AND. L_TASKOBTL_USE_SORTED_TIMES) THEN
    ZTIMER(JSET,2) = TIMEF() - ZT
  ENDIF

ENDDO
!!$OMP END PARALLEL DO
CALL GSTATS(1061,1)

IF(LL_DEBUG_DUMP) THEN
  ! Dump GOMs for offline use in test harness (e.g. hop_driver)
  CALL YDGOM5%OFFLINE_DUMP(YDEPHY,YDML_PHY_MF,YDOBSET,'mintraj')
  CALL YDGOM%OFFLINE_DUMP(YDEPHY,YDML_PHY_MF,YDOBSET,'tl',YDGOM5)

  ! Dump hop output for comparison to hop_driver output
  IF(LHOP_RESULTS) CALL YHOP_RESULTS%DUMP('tl')
ENDIF

!CALL GSTATS(1791,0)
IF (LOBSCOR)THEN
  !   OBSCOR_AUX  ------->  OBSCOR_SCALPR (DM-LOCAL, POINT-WISE PRODUCTS--> INNER PRODUCT)
  CALL OBSCOR_SUMUP_SCALP(ISETOT)
  DEALLOCATE(OBSCOR_AUX)
ENDIF
!CALL GSTATS(1791,1)

IF (ISCAN == 2) THEN

  ! second scan...
  CALL GSTATS(1067,0)
  !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
  !$OMP& PRIVATE(JSET,ICSET)
  DO JSET=ISETOT,1,-1
    IF (LHOOK) CALL DR_HOOK('TASKOBTL>KSET_LOOP_2',0,ZHOOK_KSET_LOOP)
    ICSET = JSET
    CALL TASKOBTL_THREAD(YDEPHY,YDML_PHY_MF,YDODB,YDOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,ICSET)
    IF (LHOOK) CALL DR_HOOK('TASKOBTL>KSET_LOOP_2',1,ZHOOK_KSET_LOOP)
  ENDDO
  !$OMP END PARALLEL DO
  CALL GSTATS(1067,1)

ENDIF

CALL GSTATS_BARRIER(755)

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TASKOBTL',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOBTL
