!OPTION! -pvctl noouterunroll -pvctl noouterstrip
SUBROUTINE TASKOBAD(YDEPHY,YDML_PHY_MF,YDOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,YDODB)
!****-------------------------------------------------------------------
!**** *TASKOBAD* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBAD*
!**   ---------   OR *CALL TSKSTART(.,TASKOB)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS.  
!     ----------

!     Author: Mats Hamrud 
!     Date  : 97-02-21   (from TASKOB adjoint option)

!     MODIFICATIONS
!     -------------
!     M.Hamrud      :  01-Oct-2003 CY28 Cleaning
!     Paul Burton   :  10-Sep-2004 Reproducible sat. bias parameters  
!     Sean Healy    :  14-Mar-2005 Changes for 2d operators
!     S. Saarinen   :  26-Sep-2007 Obs. group based Dr.Hook'ing in KSET-loop
!     D. Dee        :  10-Oct-2008 generalise VarBC
!     S. Saarinen   :  16-Nov-2007 Added ZTIMER to dynamically load balance the KSET-loop
!     E. Sevault    :  18-May-2009 SX9 compiler workaround : optimisations
!            "outerunroll" and "outerstrip" manually switched off to prevent
!            unexpected numerical variations. Note that this workaround may
!            be irrelevent when the source code of this subroutine is deeply re-written.
!    G. Mozdzynski  :  03-Jun-2009 VarBC reproducibility rework
!    T. Wilhelmsson :  26-Feb-2010 More VarBC reproducibility rework
!    A. Geer        :  21-Jul-2010 VarBC stuff moved to varbc module
!    A. Geer        :  05-Jan-2012 New allsky obstype / remove hardcoded obstypes
!    A. Geer        :  28-May-2012 GOM rewrite
!    C. Lupu        :  19-Nov-2014 Updates to sensors and platform lists from rttov_consts
!    A. Geer           27-Apr-2015 Pre-OOPS restructuring of observations
!    A. Geer           27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!    A. Geer           12 Oct 2015  Encapsulate observation sets
!    T. Montmerle      20 Oct 2015: Add departure_jotl, implementation of the call to the new HOPAD
!    A. Geer           11-Feb-2016 Supergom object for model<->observation space interpolation
!-----------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY   , ONLY : TEPHY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMDIMO  , ONLY : L_TASKOBAD_USE_SORTED_TIMES
USE OML_MOD  , ONLY : OML_INIT_LOCK, OML_MAX_THREADS, OML_MY_THREAD
USE YOMVAR   , ONLY : LVARBC
USE ECSORT_MIX,ONLY : KEYSORT
USE YOMMP0   , ONLY : MYPROC
USE YOMLUN   , ONLY : NULOUT
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE TOVSCV_MOD ,ONLY: TOVSCV
USE OBSOP_SETS, ONLY : CLASS_OBSOP_SETS
USE DBASE_MOD, ONLY : DBASE

!-----------------------------------------------------------------------
IMPLICIT NONE

TYPE(TEPHY),                 INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE), INTENT(INOUT) :: YDML_PHY_MF
TYPE(CLASS_OBSOP_SETS),      INTENT(IN)    :: YDOBSET
TYPE(JO_TABLE),              INTENT(IN)    :: YDJOT
TYPE(CLASS_VARBC),           INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)               , INTENT(IN)    :: YDTCV5
TYPE(CLASS_SUPERGOM),        INTENT(IN)    :: YDGOM5
TYPE(CLASS_SUPERGOM),        INTENT(INOUT) :: YDGOM
TYPE(TOVSCV)               , INTENT(INOUT) :: YDTCV
CLASS(DBASE),                INTENT(INOUT) :: YDODB

REAL(KIND=JPRB) :: TIMEF, ZT
REAL(KIND=JPRB), ALLOCATABLE, SAVE :: ZTIMER(:,:) ! Note : never released, but a small array
INTEGER(KIND=JPIM) :: ICSET,JSET
INTEGER(KIND=JPIM) :: ITHRMAX,IRET,ISETOT

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------

#include "taskobad_thread.intfb.h"

IF (LHOOK) CALL DR_HOOK('TASKOBAD',0,ZHOOK_HANDLE)

ISETOT=YDOBSET%NUMBER_OF_SETS()

IF (LVARBC) CALL YDVARBC%SUM_INITIALISE(ISETOT)

! GET NEXT OBSERVATION SET NUMBER (LOOP START)
! COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

ITHRMAX = OML_MAX_THREADS()
IF (ITHRMAX > 1 .AND. L_TASKOBAD_USE_SORTED_TIMES) THEN
  IF (ALLOCATED(ZTIMER)) THEN
    CALL KEYSORT(IRET, ZTIMER, ISETOT, KEY=2) ! "2" := smallest time at the top
    IF(MYPROC==1)THEN
      DO JSET=1,ISETOT
        ICSET=ZTIMER(JSET,1)
        WRITE(NULOUT,'("TASKOBAD: SET=",I6," TIME=",F10.3)')ICSET,ZTIMER(JSET,2)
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

! Initialise GOM adjoints to zero 
CALL YDGOM%SET_ZERO

CALL GSTATS(1062,0)

!!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!!$OMP&PRIVATE(JSET,ICSET,ZT)
DO JSET=ISETOT,1,-1
  IF (ITHRMAX > 1 .AND. L_TASKOBAD_USE_SORTED_TIMES) THEN
    ZT = TIMEF()
    ICSET = ZTIMER(JSET,1)
  ELSE
    ICSET = JSET
  ENDIF

  CALL TASKOBAD_THREAD(YDEPHY,YDML_PHY_MF,YDODB,YDOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDGOM,YDTCV,ICSET)

  IF (ITHRMAX > 1 .AND. L_TASKOBAD_USE_SORTED_TIMES) THEN
    ZTIMER(JSET,2) = TIMEF() - ZT
  ENDIF

ENDDO
!!$OMP END PARALLEL DO

CALL GSTATS(1062,1)
CALL GSTATS_BARRIER(756)

IF (LVARBC) CALL YDVARBC%SUM_COMPLETE(ISETOT)

IF (LHOOK) CALL DR_HOOK('TASKOBAD',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOBAD
