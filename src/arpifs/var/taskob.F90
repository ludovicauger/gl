!OPTION! -pvctl noouterunroll -pvctl noouterstrip
SUBROUTINE TASKOB(YDEPHY,YDML_PHY_MF,YDOBSET,YDJOT,YDVARBC,YDTCV5,YDGOM5,YDODB,CDOBJOB,YDGOM)
!****-------------------------------------------------------------------
!**** *TASKOB* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOB(CDOBJOB)*
!**   ---------   OR *CALL TSKSTART(.,TASKOB,CDOBJOB)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         CDOBJOB: switch to select direct/TL/AD Jo computations
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS.
!     ----------

!     Author: Jean Pailleux
!     Date  : 90-02-05

!     MODIFICATIONS
!     -------------
!     M.Hamrud      :  01-Oct-2003 CY28 Cleaning
!     Paul Burton   :  10-Sep-2004 Reproducible sat. bias parameters
!     Sean Healy    :  14-03-2005 Changes for 2d operators
!     Gabor Radnoti :  21-02-2006 Double scan for correlated obs error model
!     D. Salmond    :  31-Aug-2007 Array syntax expressions must be conformant
!     S. Saarinen   :  26-Sep-2007 Obs. group based Dr.Hook'ing in KSET-loop
!     S. Saarinen   :  16-Nov-2007 Added ZTIMER to dynamically load balance the KSET-loop
!     D. Tan        :  05-Mar-2008 New OMP loop for Aeolus Level-2B processing
!     D. Tan        :  09-Sep-2008 Unsetup after Aeolus Level-2B processing
!     D. Dee        10-Oct-2008 generalise VarBC
!     D. Li         04-Dec-2008 VarBC histogram calc fix.
!     E. Sevault 18-May-2009 : SX9 compiler workaround : optimisations
!            "outerunroll" and "outerstrip" manually switched off to prevent
!            unexpected numerical variations. Note that this workaround may
!            be irrelevent when the source code of this subroutine is deeply re-written.
!     G. Mozdzynski  03-Jun-2009 VarBC reproducibility rework
!     A. Geer        07-Sep-2009 VarBC predictor covariances moved to varbc_pred
!     T. Wilhelmsson 26-Feb-2010 More VarBC reproducibility rework
!     A. Geer        21-Jul-2010 VarBC stuff moved to varbc module
!     A. Geer        17-Jun-2011 gom/gom5 cleaning in calls to hretr/hop etc.
!     M. Rennie      16-Jun-2011 New obstype (LIDAR) for aeolus
!     A. Geer        05-Jan-2012 New allsky obstype / remove hardcoded obstypes
!     A. Geer        26-Mar-2012 GOM modernisation
!     J. Munoz       15-May-2012 Introduce switch for only monitoring family
!     M. Rennie      13-Apr-2012 Change logic for Aeolus AUX_MET data
!     C. Lupu        19-Nov-2014 Updates to sensors and platform lists from rttov_consts    
!     A. Geer        27-Apr-2015 Pre-OOPS restructuring of observations
!     A. Geer        27-Jul-2015 More OOPS cleaning: VARBC and GOM plus
!     A. Geer        12-Oct-2015 Encapsulate sets in an object
!     T. Montmerle   05-Nov-2015 Add DEPARTURE_JOTL/AD subtoutines, update calls of the new HOPTL/AD
!     N. Bormann     02-Feb-2016 Modifications for slant-path radiative transfer
!     A. Geer        11-Feb-2016 Supergom object for model<->observation space interpolation
!     M. Rennie      24-Feb-2016 Tidy up Aeolus AUX_MET calls
!     A. Geer        14-Apr-2016 Export OMP loop contents to avoid Cray OMP PRIVATE memory crashes
!****-------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY               , ONLY : TEPHY
USE PARKIND1             , ONLY : JPIM, JPRB
USE YOMHOOK              , ONLY : LHOOK, DR_HOOK
USE YOMDIMO              , ONLY : L_TASKOB_USE_SORTED_TIMES
USE JO_TABLE_MOD         , ONLY : JO_TABLE
USE YOMCOCTP             , ONLY : NLIDAR
USE YOMCT0               , ONLY : LSCREEN  ,LCANARI, LMONITORING
USE YOMLUN               , ONLY : NULOUT, NULERR
USE OML_MOD              , ONLY : OML_INIT_LOCK, OML_MAX_THREADS, OML_MY_THREAD
USE YOMVAR               , ONLY : LVARBC, LAEOLUSAMD, LMONITOR_OBSTATFC, NUPTRA
USE YOMCOSJO             , ONLY : LOBSCOR, OBSCOR_AUX, NBCORBLK, NOTVAR
USE YOMVRTL              , ONLY : LTLINT   ,LOBSTL  
USE ECSORT_MIX           , ONLY : KEYSORT
USE YOMMP0               , ONLY : MYPROC
USE GOM_PLUS             , ONLY : TYPE_GOM_PLUS, GOM_PLUS_DESTROY
USE TOVSCV_MOD           , ONLY : TOVSCV
USE SUPERGOM_CLASS       , ONLY : CLASS_SUPERGOM
USE VARBC_CLASS          , ONLY: CLASS_VARBC
USE OBSOP_SETS           , ONLY : CLASS_OBSOP_SETS, TYPE_SET_INFO, LEN_SET_NAME
USE TESTVAR_MIX          , ONLY : LGOM_PLUS_DUMP, LHOP_RESULTS
USE YOMHOP_RESULTS       , ONLY : THOP_RESULTS
USE DBASE_MOD            , ONLY : DBASE

IMPLICIT NONE

TYPE(TEPHY)                , INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE), INTENT(INOUT) :: YDML_PHY_MF
TYPE(CLASS_OBSOP_SETS)     , INTENT(IN)    :: YDOBSET
TYPE(JO_TABLE)             , INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)          , INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)               , INTENT(IN)    :: YDTCV5
TYPE(CLASS_SUPERGOM)       , INTENT(IN)    :: YDGOM5
CLASS(DBASE)               , INTENT(INOUT) :: YDODB
CHARACTER(LEN=2)           , INTENT(IN)    :: CDOBJOB 
TYPE(CLASS_SUPERGOM)       , INTENT(INOUT), OPTIONAL :: YDGOM

TYPE(TYPE_GOM_PLUS):: YGP5 ! Trajectory
TYPE(TYPE_GOM_PLUS):: YGP  ! Perturbation 
TYPE(TYPE_SET_INFO):: YSET

LOGICAL :: LLOBDI,LLOBTL,LLOBAD
LOGICAL :: LLSCREEN

INTEGER(KIND=JPIM) :: ICSET,JSET
INTEGER(KIND=JPIM) :: ITHRMAX,IRET
INTEGER(KIND=JPIM) :: ISCAN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_KSET_LOOP
REAL(KIND=JPRB) :: ZHOOK_JSET
REAL(KIND=JPRB) :: TIMEF, ZT
REAL(KIND=JPRB), ALLOCATABLE :: ZHOFX(:,:), ZBIAS(:,:) 
REAL(KIND=JPRB), ALLOCATABLE, SAVE :: ZTIMER(:,:) ! Note : never released, but a small array
CHARACTER(LEN=LEN_SET_NAME) :: CLOBSGRP
TYPE(THOP_RESULTS) :: YHOP_RESULTS

INTEGER(KIND=JPIM) :: IU, ISETOT
CHARACTER(LEN=100) :: CFILENAME

#include "abor1.intfb.h"
!#include "hop.intfb.h"
#include "taskob_thread.intfb.h"
!#include "departure_jo.intfb.h"
!#include "departure_jotl.intfb.h"
!#include "departure_joad.intfb.h"
#include "hretr_aeolus.intfb.h"
#include "obscor_sumup_scalp.intfb.h"

!****-------------------------------------------------------------------
!        0.        Initialize job configuration
!                  ----------------------------
IF (LHOOK) CALL DR_HOOK('TASKOB',0,ZHOOK_HANDLE)

LLSCREEN= LSCREEN .AND. .NOT.LMONITOR_OBSTATFC

ITHRMAX=OML_MAX_THREADS()
LLOBDI = .FALSE.
LLOBTL = .FALSE.
LLOBAD = .FALSE.
IF ((CDOBJOB == 'DI').OR.(CDOBJOB == 'DA')) LLOBDI = .TRUE.
IF (LTLINT.AND.LOBSTL) LLOBDI = .FALSE.
IF  (CDOBJOB == 'TA')                       LLOBTL = .TRUE.
IF ((CDOBJOB == 'DA').OR.(CDOBJOB == 'TA')) LLOBAD = .TRUE.
IF(.NOT.(LLOBDI.OR.LLOBTL.OR.LLOBAD)) THEN
  WRITE(NULERR,*) 'ERROR TASKOB : UNKNOWN JO CONF. ',CDOBJOB
  CALL ABOR1('ERROR TASKOB : UNKNOWN JO CONFIGURATION')
ENDIF
IF (CDOBJOB/='DI') THEN
  WRITE(NULERR,*)'TASKOB: CDOBJOB=',CDOBJOB
  CALL ABOR1('ERROR TASKOB: Unused CDOBJOB option')
ENDIF

ISETOT=YDOBSET%NUMBER_OF_SETS()

!****-------------------------------------------------------------------

! Allocate space to the component parts of the satellite bias
! parameters (PARAMS_COMP) which will be summed in a 
! reproducible manner after the JSET loop

IF (LVARBC .AND. LLOBAD) CALL  YDVARBC%SUM_INITIALISE(ISETOT)
IF (LVARBC .AND. LSCREEN) CALL YDVARBC%HIST_INITIALISE

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

IF (ITHRMAX > 1 .AND. L_TASKOB_USE_SORTED_TIMES) THEN
  IF (ALLOCATED(ZTIMER)) THEN
    CALL KEYSORT(IRET, ZTIMER, ISETOT, KEY=2) ! "2" := smallest time at the top
    IF(MYPROC==1)THEN
      DO JSET=1,ISETOT
        ICSET=ZTIMER(JSET,1)
        WRITE(NULOUT,'("TASKOB  : SET=",I6," TIME=",F10.3)')ICSET,ZTIMER(JSET,2)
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

CALL GSTATS(1060,0)
IF (LOBSCOR .AND. LLOBTL) THEN
  ISCAN=2
  ALLOCATE(OBSCOR_AUX(ISETOT,NBCORBLK))
ELSE
  ISCAN=1
ENDIF

<<<<<<< HEAD
IF (LAEOLUSAMD) THEN  !get Aeolus AUX_MET data
  ! OMP loop for Aeolus Level-2B processing
  !$OMP PARALLEL &
  !$OMP&PRIVATE(JSET,ICSET,YSET,ZHOOK_KSET_LOOP)
  !$OMP DO SCHEDULE(DYNAMIC,1)
  AEOLUS_KSET_LOOP: DO JSET=ISETOT,1,-1
    IF (LHOOK) CALL DR_HOOK('TASKOB>AEOLUS_KSET_LOOP',0,ZHOOK_KSET_LOOP)
    ICSET = JSET
    CALL GET_SET_INFO(YDOBSET,ICSET,YSET)
=======
! Support for HOP_DRIVER - dump results to file for external test harness comparison
IF(LHOP_RESULTS) CALL YHOP_RESULTS%CREATE(YDOBSET)

!$OMP PARALLEL DO ORDERED SCHEDULE(DYNAMIC,1) &
!$OMP&PRIVATE(JSET,ICSET,YSET,YGP5,ZT,ZHOOK_KSET_LOOP)
DO JSET=ISETOT,1,-1
>>>>>>> mf-CY46T1_bf.02

  IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP',0,ZHOOK_KSET_LOOP)

  IF (ITHRMAX > 1 .AND. L_TASKOB_USE_SORTED_TIMES) THEN
    ZT = TIMEF()
    ICSET = ZTIMER(JSET,1)
  ELSE
    ICSET = JSET
  ENDIF

<<<<<<< HEAD
    CLOBSGRP = SET_NAME(YDOBSET,ICSET,'TASKOB1')
    IF (LHOOK) CALL DR_HOOK(CLOBSGRP,0,ZHOOK_JSET)
    
    CALL GET_SET_INFO(YDOBSET,ICSET,YSET)

    ! AJGDB this distinction on SFC op needs to be removed eventually:
    ! (special case surface behaviour should be implented in the sfc. obs op.)
    LL_SFC_OP=ANY(YSET%OBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/))

    IF(YSET%MXBDY /= 0) THEN
      CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP5,GOM,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP)
      ALLOCATE(ZHOFX(YSET%LNSET,YSET%MXBDY))
      ALLOCATE(ZBIAS(YSET%LNSET,YSET%MXBDY))
      IF (LLOBDI) THEN
        IF (.NOT.(LTLINT.AND.LOBSTL)) THEN
          CALL HOP(YGP5,YDVARBC,YSET,ZHOFX,ZBIAS,NOTVAR=NOTVAR)
          CALL DEPARTURE_JO(YGP5,YSET,ZHOFX)
        ENDIF
      ENDIF
      IF (LLOBTL) THEN
        CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP5,GOM,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP)
        CALL HOP(YGP5,YDVARBC,YSET,ZHOFX,ZBIAS,YDGP_TL=YGP,NOTVAR=NOTVAR)
        CALL DEPARTURE_JOTL(YGP5,YSET,ZHOFX,1)
        CALL GOM_PLUS_DESTROY(YGP)
      ENDIF
      IF (LLOBAD .AND. ISCAN/=2) THEN
        CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP,GOM,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP,&
          & GP5=YGP5,G5=GOM5,LD_AD=.TRUE.,LD_ALLOC_ONLY=.TRUE.)
        CALL DEPARTURE_JOAD(YGP5,YSET,ZHOFX)
        CALL HOP(YGP5,YDVARBC,YSET,ZHOFX,ZBIAS,YDGP_AD=YGP,NOTVAR=NOTVAR)
        CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP,GOM,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP,&
          & GP5=YGP5,G5=GOM5,LD_AD=.TRUE.)
        CALL GOM_PLUS_DESTROY(YGP)
      ENDIF
      CALL GOM_PLUS_DESTROY(YGP5)
      DEALLOCATE(ZHOFX,ZBIAS)
    ENDIF
    
    IF (LHOOK) CALL DR_HOOK(CLOBSGRP,1,ZHOOK_JSET)
    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP',1,ZHOOK_KSET_LOOP)
    IF (ITHRMAX > 1 .AND. L_TASKOB_USE_SORTED_TIMES) THEN
      ZTIMER(JSET,2) = TIMEF() - ZT
    ENDIF
=======
  IF (.NOT. LAEOLUSAMD) THEN
    ! Normal route
    CALL TASKOB_THREAD(YDEPHY,YDML_PHY_MF,YDODB,YDOBSET,YDVARBC,YDTCV5,YDGOM5,YDGOM,ICSET,&
      & KSCAN=1,LDDI=LLOBDI,LDTL=LLOBTL,LDAD=LLOBAD.AND.ISCAN/=2,&
      & YDHOP_RESULTS=YHOP_RESULTS, YDJOT=YDJOT)
  ELSE
    ! Extract Aeolus AUX_MET data to ODB
    YSET = YDOBSET%INFORM(ICSET)
    CALL YDGOM5%MODEL_AT_OBS(YDEPHY,YDML_PHY_MF,YSET,YGP5)
    CALL HRETR_AEOLUS(YDODB,YGP5,YSET)
    CALL GOM_PLUS_DESTROY(YGP5)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP',1,ZHOOK_KSET_LOOP)
  IF (ITHRMAX > 1 .AND. L_TASKOB_USE_SORTED_TIMES) THEN
    ZTIMER(JSET,2) = TIMEF() - ZT
  ENDIF
>>>>>>> mf-CY46T1_bf.02

ENDDO
!$OMP END PARALLEL DO

! Dump GOMs & results for offline use in test harness (e.g. hop_driver)
IF(LGOM_PLUS_DUMP) CALL YDGOM5%OFFLINE_DUMP(YDEPHY,YDML_PHY_MF,YDOBSET,'traj')
IF(LHOP_RESULTS)   CALL YHOP_RESULTS%DUMP('traj')

! SCREENING tasks are unnecessary if producing Aeolus AUX_MET data
IF (LAEOLUSAMD) LSCREEN=.FALSE.

IF (ISCAN==2) THEN
  !   OBSCOR_AUX  ------->  OBSCOR_SCALPR ! (DM-LOCAL, POINT-WISE PRODUCTS--> INNER PRODUCT)
  CALL OBSCOR_SUMUP_SCALP(ISETOT)
  DEALLOCATE(OBSCOR_AUX)

  ! second scan...
  !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
  !$OMP&PRIVATE(JSET,ZHOOK_KSET_LOOP)
  DO JSET=ISETOT,1,-1
    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP_2',0,ZHOOK_KSET_LOOP)

    CALL TASKOB_THREAD(YDEPHY,YDML_PHY_MF,YDODB,YDOBSET,YDVARBC,YDTCV5,YDGOM5,YDGOM,JSET,&
      & KSCAN=2,LDDI=.FALSE.,LDTL=.TRUE.,LDAD=LLOBAD)

    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP_2',1,ZHOOK_KSET_LOOP)
  ENDDO
  !$OMP END PARALLEL DO

ENDIF 

CALL GSTATS(1060,1)
CALL GSTATS_BARRIER(754)

IF (LVARBC .AND. LSCREEN) CALL YDVARBC%HIST_COMPLETE
IF (LVARBC .AND. LLOBAD)  CALL YDVARBC%SUM_COMPLETE(ISETOT)

! Avoid going through blacklist if running monitoring family (currently only setup for SMOS)
IF (LMONITORING) LSCREEN=.FALSE.

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOB',1,ZHOOK_HANDLE)

END SUBROUTINE TASKOB
