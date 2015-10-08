!OPTION! -pvctl noouterunroll -pvctl noouterstrip
SUBROUTINE TASKOB(YDGEOMETRY,YDVARBC,CDOBJOB)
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
!     C. Lupu        : 19-Nov-2014 Updates to sensors and platform lists from rttov_consts    
!     A. Geer        27-Apr-2015 Pre-OOPS restructuring of observations
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer       27 Jul 2015 More OOPS cleaning: VARBC and GOM plus
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!****-------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMO  , ONLY : L_TASKOB_USE_SORTED_TIMES
USE YOMCOCTP , ONLY : NLIDAR, NSATEM, NALLSKY, NSATOB,NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT
USE YOMCT0   , ONLY : LSCREEN  ,LCANARI, LMONITORING
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMOBSET , ONLY : MTYPOB, MLNSET, MMXBDY, NSETOT, MMAPOMM
USE OML_MOD  , ONLY : OML_INIT, OML_INIT_LOCK, OML_MAX_THREADS
USE YOMVAR   , ONLY : LVARBC, LAEOLUSAMD, LMONITOR_OBSTATFC
USE YOMECTAB , ONLY : NOBSPROFS
USE YOMCOSJO , ONLY : LOBSCOR, OBSCOR_AUX, NBCORBLK
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL  
USE YOMSATS  , ONLY : SATGRP_TABLE, SATOBGRP_TABLE,CHMETHOD, MXMETHOD
USE RTTOV_CONST  , ONLY : NINST, INST_NAME
USE ECSORT_MIX,ONLY : KEYSORT
USE YOMMP0   , ONLY : MYPROC
USE GOM_MOD  , ONLY : GOM, GOM5
USE GOM_PLUS,  ONLY : TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_DESTROY
USE VARBC_CLASS, ONLY: CLASS_VARBC
USE TESTVAR_MIX, ONLY: LHOP_RESULTS
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDOBJOB 

TYPE(TYPE_GOM_PLUS) :: YGP5

LOGICAL :: LLOBDI,LLOBTL,LLOBAD
LOGICAL :: LLSCREEN
LOGICAL :: LL_SFC_OP

INTEGER(KIND=JPIM) :: ICSET,ITYPOB,IDLEN,IMXBDY,JSET,JBGRP,IHORIZ
INTEGER(KIND=JPIM) :: IGRP,ISENSOR,IMETHOD,ICODETYPE,ISATID
INTEGER(KIND=JPIM) :: J,JBIN,ITHRMAX,IRET
INTEGER(KIND=JPIM) :: ISCAN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_KSET_LOOP
REAL(KIND=JPRB) :: ZHOOK_JSET
REAL(KIND=JPRB) :: TIMEF, ZT
REAL(KIND=JPRB), ALLOCATABLE, SAVE :: ZTIMER(:,:) ! Note : never released, but a small array
CHARACTER(LEN=40) :: CLOBSGRP

INTEGER(KIND=JPIM) :: IU
CHARACTER(LEN=100) :: CFILENAME

#include "abor1.intfb.h"
#include "hop.intfb.h"
#include "hopad.intfb.h"
#include "hoptl.intfb.h"
#include "hretr.intfb.h"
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

!****-------------------------------------------------------------------

! Allocate space to the component parts of the satellite bias
! parameters (PARAMS_COMP) which will be summed in a 
! reproducible manner after the JSET loop

IF (LVARBC .AND. LLOBAD) CALL  YDVARBC%SUM_INITIALISE(NSETOT)
IF (LVARBC .AND. LSCREEN) CALL YDVARBC%HIST_INITIALISE

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

IF (ALLOCATED(ZTIMER)) THEN
  IF (ITHRMAX > 1 .AND. L_TASKOB_USE_SORTED_TIMES) THEN
    CALL KEYSORT(IRET, ZTIMER, NSETOT, KEY=2) ! "2" := smallest time at the top
    IF(MYPROC==1)THEN
      DO JSET=1,NSETOT
        ICSET=ZTIMER(JSET,1)
        WRITE(NULOUT,'("TASKOB  : SET=",I6," TIME=",F10.3)')ICSET,ZTIMER(JSET,2)
      ENDDO
    ENDIF
  ENDIF
ELSE
!$ CALL OML_INIT_LOCK()
  ZT = TIMEF() ! Make sure the timer has been initialized outside the OpenMP-region
  ALLOCATE(ZTIMER(NSETOT,2))
  DO JSET=1,NSETOT
    ZTIMER(JSET,1) = JSET
    ZTIMER(JSET,2) = 0.0_JPRB
  ENDDO
ENDIF

CALL GSTATS(1060,0)
IF (LOBSCOR .AND. LLOBTL) THEN
  ISCAN=2
  ALLOCATE(OBSCOR_AUX(NSETOT,NBCORBLK))
ELSE
  ISCAN=1
ENDIF


IF (LAEOLUSAMD) THEN  !get Aeolus AUX_MET data
! OMP loop for Aeolus Level-2B processing
!$OMP PARALLEL &
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,IDLEN,IMXBDY,IHORIZ,&
!$OMP&        ZHOOK_KSET_LOOP,IGRP)
!$OMP DO SCHEDULE(DYNAMIC,1)
  AEOLUS_KSET_LOOP: DO JSET=NSETOT,1,-1
    IF (LHOOK) CALL DR_HOOK('TASKOB>AEOLUS_KSET_LOOP',0,ZHOOK_KSET_LOOP)
    ICSET = JSET

!*       1.1a  OBSERVATION TYPE, AND FIRST DIMENSION (SHOULD BE ODD)


!        1.1a.0 Check for Aeolus observations
    ITYPOB = MOD(MTYPOB(ICSET),100)
    IGRP   = MOD(MTYPOB(ICSET)/100,100) ! Consider MTYPOB(ICSET)/100
    ! LL_AEOLUS_SET = ( ITYPOB == NLIDAR ) .AND. ( IGRP == 2 )
    !IF ( .NOT. LL_AEOLUS_SET ) THEN
    IF ( .NOT. ( ( ITYPOB == NLIDAR ) .AND. ( IGRP == 1 ) ) ) THEN
      IF (LHOOK) CALL DR_HOOK('TASKOB>AEOLUS_KSET_LOOP',1,ZHOOK_KSET_LOOP)
      CYCLE AEOLUS_KSET_LOOP
    ENDIF

!        1.1a.1 Set string CLOBSGRP for Dr_Hook
  ! Redundant: WRITE(CLOBSGRP,*) 'TASKOB>OBSGRP=Aeolus'
  ! Redundant: IF (LHOOK) CALL DR_HOOK(CLOBSGRP,0,ZHOOK_JSET)

!        1.1a.2 Set arguments needed by HRETR_AEOLUS
    IDLEN = MLNSET(ICSET)

!            SECOND DIMENSION, COULD BE ZERO.
    IMXBDY = MAX(MMXBDY(ICSET),1)

! How many vertical profiles are required per observation

    IHORIZ = NOBSPROFS(ITYPOB) 

!*       1.1a.3      CALL THE APPROPRIATE OBS OPERATOR

    IF(LLSCREEN .OR. LCANARI) THEN
      CALL HRETR_AEOLUS(YDGEOMETRY,IDLEN,IMXBDY,ICSET,GOM)
    ENDIF
  
    IF (LHOOK) CALL DR_HOOK('TASKOB>AEOLUS_KSET_LOOP',1,ZHOOK_KSET_LOOP)
  ENDDO AEOLUS_KSET_LOOP
!$OMP END DO
!$OMP END PARALLEL
  LSCREEN=.FALSE.   !we are finished for LAEOLUSAMD=.true.
ENDIF !Aeolus get AUX_MET data

1000 FORMAT(A,A,":",I5.5,".",I2.2,".",I3.3,".",I2.2)

! Support for HOP_DRIVER external test harness: initialise an empty results file
! that will be filled in hop.F90
IF(LHOP_RESULTS) THEN
  WRITE(CFILENAME,'("hop_results",I4.4)') MYPROC
  OPEN(NEWUNIT=IU,FILE=CFILENAME,STATUS='NEW',ACTION='WRITE',FORM='FORMATTED')
  CLOSE(IU)
ENDIF

IF (.NOT. LAEOLUSAMD) THEN
!$OMP PARALLEL DO ORDERED SCHEDULE(DYNAMIC,1) &
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,IDLEN,IMXBDY,IHORIZ,JBGRP,ZT,LL_SFC_OP,YGP5,&
!$OMP&        ZHOOK_KSET_LOOP,ZHOOK_JSET,CLOBSGRP,IGRP,ISENSOR,IMETHOD,ICODETYPE,ISATID)
  DO JSET=NSETOT,1,-1
    ZT = TIMEF()
    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP',0,ZHOOK_KSET_LOOP)
    ICSET = ZTIMER(JSET,1)

!*       1.1  OBSERVATION TYPE, AND FIRST DIMENSION (SHOULD BE ODD)

    ITYPOB = MOD(MTYPOB(ICSET),100)
  
    IF ((ITYPOB == NSATEM) .OR. (ITYPOB == NALLSKY)) THEN ! ATOVS
      IGRP = MTYPOB(ICSET)/100
      ISENSOR = SATGRP_TABLE(IGRP)%SENSOR
      ICODETYPE = SATGRP_TABLE(IGRP)%CODETYPE
      ISATID = SATGRP_TABLE(IGRP)%BUFRID
      IF (ISENSOR >= 0 .AND. ISENSOR <= NINST-1) THEN
        WRITE(CLOBSGRP,1000)&
            & 'TASKOB>OBSGRP=',TRIM(INST_NAME(ISENSOR)),ISATID,ISENSOR,ICODETYPE,ITYPOB
      ELSE
        WRITE(CLOBSGRP,1000)&
            & 'TASKOB>OBSGRP=','<UNDEF>',ISATID,ISENSOR,ICODETYPE,ITYPOB
      ENDIF
    ELSEIF (ITYPOB == NSATOB) THEN ! SATOB
      IGRP = MTYPOB(ICSET)/100
      IMETHOD = SATOBGRP_TABLE(IGRP)%METHOD
      ICODETYPE = SATOBGRP_TABLE(IGRP)%CODETYPE
      ISATID = SATOBGRP_TABLE(IGRP)%BUFRID
      IF (IMETHOD >= 0 .AND. IMETHOD <= MXMETHOD) THEN
        WRITE(CLOBSGRP,1000)&
            & 'TASKOB>OBSGRP=',TRIM(CHMETHOD(IMETHOD)),ISATID,IMETHOD,ICODETYPE,ITYPOB
      ELSE
        WRITE(CLOBSGRP,1000)&
            & 'TASKOB>OBSGRP=','<UNDEF>',ISATID,IMETHOD,ICODETYPE,ITYPOB
      ENDIF
    ELSE ! ANY OTHER OBS.TYPE
      WRITE(CLOBSGRP,'(A,I2.2)') 'TASKOB>OBSGRP=',ITYPOB
    ENDIF
    IF (LHOOK) CALL DR_HOOK(CLOBSGRP,0,ZHOOK_JSET)
  
    IDLEN   = MLNSET(ICSET)

!            SECOND DIMENSION, COULD BE ZERO.
    IMXBDY = MAX(MMXBDY(ICSET),1)

! How many vertical profiles are required per observation

    IHORIZ = NOBSPROFS(ITYPOB) 

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

    ! AJGDB this distinction on SFC op needs to be removed eventually:
    ! (special case surface behaviour should be implented in the sfc. obs op.)
    LL_SFC_OP=ANY(ITYPOB == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/))
    CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP5,GOM,IDLEN,MMAPOMM(1:IDLEN,ICSET),ITYPOB,LL_SFC_OP)

    IF(LLSCREEN .OR. LCANARI) THEN
      CALL HRETR(YDGEOMETRY%YRDIMV,IDLEN,IMXBDY,ICSET,IHORIZ,YGP5,YDVARBC)
    ENDIF
    IF(MMXBDY(ICSET) /= 0) THEN
      IF(LLOBDI) THEN
        IF (.NOT.(LTLINT.AND.LOBSTL)) THEN
          CALL HOP(YDGEOMETRY%YRDIMV,YGP5,YDVARBC,IDLEN,IMXBDY,ICSET,IHORIZ)
        ENDIF
      ENDIF
      IF(LLOBTL) CALL HOPTL(YDGEOMETRY,YDVARBC,IDLEN,IMXBDY,ICSET,IHORIZ,1, GOM, GOM5)
      IF(LLOBAD .AND. ISCAN/=2) CALL HOPAD(YDGEOMETRY,YDVARBC,IDLEN,IMXBDY,ICSET,IHORIZ, GOM, GOM5)
    ENDIF
    IF (LHOOK) CALL DR_HOOK(CLOBSGRP,1,ZHOOK_JSET)
    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP',1,ZHOOK_KSET_LOOP)
    IF (ITHRMAX > 1 .AND. L_TASKOB_USE_SORTED_TIMES) THEN
      ZTIMER(JSET,2) = TIMEF() - ZT
    ENDIF

    CALL GOM_PLUS_DESTROY(YGP5)

  ENDDO
!$OMP END PARALLEL DO
ENDIF 

IF (ISCAN==2) THEN
!   OBSCOR_AUX  ------->  OBSCOR_SCALPR ! (DM-LOCAL, POINT-WISE PRODUCTS--> INNER PRODUCT)
    CALL OBSCOR_SUMUP_SCALP
    DEALLOCATE(OBSCOR_AUX)
! second scan...

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,IDLEN,IMXBDY,IHORIZ,JBGRP,&
!$OMP&        ZHOOK_KSET_LOOP,ZHOOK_JSET,CLOBSGRP,IGRP,ISENSOR,IMETHOD,ICODETYPE,ISATID)
  DO JSET=NSETOT,1,-1
    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP_2',0,ZHOOK_KSET_LOOP)
    ICSET = JSET

!*       1.1/2  OBSERVATION TYPE, AND FIRST DIMENSION (SHOULD BE ODD)

    ITYPOB = MOD(MTYPOB(ICSET),100)

    IF ((ITYPOB == NSATEM) .OR. (ITYPOB == NALLSKY)) THEN ! ATOVS
      IGRP = MTYPOB(ICSET)/100
      ISENSOR = SATGRP_TABLE(IGRP)%SENSOR
      ICODETYPE = SATGRP_TABLE(IGRP)%CODETYPE
      ISATID = SATGRP_TABLE(IGRP)%BUFRID
      IF (ISENSOR >= 0 .AND. ISENSOR <= NINST-1) THEN
        WRITE(CLOBSGRP,1000)&
             & 'TASKOB>OBSG_2=',TRIM(INST_NAME(ISENSOR)),ISATID,ISENSOR,ICODETYPE,ITYPOB
      ELSE
        WRITE(CLOBSGRP,1000)&
             & 'TASKOB>OBSG_2=','<UNDEF>',ISATID,ISENSOR,ICODETYPE,ITYPOB
      ENDIF
    ELSEIF (ITYPOB == NSATOB) THEN ! SATOB
      IGRP = MTYPOB(ICSET)/100
      IMETHOD = SATOBGRP_TABLE(IGRP)%METHOD
      ICODETYPE = SATOBGRP_TABLE(IGRP)%CODETYPE
      ISATID = SATOBGRP_TABLE(IGRP)%BUFRID
      IF (IMETHOD >= 0 .AND. IMETHOD <= MXMETHOD) THEN
        WRITE(CLOBSGRP,1000)&
             & 'TASKOB>OBSG_2=',TRIM(CHMETHOD(IMETHOD)),ISATID,IMETHOD,ICODETYPE,ITYPOB
      ELSE
        WRITE(CLOBSGRP,1000)&
             & 'TASKOB>OBSG_2=','<UNDEF>',ISATID,IMETHOD,ICODETYPE,ITYPOB
      ENDIF
    ELSE ! ANY OTHER OBS.TYPE
      WRITE(CLOBSGRP,'(A,I2.2)') 'TASKOB>OBSG_2=',ITYPOB
    ENDIF
    IF (LHOOK) CALL DR_HOOK(CLOBSGRP,0,ZHOOK_JSET)

    IDLEN   = MLNSET(ICSET)
!              SECOND DIMENSION, COULD BE ZERO.
    IMXBDY = MAX(MMXBDY(ICSET),1)

! How many vertical profiles are required per observation

    IHORIZ = NOBSPROFS(ITYPOB)

!*       1.3/2      CALL THE APPROPRIATE OBS OPERATOR

    IF(MMXBDY(ICSET) /= 0) THEN
      CALL HOPTL(YDGEOMETRY,YDVARBC,IDLEN,IMXBDY,ICSET,IHORIZ,2, GOM, GOM5)
      IF(LLOBAD) CALL HOPAD(YDGEOMETRY,YDVARBC,IDLEN,IMXBDY,ICSET,IHORIZ, GOM, GOM5)
    ENDIF
    IF (LHOOK) CALL DR_HOOK(CLOBSGRP,1,ZHOOK_JSET)
    IF (LHOOK) CALL DR_HOOK('TASKOB>KSET_LOOP_2',1,ZHOOK_KSET_LOOP)
  ENDDO
!$OMP END PARALLEL DO
ENDIF ! iscan ==2

CALL GSTATS(1060,1)
CALL GSTATS_BARRIER(754)

IF (LVARBC .AND. LSCREEN) CALL YDVARBC%HIST_COMPLETE
IF (LVARBC .AND. LLOBAD)  CALL YDVARBC%SUM_COMPLETE(NSETOT)

! Avoid going through blacklist if running monitoring family (currently only setup for SMOS)
IF (LMONITORING) LSCREEN=.FALSE.

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOB',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOB
