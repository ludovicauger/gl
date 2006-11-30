SUBROUTINE TASKOB(CDOBJOB)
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

!     EXTERNALS.  SURFACEO - JO FOR SURFACE OBS
!     ----------  SURFACAD - JO FOR SURFACE OBS - ADJOINT
!                 UPPERAIR - JO FOR UPPER AIR OBS
!                 UPPERAAD - JO FOR UPPER AIR OBS - ADJOINT
!                 SATEM    - JO FOR SATEM
!                 SATEMAD  - JO FOR SATEM - ADJOINT
!                 TOVCLR   - JO FOR TOVS CLOUD CLEARED RADIANCES
!                 TOVCLRAD - JO FOR TOVS RADIANCES - ADJOINT
!                 HRETR    - RETRIEVAL, IF SCREENING
!                 HOP      - OBSERVATION OPERATOR, ALL TYPES

!     Author: Jean Pailleux
!     Date  : 90-02-05

!     MODIFICATIONS
!     -------------
!     Erik Andersson:  92-07-01 MAKE TOVS SETS LOOK LIKE ANY OTHER SETS
!     Erik Andersson:  94-03-28 Make Jo accumulation reproducible
!     Mike Fisher   :  95-01-04 Calls to SURFACAD, UPPERAAD, etc.
!     F. Bouttier   :  95-12-28 Introduce CDOBJOB control to manage TL/AD
!     Erik Andersson:  96-01-08 Prepare for RTOVS
!     Erik Andersson:  99-04-01 Merging obs-operators into one routine
!     Paul Burton   :  10-Sep-2004 Reproducible sat. bias parameters
!     Sean Healy    :  14-03-2005 Changes for 2d operators

!****-------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LSCREEN  ,LCANARI
USE YOMLUN   , ONLY : NULERR
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MMXBDY   ,NSETOT
USE YOMOML
USE YOMVARBC , ONLY : YVARBC,JPMXNPRED, &
                    & APREDMEAN, APREDMEAN_COMP, &
                    & APREDXCOV, APREDXCOV_COMP, &
                    & MPREDXCNT, MPREDXCNT_COMP, &
                    & MPREDXHST, MPREDXHST_COMP, &
                    & NOBGROUP, NBINS
USE YOMVAR   , ONLY : LVARBC, LCO2ANER
USE YOMECTAB , ONLY : NOBSPROFS

IMPLICIT NONE

CHARACTER(LEN=2)  ,INTENT(IN)    :: CDOBJOB 
LOGICAL :: LLOBDI,LLOBTL,LLOBAD

INTEGER(KIND=JPIM) :: ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,JSET,JBGRP,IHORIZ !sbh
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "hop.intfb.h"
#include "hopad.intfb.h"
#include "hoptl.intfb.h"
#include "hretr.intfb.h"

!****-------------------------------------------------------------------
!        0.        Initialize job configuration
!                  ----------------------------
IF (LHOOK) CALL DR_HOOK('TASKOB',0,ZHOOK_HANDLE)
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
 
!****-------------------------------------------------------------------

! Allocate space to the component parts of the satellite bias
! parameters (YVARBC%PARCOM) which will be summed in a 
! reproducible manner after the JSET loop

IF (LVARBC .AND. LLOBAD) THEN
  DO JBGRP=1,NOBGROUP
    IF ((YVARBC(JBGRP)%NPARAM > 0) .AND. (NSETOT > 0)) THEN
      ALLOCATE(YVARBC(JBGRP)%APARCOM(YVARBC(JBGRP)%NPARAM,NSETOT))
      YVARBC(JBGRP)%APARCOM(:,:)=0.0_JPRB
    ENDIF
  ENDDO
ENDIF
IF (LVARBC) THEN
  ALLOCATE(APREDMEAN_COMP(0:JPMXNPRED,NSETOT))
  ALLOCATE(APREDXCOV_COMP(0:JPMXNPRED,0:JPMXNPRED,NSETOT))
  ALLOCATE(MPREDXCNT_COMP(0:JPMXNPRED,0:JPMXNPRED,NSETOT))
  ALLOCATE(MPREDXHST_COMP(NOBGROUP,NBINS,NSETOT))
  APREDMEAN_COMP(:,:)=0.0_JPRB
  APREDXCOV_COMP(:,:,:)=0.0_JPRB
  MPREDXCNT_COMP(:,:,:)=0
  MPREDXHST_COMP(:,:,:)=0
ENDIF

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

!ss: Make sure there is enough stack space per thread
CALL GSTATS(1060,0)
!$ CALL OML_INIT_LOCK()

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JSET,ICSET,ITYPOB,ILEN,IDLEN,IMXBDY,IHORIZ) ! sbh

DO JSET=NSETOT,1,-1
  ICSET = JSET

!*       1.1  OBSERVATION TYPE, AND FIRST DIMENSION (SHOULD BE ODD)

  ITYPOB = MOD(MTYPOB(ICSET),100)

  ILEN   = MLNSET(ICSET)
  IF(MOD(ILEN,2) == 0) THEN
    IDLEN  =ILEN+1
  ELSE
    IDLEN  =ILEN
  ENDIF
!            SECOND DIMENSION, COULD BE ZERO.
  IMXBDY = MAX(MMXBDY(ICSET),1)

! How many vertical profiles are required per observation

  IHORIZ = NOBSPROFS(ITYPOB) 

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

  IF(LSCREEN .OR. LCANARI) CALL HRETR(IDLEN,IMXBDY,ICSET,IHORIZ)
  IF(MMXBDY(ICSET) /= 0) THEN
    IF(LLOBDI) CALL HOP  (IDLEN,IMXBDY,ICSET,IHORIZ)
    IF(LLOBTL) CALL HOPTL(IDLEN,IMXBDY,ICSET,IHORIZ)
    IF(LLOBAD) CALL HOPAD(IDLEN,IMXBDY,ICSET,IHORIZ)

  ENDIF
ENDDO
!$OMP END PARALLEL DO

LCO2ANER=.FALSE.

CALL GSTATS(1060,1)

IF (LVARBC) THEN
  DO JSET=1,NSETOT
    APREDMEAN(:)=APREDMEAN(:)+APREDMEAN_COMP(:,JSET)
    APREDXCOV(:,:)=APREDXCOV(:,:)+APREDXCOV_COMP(:,:,JSET)
    MPREDXCNT(:,:)=MPREDXCNT(:,:)+MPREDXCNT_COMP(:,:,JSET)
    MPREDXHST(:,:)=MPREDXHST(:,:)+MPREDXHST_COMP(:,:,JSET)   
  ENDDO

  DEALLOCATE(APREDMEAN_COMP)
  DEALLOCATE(APREDXCOV_COMP) 
  DEALLOCATE(MPREDXCNT_COMP)
  DEALLOCATE(MPREDXHST_COMP) 
   
ENDIF

IF (LVARBC .AND. LLOBAD) THEN
  ! Sum the components of the bias parameters
  DO JBGRP=1,NOBGROUP
    IF (YVARBC(JBGRP)%NPARAM > 0) THEN
      DO JSET=1,NSETOT
        YVARBC(JBGRP)%APARAMS(1:YVARBC(JBGRP)%NPARAM)= &
         & YVARBC(JBGRP)%APARAMS(1:YVARBC(JBGRP)%NPARAM) &
         & +YVARBC(JBGRP)%APARCOM(1:YVARBC(JBGRP)%NPARAM,JSET)
      ENDDO
    ENDIF
  ENDDO
                         
  DO JBGRP=1,NOBGROUP
    IF (ASSOCIATED(YVARBC(JBGRP)%APARCOM)) THEN
      DEALLOCATE(YVARBC(JBGRP)%APARCOM)
    ENDIF
  ENDDO
ENDIF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOB',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOB
