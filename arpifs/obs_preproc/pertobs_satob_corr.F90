SUBROUTINE PERTOBS_SATOB_CORR(KSET,KTSLOT,KNLEVS,PLON0E,PDLONE,PLATE,PPERTURB)

!**** SUBROUTINE PERTOBS_UNCORR - ADD SPATIALLY-CORRELATED RANDOM PERTURBATIONS TO SATOB OBSERVATIONS

!          LOUIS-FRANCOIS MEUNIER 15/04/2015 (Extracted from pertobs.F90)

!*    PURPOSE
!     -------

!          ADD SPATIALLY-CORRELATED RANDOM PERTURBATIONS TO SATOB OBSERVATIONS

!**   INTERFACE
!     ---------

!     ***CALL PERTOBS_SATOB_CORR (KSET,KGRP,KNLEVS,PLON0E,PDLONE,PLATE, PPERTURB)

!        PERTOBS_SATOB_CORR IS CALLED FROM PERTORBS

!**   EXTERNALS
!     ---------

!*    METHOD
!     ------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMSATS  , ONLY : SATOBGRP_TABLE, NSATOBGRP
USE YOMCOCTP , ONLY : NSATOB
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMVNMB  , ONLY : NVNUMB
USE YOMANCS  , ONLY : RMDI
USE YOMOBSET , ONLY : MLNSET, MTYPOB
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KSET, KTSLOT, KNLEVS
REAL(KIND=JPRB), INTENT(IN)     :: PLON0E(YRDIM%NDGLG),PDLONE(YRDIM%NDGLG), &
                                 & PLATE(YRDIM%NDGLG)
REAL(KIND=JPRB), INTENT(IN)     :: PPERTURB(YRGEM%NGPTOTG,KNLEVS,2,NSATOBGRP)

INTEGER(KIND=JPIM)    :: JOBS, JBODY, JHDR
INTEGER(KIND=JPIM)    :: ILEN, IRET, IOBSTYPE, IGRP
INTEGER(KIND=JPIM)    :: INFO(1), IRSTA(4), IDSTA(4), ICOUNT_RSTA, ICOUNT_DSTA
REAL(KIND=JPRB)       :: ZHOOK_HANDLE, ZINFO(1)
REAL(KIND=JPRB)       :: ZALPHA, ZNORM, ZPERT, ZP, ZSIGO_UPPER, ZSIGO_LOWER, &
                       & ZP_UPPER, ZP_LOWER
REAL(KIND=JPRB)       :: ZOBLON(MLNSET(KSET)), ZOBLAT(MLNSET(KSET))
INTEGER(KIND=JPIM)    :: IHDR(MLNSET(KSET)), INHDR

REAL(KIND=JPRB), ALLOCATABLE  :: ZIGRID(:,:)

#include "getdb.h"
#include "putdb.h"

#include "ngedsta.intfb.h"
#include "ngersta.intfb.h"
#include "suhifce.intfb.h"

#include "openmp_obs.h"

ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NLOENG=>YRGEM%NLOENG, NDGLG=>YRDIM%NDGLG)

IF (LHOOK) CALL DR_HOOK('PERTOBS_SATOB_CORR',0,ZHOOK_HANDLE)

ZP_UPPER       = 20000.0_JPRB  ! pressure (Pa) of upper level
ZP_LOWER       = 70000.0_JPRB  ! pressure (Pa) of lower level
ZSIGO_UPPER    = 4.0_JPRB      ! obs error stdev (component) at upper level
ZSIGO_LOWER    = 2.5_JPRB      ! obs error stdev (component) at lower level

IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP = MTYPOB(KSET) / 100
ILEN= MLNSET(KSET)

! We only try something for SATOB
IF (ILEN>0 .AND. IOBSTYPE == NSATOB) THEN

  CALL GETDB('PERTOBS_CORR',1,ILEN,INFO,0,ZINFO,0,KSET,KTSLOT,-1,-1,-1,-1)

  ! Generate a mask to remove useless/bad observations

  INHDR = 0
  OBS_LOOP: DO JOBS = 1,ILEN
    ! Skip passive/rejected/blacklisted reports
    CALL NGERSTA(INT(ROBHDR(JOBS,MDBRST)),ICOUNT_RSTA,IRSTA)
    IF (( IRSTA(2) + IRSTA(3) + IRSTA(4) ) > 0 ) CYCLE OBS_LOOP
    ! Skip missing latitude, longitude, pressure or final obs error
    IF(ROBHDR(JOBS,MDBLAT) == RMDI) CYCLE OBS_LOOP
    IF(ROBHDR(JOBS,MDBLON) == RMDI) CYCLE OBS_LOOP
    ! Check the consistency between areatype/codetype. LFM: Useless ???
    IF(SATOBGRP_TABLE(IGRP)%codetype /= &
     & ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)) CYCLE OBS_LOOP
    ! Mark the observation as ok
    INHDR = INHDR + 1
    IHDR(INHDR) = JOBS
    ZOBLAT(INHDR) = ROBHDR(JOBS,MDBLAT) ! latitude of observation (radians)
    ZOBLON(INHDR) = ROBHDR(JOBS,MDBLON) ! longitiude of observation (radians)
  ENDDO OBS_LOOP

  IF (INHDR > 0) THEN

    ALLOCATE(ZIGRID(INHDR,2*KNLEVS))

    ! Interpolate the perturbation from the INLEVS levels, maintaining variance.
    CALL SUHIFCE (PLON0E,PDLONE,PLATE,NDGLG,NLOENG(1:NDGLG),ZOBLON(1:INHDR),&
                & ZOBLAT(1:INHDR),INHDR,NGPTOTG,KNLEVS,PPERTURB(:,:,1,IGRP),&
                & ZIGRID(:,1:KNLEVS))
    CALL SUHIFCE (PLON0E,PDLONE,PLATE,NDGLG,NLOENG(1:NDGLG),ZOBLON(1:INHDR),&
                & ZOBLAT(1:INHDR),INHDR,NGPTOTG,KNLEVS,PPERTURB(:,:,2,IGRP),&
                & ZIGRID(:,KNLEVS+1:2*KNLEVS))

    HDR_LOOP: DO JHDR = 1,INHDR
      JOBS = IHDR(JHDR)

      BODY_LOOP: DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      !      Skip passive/rejected/blacklisted reports
        CALL NGEDSTA(INT(ROBODY(JBODY,MDBDSTA)),ICOUNT_DSTA,IDSTA)
        IF( ( IDSTA(2) + IDSTA(3) + IDSTA(4) ) > 0 ) CYCLE BODY_LOOP

      !      Skip missing pressure or final obs error
        IF(ROBODY(JBODY,MDBPPP)     == RMDI) CYCLE BODY_LOOP
        IF(ROBODY(JBODY,MDBFOE)     == RMDI) CYCLE BODY_LOOP !LFM: Useless ???

      !      Interpolate the perturbation to the observation location
        ZP=ROBODY(JBODY,MDBPPP)       ! pressure of observation (Pa)
        ZALPHA=(ZP-ZP_UPPER)/(ZP_LOWER-ZP_UPPER)
        ZALPHA=MAX(0.0_JPRB,MIN(1.0_JPRB,ZALPHA))
        ZNORM = 1.0_JPRB/SQRT(1.0_JPRB + 2.0_JPRB * ZALPHA * (ZALPHA - 1.0_JPRB))
        IF (ROBODY(JBODY,MDBVNM) == NVNUMB(1))THEN
          ZPERT= ZNORM * (ZALPHA*ZSIGO_LOWER*ZIGRID(JHDR,1) + &
                        & (1.0_JPRB-ZALPHA)*ZSIGO_UPPER*ZIGRID(JHDR,2))
        ELSEIF (ROBODY(JBODY,MDBVNM) == NVNUMB(2)) THEN
          ZPERT= ZNORM * (ZALPHA*ZSIGO_LOWER*ZIGRID(JHDR,KNLEVS+1) + &
                        & (1.0_JPRB-ZALPHA)*ZSIGO_UPPER*ZIGRID(JHDR,KNLEVS+2))
        ENDIF

      !      Add the perturbation to the observation, and update the relevant departures
        IF (ROBODY(JBODY,MDBVAR)     /= RMDI) &
          & ROBODY(JBODY,MDBVAR)     = ROBODY(JBODY,MDBVAR)     + ZPERT
        IF (ROBODY(JBODY,MDBOMF)     /= RMDI) &
          & ROBODY(JBODY,MDBOMF)     = ROBODY(JBODY,MDBOMF)     + ZPERT
        IF (ROBODY(JBODY,MDBIFC1(1)) /= RMDI) &
          & ROBODY(JBODY,MDBIFC1(1)) = ROBODY(JBODY,MDBIFC1(1)) + ZPERT

      ENDDO BODY_LOOP

    ENDDO HDR_LOOP

    DEALLOCATE(ZIGRID)

  ENDIF ! INHDR > 0

  CALL PUTDB('PERTOBS_CORR',1,IRET,INFO,0,ZINFO,0)

ENDIF

IF (LHOOK) CALL DR_HOOK('PERTOBS_SATOB_CORR',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END ASSOCIATE
END SUBROUTINE PERTOBS_SATOB_CORR
