SUBROUTINE PERTOBS

!**** SUBROUTINE PERTOBS - ADD RANDOM PERTURBATIONS TO OBSERVATIONS

!          MIKE FISHER ECMWF 11-Oct-2004

!*    PURPOSE
!     -------

!          ADD RANDOM PERTURBATIONS TO OBSERVATIONS

!**   INTERFACE
!     ---------

!     ***CALL PERTOBS

!        PERTOBS IS CALLED FROM DECIS

!**   EXTERNALS
!     ---------

!*    METHOD
!     ------

!       LOOPS OVER OBS DEALING WITH ONE SPATIALLY-CORELATED TYPE/CHANNEL AT AT
!       TIME. IN EACH CASE, IT CONSTRUCTS A FIELD OF CORERLATED ERROR, AND
!       SAMPLES IT TO DETERMINE A PERTURBATION, WHICH IS ADDED TO THE
!       OBSERVATION.

!**   MODIFICATIONS
!     -------------
!       Mar 2011 - L. Berre : add LELAM case (only white perturbations for the moment)
!       Jan 2012 - L. Berre : replace test on LELAM by test on LPERT_SATOB_CORR
!       Feb 2014 - N. Bormann : option for inter-channel error correlations
!       Jul 2014 - K. Yessad  : Move some variables.
!       Apr 2015 - LF. Meunier: No timeslot loop for uncorrelated/interchan pert.
!       Apr 2015 - LF. Meunier: Bugfix, Optimisation, Open-MP for SATOB pert.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMOBSET , ONLY : MLNSET, MTYPOB, NSETOT
USE YOMSATS  , ONLY : NSATOBGRP, SATGRP_TABLE
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMO  , ONLY : NACTIM, NOBTOT
USE YOMCOCTP , ONLY : NSATOB, NSATEM, NGTHRB
USE YOMCOSJO , ONLY : LIC_OBSERR_COR_RAD1C
USE YOMRIP   , ONLY : YRRIP
USE YOMGEM   , ONLY : YRGEM
USE YOMSCC   , ONLY : NAENSEMBLE, NAEMEMBER, LSCRE4D, LPERT_SATOB_CORR
USE YOMANCS  , ONLY : RMDI
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCST   , ONLY : RPI
USE YOMECTAB , ONLY : NTSLTOB, NTSLTOBOFF
USE YOMDB
USE RANDOM_NUMBERS_MIX

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(RANDOMNUMBERSTREAM), ALLOCATABLE :: YL_RANNUMSTREAM(:)

! Number of level required for SATOB correlated perturbations
INTEGER(KIND=JPIM), PARAMETER :: INLEVS_SATOB = 2

LOGICAL  :: LLINTERCHAN_OBSERR_CORR
INTEGER(KIND=JPIM) :: JSET, JSLOT, JGRP, JGP, ISEED, &
                    & IACTIM, JLAT, JLEV, IOFFTOT, ITSLOT, IOBTOT, &
                    & IOFF_V, IOFF_GRP, IGRP, ILEN, IOBSTYPE, ISENSOR, &
                    & ICDTYP_TOVS
REAL(KIND=JPRB) :: ZHOOK_HANDLE 
REAL(KIND=JPRB) :: ZALPHA, Z_AUTO_CORR, Z_LENGTH_SCALE, Z_TSLOT_LEN, ZNORM 
REAL(KIND=JPRB) :: ZLON0E(YRDIM%NDGLG), ZDLONE(YRDIM%NDGLG), ZLATE(YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZGRIDG_TMP(YRGEM%NGPTOTG,2), &
                 & ZGRIDL(YRGEM%NGPTOT,NSATOBGRP*INLEVS_SATOB*2,1)
REAL(KIND=JPRB),ALLOCATABLE :: ZGRIDG(:,:,:,:)

#include "abortdb.h"

#include "ecset.intfb.h"
#include "gatherbdy.intfb.h"
#include "gen_corr_pert.intfb.h"
#include "pertobs_interchan_corr.intfb.h"
#include "pertobs_uncorr.intfb.h"
#include "pertobs_satob_corr.intfb.h"
#include "setran.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PERTOBS',0,ZHOOK_HANDLE)
ASSOCIATE(NDGLG=>YRDIM%NDGLG, &
 & NGPTOT=>YRGEM%NGPTOT, NGPTOTG=>YRGEM%NGPTOTG, NLOENG=>YRGEM%NLOENG, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP, TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

WRITE(NULOUT,'('' *** START PERTURBING  OBSERVATIONS '')')

!    Uncorrelated observations

! Process all timeslots at once
CALL ECSET(-1,NOBTOT,0)

WRITE(NULOUT,'(A,I3)')' ADDING UNCORELLATED PERTURBATIONS FOR ALL TIMESLOT'

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JSET,ILEN,IOBSTYPE,LLINTERCHAN_OBSERR_CORR, &
!$OMP&                                        IGRP,ISENSOR,ICDTYP_TOVS)
DO JSET=NSETOT,1,-1

  ILEN   = MLNSET(JSET)
  IOBSTYPE = MOD(MTYPOB(JSET),100)

  LLINTERCHAN_OBSERR_CORR = .FALSE.
  IF(IOBSTYPE == NSATEM) THEN
    IGRP=MOD(MTYPOB(JSET)/100,100)
    ISENSOR     = SATGRP_TABLE(IGRP)%SENSOR
    ICDTYP_TOVS = SATGRP_TABLE(IGRP)%CODETYPE
    IF(ICDTYP_TOVS == NGTHRB .AND. LIC_OBSERR_COR_RAD1C(ISENSOR))THEN
      LLINTERCHAN_OBSERR_CORR = .TRUE.
    ENDIF
  ENDIF

  IF (ILEN>0)THEN
    IF((IOBSTYPE /= NSATOB .OR. .NOT.LPERT_SATOB_CORR)) THEN
      IF(LLINTERCHAN_OBSERR_CORR)THEN
        CALL PERTOBS_INTERCHAN_CORR(JSET)
      ELSE
        CALL PERTOBS_UNCORR(JSET)
      ENDIF
    ENDIF
  ENDIF

ENDDO
!$OMP END PARALLEL DO

IF (LPERT_SATOB_CORR) THEN

WRITE(NULOUT,'('' *** START PERTURBING SATOB OBSERVATIONS '')')

!    Correlated observations: SATOBS

Z_LENGTH_SCALE = 200.0E3_JPRB  ! length scale of horizontal correlation
Z_AUTO_CORR    = 5400.0_JPRB   ! decorrelation-time coefficient

ZLON0E(:) = 0.0_JPRB
ZDLONE = 2.0_JPRB*RPI/REAL(NLOENG(1:NDGLG),JPRB)

!  This is not correct, but good enough. (To do it properly, message-pass GELAT)
DO JLAT=1,NDGLG
  ZLATE(JLAT)  = 0.5*RPI - (REAL(JLAT,JPRB)-0.5_JPRB)*RPI/REAL(NDGLG,JPRB)
ENDDO

ALLOCATE(YL_RANNUMSTREAM(1))
ISEED=1111*(NAENSEMBLE * 100 + NAEMEMBER)
CALL SETRAN (ISEED,YL_RANNUMSTREAM(1))

! Initialisation of observation sets
IF (LSCRE4D) THEN
  IACTIM=NACTIM
  !   Account for time correlation using a lag-one Markov process (precalculate
  !   the ZALPHA and ZNORM coefficients)
  Z_TSLOT_LEN = REAL(NSTOP-NSTART,JPRB)*TSTEP/REAL(NACTIM-1,JPRB)
  ZALPHA = EXP(-Z_TSLOT_LEN/Z_AUTO_CORR)
  ZNORM = 1.0_JPRB/SQRT(1.0_JPRB + 2.0_JPRB * ZALPHA * (ZALPHA - 1.0_JPRB))
ELSE
  IACTIM=1
  CALL ECSET(-1,NOBTOT,0)
ENDIF

ALLOCATE(ZGRIDG(NGPTOTG,INLEVS_SATOB,2,NSATOBGRP))  ! indices are: (point,level,var,satobgrp)

TIMESLOT_LOOP2: DO JSLOT = 1, IACTIM
  WRITE(NULOUT,'(A,I3)')' ADDING CORELLATED PERTURBATIONS FOR TIMESLOT ',JSLOT
  IF(LSCRE4D) THEN
    IOBTOT  = NTSLTOB   (JSLOT)
    IOFFTOT = NTSLTOBOFF(JSLOT)
    ! Initialisation of observation sets
    CALL ECSET(JSLOT,IOBTOT,IOFFTOT)
    ITSLOT=JSLOT
  ELSE
    ITSLOT=1
  ENDIF

  ! First generate the perturbation fields
  ! (Generate spatially-correlated perturbations in grid space on INLEVS levels)

  !   NB: All random fields are generated at once (i.e for all NSATOBGRP)
  CALL GEN_CORR_PERT (ZGRIDL,Z_LENGTH_SCALE,'ROTUV',YDSTREAM=YL_RANNUMSTREAM(1))

  IOFF_V = NSATOBGRP * INLEVS_SATOB
  DO JGRP=1,NSATOBGRP
    IOFF_GRP = (JGRP - 1) * INLEVS_SATOB
    DO JLEV=1,INLEVS_SATOB
!     Gather gloabl fields
      CALL GATHERBDY (ZGRIDL(:,IOFF_GRP + JLEV,1),ZGRIDG_TMP(:,1))
      CALL GATHERBDY (ZGRIDL(:,IOFF_V + IOFF_GRP + JLEV,1),ZGRIDG_TMP(:,2))
!     Account for the time correlation (lag-one Markov process)
      IF (ITSLOT > 1) THEN
        DO JGP=1,NGPTOTG
          ZGRIDG(JGP,JLEV,1,JGRP) = ZNORM*(ZALPHA*ZGRIDG(JGP,JLEV,1,JGRP) + &
                                  &        (1.0_JPRB-ZALPHA)*ZGRIDG_TMP(JGP,1))
          ZGRIDG(JGP,JLEV,2,JGRP) = ZNORM*(ZALPHA*ZGRIDG(JGP,JLEV,2,JGRP) + &
                                  &        (1.0_JPRB-ZALPHA)*ZGRIDG_TMP(JGP,2))
        ENDDO
      ELSE
        ZGRIDG(:,JLEV,1,JGRP) = ZGRIDG_TMP(:,1)
        ZGRIDG(:,JLEV,2,JGRP) = ZGRIDG_TMP(:,2)
      ENDIF
    ENDDO ! INLEVS_SATOB
  ENDDO ! NSATOBGRP

  ! Apply the perturbations

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JSET)
  DO JSET=1,NSETOT
    CALL PERTOBS_SATOB_CORR(JSET, ITSLOT, INLEVS_SATOB, ZLON0E, ZDLONE, ZLATE, &
                          & ZGRIDG)
  ENDDO
!$OMP END PARALLEL DO

ENDDO TIMESLOT_LOOP2

DEALLOCATE(ZGRIDG)
DEALLOCATE(YL_RANNUMSTREAM)

WRITE(NULOUT,'('' *** END PERTURBING SATOB OBSERVATIONS '')')

ENDIF  ! LPERT_SATOB_CORR

WRITE(NULOUT,'('' ***  END  PERTURBING  OBSERVATIONS '')')

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PERTOBS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PERTOBS
