SUBROUTINE PERTOBS(YDGEOMETRY)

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
!       K. Yessad (July 2014): Move some variables.
!       Apr 2015 - LF. Meunier: No timeslot loop for uncorrelated/interchan pert.
!       Apr 2015 - LF. Meunier: Bugfix, Optimisation, Open-MP for SATOB pert.
!       A. Geer     12-Oct-2015   Encapsulate observation sets
!       B.Menetrier 04-Apr-2018   New openmp directives for SATOB
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMSATS  , ONLY : NSATOBGRP, SATGRP_TABLE
USE YOMDIMO  , ONLY : NACTIM, NOBTOT
USE YOMCOCTP , ONLY : NSATOB, NSATEM, NGTHRB
USE YOMCOSJO , ONLY : LIC_OBSERR_COR_RAD1C
USE YOMRIP   , ONLY : YRRIP
USE YOMSCC   , ONLY : NAENSEMBLE, NAEMEMBER, LSCRE4D, LPERT_SATOB_CORR
USE YOMCST   , ONLY : RPI
USE YOMECTAB , ONLY : NTSLTOB, NTSLTOBOFF
USE YOMDB
USE RANDOM_NUMBERS_MIX
USE OBSOP_SETS, ONLY : CLASS_OBSOP_SETS, TYPE_SET_INFO, &
  & GENERATE_SETS, GET_SET_INFO, NUMBER_OF_SETS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(RANDOMNUMBERSTREAM), ALLOCATABLE :: YL_RANNUMSTREAM(:)

! Number of level required for SATOB correlated perturbations
INTEGER(KIND=JPIM), PARAMETER :: INLEVS_SATOB = 2

LOGICAL  :: LLINTERCHAN_OBSERR_CORR
INTEGER(KIND=JPIM) :: ISETOT
INTEGER(KIND=JPIM) :: JSET, JSLOT, JGRP, JGP, ISEED, &
                    & IACTIM, JLAT, JLEV, IOFFTOT, ITSLOT, IOBTOT, &
                    & IOFF_V, IOFF_GRP, IGRP, ILEN, IOBSTYPE, ISENSOR, &
                    & ICDTYP_TOVS
REAL(KIND=JPRB) :: ZHOOK_HANDLE 
REAL(KIND=JPRB) :: ZALPHA, Z_AUTO_CORR, Z_LENGTH_SCALE, Z_TSLOT_LEN, ZNORM 
REAL(KIND=JPRB) :: ZLON0E(YDGEOMETRY%YRDIM%NDGLG), ZDLONE(YDGEOMETRY%YRDIM%NDGLG), ZLATE(YDGEOMETRY%YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZGRIDG_TMP(YDGEOMETRY%YRGEM%NGPTOTG,2), &
                 & ZGRIDL(YDGEOMETRY%YRGEM%NGPTOT,NSATOBGRP*INLEVS_SATOB*2,1)
REAL(KIND=JPRB),ALLOCATABLE :: ZGRIDG(:,:,:,:)
TYPE(CLASS_OBSOP_SETS)  :: YOBSET
TYPE(TYPE_SET_INFO),POINTER :: YSET

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "gatherbdy.intfb.h"
#include "gen_corr_pert.intfb.h"
!#include "ngedsta.intfb.h"
!#include "ngersta.intfb.h"
!#include "ecset.intfb.h"
#include "pertobs_satob_corr.intfb.h"
#include "pertobs_interchan_corr.intfb.h"
#include "pertobs_uncorr.intfb.h"
#include "setran.intfb.h"
!#include "suhifce.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PERTOBS',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG, NLOENG=>YDGEM%NLOENG, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP, TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

WRITE(NULOUT,'('' *** START PERTURBING  OBSERVATIONS '')')

!    Uncorrelated observations

! Process all timeslots at once
!CP CALL ECSET(-1,NOBTOT,0)
CALL GENERATE_SETS(YOBSET,-1,NOBTOT,0)
ISETOT=NUMBER_OF_SETS(YOBSET)

WRITE(NULOUT,'(A,I3)')' ADDING UNCORELLATED PERTURBATIONS FOR ALL TIMESLOT'

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JSET,YSET,ILEN,IOBSTYPE,LLINTERCHAN_OBSERR_CORR, &
!$OMP&                                        IGRP,ISENSOR,ICDTYP_TOVS)  
DO JSET=ISETOT,1,-1
    CALL GET_SET_INFO(YOBSET,JSET,YSET)

    !CP IMXBDY = MAX(YSET%MXBDY,1)
    IOBSTYPE = YSET%OBSTYPE
    ILEN=YSET%LNSET
    !CP IDLEN=ILEN

    LLINTERCHAN_OBSERR_CORR = .FALSE.
    IF(IOBSTYPE == NSATEM) THEN
      IGRP=YSET%GROUP
      ISENSOR     = SATGRP_TABLE(YSET%GROUP)%SENSOR
      ICDTYP_TOVS = SATGRP_TABLE(YSET%GROUP)%CODETYPE
      IF(ICDTYP_TOVS == NGTHRB .AND. LIC_OBSERR_COR_RAD1C(ISENSOR))THEN
        LLINTERCHAN_OBSERR_CORR = .TRUE.
      ENDIF
    ENDIF

  IF (ILEN>0)THEN
    IF((IOBSTYPE /= NSATOB .OR. .NOT.LPERT_SATOB_CORR)) THEN
      IF(LLINTERCHAN_OBSERR_CORR)THEN
        CALL PERTOBS_INTERCHAN_CORR(ILEN,JSET,ISENSOR)
      ELSE
        CALL PERTOBS_UNCORR(ILEN,JSET,IOBSTYPE)
      ENDIF
    ENDIF
  ENDIF

ENDDO
!$OMP END PARALLEL DO

!    Correlated observations: SATOBS
IF (LPERT_SATOB_CORR) THEN

  WRITE(NULOUT,'('' *** START PERTURBING SATOB OBSERVATIONS '')')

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
    !CP CALL ECSET(-1,NOBTOT,0)
    !CP line moved on in timeslot_loop2
  ENDIF

  ALLOCATE(ZGRIDG(NGPTOTG,INLEVS_SATOB,2,NSATOBGRP))  ! indices are: (point,level,var,satobgrp)

  TIMESLOT_LOOP2: DO JSLOT = 1, IACTIM
    WRITE(NULOUT,'(A,I3)')' ADDING CORELLATED PERTURBATIONS FOR TIMESLOT ',JSLOT
    IF(LSCRE4D) THEN
      ITSLOT=JSLOT
      ! Initialisation of observation sets
      IOBTOT  = NTSLTOB   (JSLOT)
      IOFFTOT = NTSLTOBOFF(JSLOT)
      !CP CALL ECSET(JSLOT,IOBTOT,IOFFTOT)
      CALL GENERATE_SETS(YOBSET,JSLOT,IOBTOT,IOFFTOT)
      ISETOT=NUMBER_OF_SETS(YOBSET)
    ELSE
      ITSLOT=1
      CALL GENERATE_SETS(YOBSET,-1,NOBTOT,0)
      ISETOT=NUMBER_OF_SETS(YOBSET)
    ENDIF

    ! First generate the perturbation fields
    ! (Generate spatially-correlated perturbations in grid space on INLEVS levels)

    !   NB: All random fields are generated at once (i.e for all NSATOBGRP)
    CALL GEN_CORR_PERT (YDGEOMETRY,ZGRIDL,Z_LENGTH_SCALE,'ROTUV',YDSTREAM=YL_RANNUMSTREAM(1))

    IOFF_V = NSATOBGRP * INLEVS_SATOB
    DO JGRP=1,NSATOBGRP
      IOFF_GRP = (JGRP - 1) * INLEVS_SATOB
      DO JLEV=1,INLEVS_SATOB
  !     Gather gloabl fields
        CALL GATHERBDY (YDGEOMETRY,ZGRIDL(:,IOFF_GRP + JLEV,1),ZGRIDG_TMP(:,1))
        CALL GATHERBDY (YDGEOMETRY,ZGRIDL(:,IOFF_V + IOFF_GRP + JLEV,1),ZGRIDG_TMP(:,2))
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

  !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JSET,YSET,ILEN,IGRP,IOBSTYPE)
    DO JSET=1,ISETOT
      !CP move on here from pertobs_satob_corr, avoids a 2d GENERATE_SETS in PERTOBS_SATOB_CORR
      CALL GET_SET_INFO(YOBSET,JSET,YSET)
      ILEN=YSET%LNSET
      IGRP=YSET%GROUP
      IOBSTYPE = YSET%OBSTYPE
      !CP call to pertobs_"SATOB"_corr might be under iobstype==nsatob key? So
      !iobstype arg redundant?
      CALL PERTOBS_SATOB_CORR(YDGEOMETRY, ILEN, JSET, IGRP, IOBSTYPE, ITSLOT, INLEVS_SATOB, &
                            & ZLON0E, ZDLONE, ZLATE, ZGRIDG)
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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PERTOBS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PERTOBS
