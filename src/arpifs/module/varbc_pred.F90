MODULE VARBC_PRED
!-----------------------------------------------------------------------
!   VARBC_PRED - Predictors for variational bias correction

!   Purpose. 
!   --------
!   Definition, evaluation, statistics of predictors used by VarBC

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   G. Mozdzynski 03-Jun-2009 VarBC reproducibility rework
!   10-Jun-2008  Alan Geer   Calculate predictor covariances by obgroup
!   26-Feb-2010  T. Wilhelmsson  More VarBC reproducibility rework
!   P. Poli     2011/03/03   Surface observation predictors
!   R. El Khatib 08-Mar-2012 Memory savings (avoid static arrays, please)
!   LF. Meunier  09-Jan-2014 Add predictor's #30 (for SSMIS sounding channels)
!   A. Geer      27-Jul-2015 Pre-OOPS: encapsulate VarBC object, use GOM_PLUS,
!                               and standardise predictor computation
!------------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCT0    , ONLY : LIFSTRAJ, LECMWF
!USE YOMOBSET  , ONLY : MLNSET, NSETOT ! AJGDB lrepro4dvar currently broken
USE YOMANCS   , ONLY : RMDI, RDEGREES 
USE YOMCST    , ONLY : RG, RPI
USE YOMVAR    , ONLY : LREPRO4DVAR, LTOY42
USE YOMLUN    , ONLY : NULOUT
USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE VARBC_TABLE, ONLY : TYPE_VARBC
USE ORDER_INDEPENDENT_SUMMATION_MOD , ONLY : ORDER_INDEP_GLOBAL_SUM2
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC VARBC_PREDICTORS, VARBC_BODY_PREDICTORS, PRED_STATS, &
        & PREDICTORS_SETUP, VARBC_ACCUM_STATS, TYPE_VARBC_PRED, &
        & JPMXNPRED, JPMXNPARAM, JPREDNAME
PUBLIC NMIXBUF_LEN, NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT, MIXBUF, APREDBUF


CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_pred'

! Predictor information:
! ---------------------
!   jpmxnpred     predictors are indexed from 0 to jpmxnpred

INTEGER(KIND=JPIM), PARAMETER :: JPMXNPRED = 36
INTEGER(KIND=JPIM), PARAMETER :: JPMXNPARAM = JPMXNPRED+1
INTEGER(KIND=JPIM), PARAMETER :: JPMXBODYPRED = 6
INTEGER(KIND=JPIM), PARAMETER :: JBODYPREDSTART = 30
INTEGER(KIND=JPIM), PARAMETER :: JPREDNAME = 21
 
! Used for communicating "special" predictors from
! the obsops (which know these values) to VarBC. Remember
! that the vast majority ("ordinary") predictors are easy to compute
! from GOM_PLUS, date and location, so they are done automatically.
! This is only for predictors which are not easy to find or compute.
TYPE TYPE_VARBC_PRED
  INTEGER(KIND=JPIM) :: NVANG = 1     
  INTEGER(KIND=JPIM) :: SOLZEANG = 2     
  INTEGER(KIND=JPIM) :: DPDT = 3
  INTEGER(KIND=JPIM) :: PREC_FG = 4
  INTEGER(KIND=JPIM) :: PREC_OB = 5
!  INTEGER(KIND=JPIM) :: IMAP(5)
!  LOGICAL            :: LMAP(5)
  INTEGER(KIND=JPIM) :: IMAP(5)=(/-1,-1,-1,-1,-1/) 
  LOGICAL            :: LMAP(5)=(/.FALSE.,.FALSE.,.FALSE.,.FALSE.,.FALSE./)
  INTEGER(KIND=JPIM), PRIVATE, POINTER :: ID(:)   => NULL()
  REAL(KIND=JPRB), POINTER :: VALUE(:,:) => NULL()
CONTAINS
  PROCEDURE :: SETUP => VARBC_EXTRA_PRED_SETUP
#if !defined (__GFORTRAN__)
  FINAL :: VARBC_EXTRA_PRED_DESTROY
#endif
END TYPE 

! Extra arrays for computing reproducible predictor statistics
! AJGDB - these are global arrays and incompatible with OOPS and the VarBC object
! ------------------------------------------------------------
INTEGER(KIND=JPIM) :: NMIXBUF_LEN, NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT
INTEGER(KIND=JPIM), ALLOCATABLE :: MIXBUF(:)
REAL(KIND=JPRB),    ALLOCATABLE :: APREDBUF(:)

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "qneglim.intfb.h"
#include "diurnal.intfb.h"

CONTAINS

SUBROUTINE VARBC_EXTRA_PRED_SETUP(THIS, KDLEN, KID)
  CLASS(TYPE_VARBC_PRED), INTENT(INOUT) :: THIS
  INTEGER(KIND=JPIM), INTENT(IN) :: KDLEN, KID(:)

  INTEGER(KIND=JPIM)::I
  IF(ASSOCIATED(THIS%ID) .OR. ASSOCIATED(THIS%VALUE)) THEN
    CALL ABOR1('VARBC_EXTRA_PRED_SETUP: was already setup')
  ENDIF
  ALLOCATE(THIS%ID(SIZE(KID)))
  ALLOCATE(THIS%VALUE(KDLEN,SIZE(KID)))
  THIS%ID=KID
  THIS%IMAP=-1
  DO I=1,SIZE(KID)
    THIS%IMAP(KID(I))=I
  ENDDO
  THIS%LMAP=THIS%IMAP/=-1

END SUBROUTINE VARBC_EXTRA_PRED_SETUP

SUBROUTINE VARBC_EXTRA_PRED_DESTROY(THIS)
  TYPE(TYPE_VARBC_PRED), INTENT(INOUT) :: THIS

  IF(ASSOCIATED(THIS%ID)) DEALLOCATE(THIS%ID)
  IF(ASSOCIATED(THIS%VALUE)) DEALLOCATE(THIS%VALUE)

END SUBROUTINE VARBC_EXTRA_PRED_DESTROY

SUBROUTINE PREDICTORS_SETUP(CPREDDESC,PPREDNORM,KMXNPRED,KMXNPARAM,KMXBODYPRED,KBODYPREDSTART)

CHARACTER(LEN=JPREDNAME), POINTER, INTENT(OUT) :: CPREDDESC(:) ! predictor descriptions
REAL(KIND=JPRB), POINTER, INTENT(OUT)   :: PPREDNORM(:,:) ! predictor normalization: global mean, stdv
INTEGER(KIND=JPIM), INTENT(OUT) :: KMXNPRED,KMXNPARAM,KMXBODYPRED,KBODYPREDSTART

! Different setup for ECMWF and METEO-FRANCE

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_setup',0,ZHOOK_HANDLE)

ALLOCATE(CPREDDESC(0:JPMXNPRED)) ! predictor descriptions
ALLOCATE(PPREDNORM(2,0:JPMXNPRED)) ! predictor normalization: global mean, stdv
KMXNPRED=JPMXNPRED
KMXNPARAM=JPMXNPARAM ! max number of parameters per group
KMXBODYPRED=JPMXBODYPRED
KBODYPREDSTART=JBODYPREDSTART

IF(LECMWF)THEN
  CPREDDESC(0:JPMXNPRED) = &
                               & (/ '1 (constant)         ', &
                               &    '1000-300hPa thickness', &
                               &    '200-50hPa thickness  ', &
                               &    'T_skin               ', &
                               &    'total column water   ', &
                               &    '10-1hPa thickness    ', &
                               &    '50-5hPa thickness    ', &
                               &    'surface wind speed   ', &
                               &    'nadir viewing angle  ', &
                               &    'nadir view angle **2 ', &
                               &    'nadir view angle **3 ', &
                               &    'nadir view angle **4 ', &
                               &    'cos solar zen angle  ', &
                               &    'solar elevation      ', &
                               &    'TMI diurnal bias     ', &
                               &    'land or sea ice mask ', &
                               &    'view angle (land)    ', &
                               &    'view angle **2 (land)', &
                               &    'view angle **3 (land)', &
                               &    'ln(rain rate+1)   (1)', &
                               &    'ln(rain rate+1)**2(1)', &
                               &    'ln(rain rate+1)**3(1)', &
                               &    'ln(rain rate+1)   (2)', &
                               &    'ln(rain rate+1)**2(2)', &
                               &    'ln(rain rate+1)**3(2)', &
                               &    'ascent rate  (hPa/s) ', &
                               &    'descent rate (hPa/s) ', &
                               &    'land mask times winds', &
                               &    'day night            ', &
                               &    'thermal contrast     ', &
                               &    'Radiosonde T 100-850 ', &
                               &    'Radiosonde T  30-200 ', &
                               &    'Radiosonde T   0- 60 ', &
                               &    'Radiosonde T s.elv**1', &
                               &    'Radiosonde T s.elv**2', &
                               &    'Radiosonde log press ', &
                               &    'cos solar zen (full) '/)
  PPREDNORM(1:2,0:JPMXNPRED) = &
                               & RESHAPE(                           &
                               & (/     1.0_JPRB,       0.0_JPRB,   &
                               &     9207.0_JPRB,     446.0_JPRB,   &
                               &     8491.0_JPRB,     387.0_JPRB,   &
                               &      285.0_JPRB,      20.5_JPRB,   &
                               &       25.0_JPRB,      17.8_JPRB,   &
                               &    16622.0_JPRB,     374.0_JPRB,   &
                               &    14975.0_JPRB,     570.0_JPRB,   &
                               &        6.0_JPRB,       3.6_JPRB,   &
                               &        5.5_JPRB,      28.7_JPRB,   &
                               &      853.0_JPRB,     744.0_JPRB,   &
                               &     9300.0_JPRB,   46700.0_JPRB,   &
                               &  1540000.0_JPRB, 2799000.0_JPRB,   &
                               &        0.0_JPRB,       0.3_JPRB,   &
                               &      -12.0_JPRB,      40.0_JPRB,   &
                               &        0.0_JPRB,       1.0_JPRB,   &
                               &        0.0_JPRB,       1.0_JPRB,   &
                               &        5.5_JPRB,      28.7_JPRB,   &
                               &      853.0_JPRB,     744.0_JPRB,   &
                               &     9300.0_JPRB,   46700.0_JPRB,   &
                               &      0.045_JPRB,     0.100_JPRB,   &
                               &      0.017_JPRB,     0.050_JPRB,   &
                               &      0.009_JPRB,     0.030_JPRB,   &
                               &      0.028_JPRB,     0.135_JPRB,   &
                               &      0.030_JPRB,     0.165_JPRB,   &
                               &      0.035_JPRB,     0.230_JPRB,   &
                               &        0.0_JPRB,   100.000_JPRB,   &
                               &        0.0_JPRB,   100.000_JPRB,   &
                               &        6.0_JPRB,       3.6_JPRB,   &
                               &        0.0_JPRB,       1.0_JPRB,   &
                               &        3.0_JPRB,       6.0_JPRB ,  &
                               &        0.0_JPRB,     0.610_JPRB,   &
                               &        0.0_JPRB,     0.212_JPRB,   &
                               &        0.0_JPRB,     0.160_JPRB,   &
                               &        0.0_JPRB,     0.096_JPRB,   &
                               &        0.0_JPRB,     0.057_JPRB,   &
                               &        0.0_JPRB,     0.058_JPRB,   &
                               &        0.0_JPRB,       0.5_JPRB/), &
                               & (/ 2, JPMXNPRED+1 /) )
ELSE ! METEO-FRANCE

  CPREDDESC(0:JPMXNPRED) = &
                               & (/ '1 (constant)         ', &
                               &    '1000-300hPa thickness', &
                               &    '200-50hPa thickness  ', &
                               &    'T_skin               ', &
                               &    'total column water   ', &
                               &    '10-2hPa thickness    ', &
                               &    '50-5hPa thickness    ', &
                               &    'surface wind speed   ', &
                               &    'nadir viewing angle  ', &
                               &    'nadir view angle **2 ', &
                               &    'nadir view angle **3 ', &
                               &    'nadir view angle **4 ', &
                               &    'cos solar zen angle  ', &
                               &    'solar elevation      ', &
                               &    'TMI diurnal bias     ', &
                               &    'land or sea ice mask ', &
                               &    'view angle (land)    ', &
                               &    'view angle **2 (land)', &
                               &    'view angle **3 (land)', &
                               &    'ln(rain rate+1)   (1)', &
                               &    'ln(rain rate+1)**2(1)', &
                               &    'ln(rain rate+1)**3(1)', &
                               &    'ln(rain rate+1)   (2)', &
                               &    'ln(rain rate+1)**2(2)', &
                               &    'ln(rain rate+1)**3(2)', &
                               &    'ascent rate  (hPa/s) ', &
                               &    'descent rate (hPa/s) ', &
                               &    'land mask times winds', &
                               &    'day/night            ', &
                               &    'thermal contrast     ', &
                               &    'Radiosonde T 100-850 ', &
                               &    'Radiosonde T  30-200 ', &
                               &    'Radiosonde T   0- 60 ', &
                               &    'Radiosonde T s.elv**1', &
                               &    'Radiosonde T s.elv**2', &
                               &    'Radiosonde log press ', &
                               &    'cos solar zen (full) '/)
  PPREDNORM(1:2,0:JPMXNPRED) = &
                               & RESHAPE(                           &
                               & (/     1.0_JPRB,       0.0_JPRB,   &
                               &     9207.0_JPRB,     446.0_JPRB,   &
                               &     8491.0_JPRB,     387.0_JPRB,   &
                               &      285.0_JPRB,      20.5_JPRB,   &
                               &       25.0_JPRB,      17.8_JPRB,   &
                               &    11338.0_JPRB,     467.0_JPRB,   &
                               &    14975.0_JPRB,     570.0_JPRB,   &
                               &        6.0_JPRB,       3.6_JPRB,   &
                               &        5.5_JPRB,      28.7_JPRB,   &
                               &      853.0_JPRB,     744.0_JPRB,   &
                               &     9300.0_JPRB,   46700.0_JPRB,   &
                               &  1540000.0_JPRB, 2799000.0_JPRB,   &
                               &        0.0_JPRB,       0.3_JPRB,   &
                               &      -12.0_JPRB,      40.0_JPRB,   &
                               &        0.0_JPRB,       1.0_JPRB,   &
                               &        0.0_JPRB,       1.0_JPRB,   &
                               &        5.5_JPRB,      28.7_JPRB,   &
                               &      853.0_JPRB,     744.0_JPRB,   &
                               &     9300.0_JPRB,   46700.0_JPRB,   &
                               &      0.045_JPRB,     0.100_JPRB,   &
                               &      0.017_JPRB,     0.050_JPRB,   &
                               &      0.009_JPRB,     0.030_JPRB,   &
                               &      0.028_JPRB,     0.135_JPRB,   &
                               &      0.030_JPRB,     0.165_JPRB,   &
                               &      0.035_JPRB,     0.230_JPRB,   &
                               &        0.0_JPRB,   100.000_JPRB,   &
                               &        0.0_JPRB,   100.000_JPRB,   &
                               &        6.0_JPRB,       3.6_JPRB,   &
                               &        0.0_JPRB,       1.0_JPRB,   &
                               &        3.0_JPRB,       6.0_JPRB,   &
                               &        0.0_JPRB,     0.610_JPRB,   &
                               &        0.0_JPRB,     0.212_JPRB,   &
                               &        0.0_JPRB,     0.160_JPRB,   &
                               &        0.0_JPRB,     0.096_JPRB,   &
                               &        0.0_JPRB,     0.057_JPRB,   &
                               &        0.0_JPRB,     0.058_JPRB,   &
                               &        0.0_JPRB,       0.5_JPRB/), &
                               & (/ 2, JPMXNPRED+1 /) )

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_setup',1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_SETUP


SUBROUTINE VARBC_PREDICTORS (PPREDNORM, YDGP, KOBDATE, KOBTIME, PLAT, PLON, PRED, YDEXTRA_PRED, LD_MWAVE)
!-----------------------------------------------------------------------
!   VARBC_PREDICTORS - Computes standard bias predictors

!   Author.
!   -------
!   Alan Geer (ECMWF) collecting together earlier PRED_RAD, PRED_TO3, PRED_AIREP etc.

!   AJGDB note the TCC predictor under development for "AEROD" is not supported
!   for OOPS. It was not supported in the IFS version either (commented out here). 
!   The correct way to get TCC is to pass it through the GOMS (not to call model 
!   physics routines directly in the obsop)

!   Modifications.
!   --------------
!   Original    27-Jul-2015

!-----------------------------------------------------------------------

TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP  ! Model variables at observation locations
REAL(KIND=JPRB), INTENT(IN)     :: PPREDNORM(1:2,0:JPMXNPRED) ! predictor normalization: global mean, stdv
INTEGER(KIND=JPIM),INTENT(IN)   :: KOBDATE(YDGP%NDLEN) ! Observation date as read from ODB
INTEGER(KIND=JPIM),INTENT(IN)   :: KOBTIME(YDGP%NDLEN) ! Observation time as read from ODB
REAL(KIND=JPRB),INTENT(IN)      :: PLAT(YDGP%NDLEN)    ! Observation latitude  [degrees]
REAL(KIND=JPRB),INTENT(IN)      :: PLON(YDGP%NDLEN)    ! Observation longitude [degrees]
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRED(0:JPMXNPRED,YDGP%NDLEN) 
TYPE(TYPE_VARBC_PRED), INTENT(IN) :: YDEXTRA_PRED 
LOGICAL, INTENT(IN) :: LD_MWAVE ! AJGDB Q profile previously treated different in RAD vs ALLSKY - stupid, but preserve for bitrep

REAL(KIND=JPRB) :: ZSOLHOUR(YDGP%NDLEN), ZSOLAR_ELEVATION(YDGP%NDLEN) 

REAL(KIND=JPRB) :: ZQ(YDGP%NFLEVG)   ! model specific humidity profile
REAL(KIND=JPRB) :: ZP(YDGP%NFLEVG)   ! pressure levels
REAL(KIND=JPRB) :: ZLP(YDGP%NFLEVG)  ! log pressure levels
REAL(KIND=JPRB) :: ZDP(YDGP%NFLEVG-1)  ! delta pressure

REAL(KIND=JPRB), POINTER :: PSOLZEANG(:), PREC_FG(:), PREC_OB(:), PDPDT(:)

! Required pressure levels
REAL(KIND=JPRB) :: ZPLEV(7)

REAL(KIND=JPRB)    :: ZTS ! model skin temperature
REAL(KIND=JPRB)    :: ZWS ! model surface wind speed
REAL(KIND=JPRB)    :: ZNVANG ! satellite, nadir viewing angle
REAL(KIND=JPRB)    :: ZW1, ZW2, ZLSMASK, ZLON, ZPREC_MEAN
REAL(KIND=JPRB)    :: ZZLEV(SIZE(ZPLEV))
REAL(KIND=JPRB)    :: ZLPLEV(SIZE(ZPLEV))
REAL(KIND=JPRB)    :: ZEXPO

INTEGER(KIND=JPIM) :: ILEV, IYEAR, IMONTH, IDAY, IHOUR
INTEGER(KIND=JPIM) :: I, IPF, J
LOGICAL::LSOLZEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "diurnal.intfb.h"

IF (LHOOK) CALL DR_HOOK('VarBC_pred:varbc_predictors',0,ZHOOK_HANDLE)

PRED(0,:) = 1.0_JPRB

IF(LECMWF)THEN
  ZPLEV(:)=(/1.0_JPRB,   5.0_JPRB,   10.0_JPRB,&
 &                  50.0_JPRB,200.0_JPRB,300.0_JPRB,1000.0_JPRB/)*100.0_JPRB
ELSE ! METEO-FRANCE
  ZPLEV(:)=(/2.0_JPRB,   5.0_JPRB,   10.0_JPRB,&
 &                  50.0_JPRB,200.0_JPRB,300.0_JPRB,1000.0_JPRB/)*100.0_JPRB
ENDIF

ZLPLEV = LOG(ZPLEV)

DO IPF = 1, YDGP%NDLEN

  ZP (1:YDGP%NFLEVG) = YDGP%PRESF(IPF,1:YDGP%NFLEVG,IH)  ! [Pa]
  ZLP(1:YDGP%NFLEVG) = LOG(YDGP%PRESF(IPF,1:YDGP%NFLEVG,IH))

  ZQ (1:YDGP%NFLEVG) = YDGP%QF(IPF,1:YDGP%NFLEVG,IH)

  ! AJGDB eliminating negative humidities for rad seems to be done twice, once in obsop_rad
  ! and once here (to maintain bitrep bias correction for GEOS); same for hsatang.
  ! More broadly, many different operators do the same thing but maybe slightly different 
  ! (mwave, rad, some conv) and it might be nice to eliminate negative humidities once 
  ! and for all in gom_plus. That would probably not be bitrep so it will not be part of the pre-OOPS cleaning. 
  IF(.NOT.LD_MWAVE) CALL QNEGLIM(ZQ,1,1,1,YDGP%NFLEVG,1,1,1,YDGP%NFLEVG)

  ZTS = YDGP%TS(IPF,IH)
  ZWS = SQRT(YDGP%UF(IPF,YDGP%NFLEVG,IH)**2 + YDGP%VF(IPF,YDGP%NFLEVG,IH)**2)

  ! Interpolate geopotential to required levels
  ! (also extrapolates linearly if requested level below the surface,
  ! e.g., for z1000)
  IF (.NOT. LTOY42) THEN
     DO J = 1, SIZE(ZPLEV)
        ILEV = YDGP%NFLEVG
        DO I = YDGP%NFLEVG-1, 1, -1
           IF (ZP(I) > ZPLEV(J)) THEN
              ILEV = I
           ELSE
              EXIT
           ENDIF
        ENDDO
        ZW1 = (ZLPLEV(J)-ZLP(ILEV-1))/(ZLP(ILEV)-ZLP(ILEV-1))
        ZW2 = 1.0_JPRB-ZW1
        ZZLEV(J) = ZW1*YDGP%GEOPF(IPF,ILEV,IH) + ZW2*YDGP%GEOPF(IPF,ILEV-1,IH)
     ENDDO
  ELSE
     ZZLEV(1:SIZE(ZPLEV)) = 0.0_JPRB
  ENDIF

  ZDP(1:YDGP%NFLEVG-1) = ZP(2:YDGP%NFLEVG) - ZP(1:YDGP%NFLEVG-1)

  PRED(1,IPF) = (ZZLEV(6)-ZZLEV(7))/RG   ! 1000-300 hPa
  PRED(2,IPF) = (ZZLEV(4)-ZZLEV(5))/RG   ! 200-50 hPa
  PRED(3,IPF) = ZTS
  PRED(4,IPF) = 0.5*SUM((ZQ(2:YDGP%NFLEVG)+ZQ(1:YDGP%NFLEVG-1))*ZDP(1:YDGP%NFLEVG-1))/RG

  ! "Total column equivalent total water vapour"
  ! This approximates what was done when predictors were calculated
  ! on RTTOV levels, ie hold q constant below the surface.
  IF (ZP(YDGP%NFLEVG) < 101325.0_JPRB) THEN
    PRED(4,IPF) = PRED(4,IPF) + ZQ(YDGP%NFLEVG)*(101325.0_JPRB - ZP(YDGP%NFLEVG))/RG
  ENDIF
  IF(LECMWF)THEN
    PRED(5,IPF) = (ZZLEV(1)-ZZLEV(3))/RG   ! 2-10 hPa
    PRED(6,IPF) = (ZZLEV(2)-ZZLEV(4))/RG   ! 5-50 hPa
  ELSE
    IF (ZP(1) < ZPLEV(1)) THEN
      PRED(5,IPF) = (ZZLEV(1)-ZZLEV(3))/RG   ! 2-10 hPa
      PRED(6,IPF) = (ZZLEV(2)-ZZLEV(4))/RG   ! 5-50 hPa
    ELSE
      PRED(5,IPF) = 0.0_JPRB
      PRED(6,IPF) = 0.0_JPRB
    ENDIF
  ENDIF
  PRED(7,IPF) = ZWS

  IF(YDEXTRA_PRED%LMAP(YDEXTRA_PRED%NVANG))THEN
    ZNVANG=YDEXTRA_PRED%VALUE(IPF,YDEXTRA_PRED%IMAP(YDEXTRA_PRED%NVANG))
    IF (ZNVANG /= RMDI)THEN
      PRED(8,IPF) = ZNVANG
      PRED(9,IPF) = ZNVANG**2
      PRED(10,IPF)= ZNVANG**3
      PRED(11,IPF)= ZNVANG**4
      PRED(15,IPF)= MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH))
      PRED(16,IPF)= MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH)) * ZNVANG
      PRED(17,IPF)= MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH)) * ZNVANG**2
      PRED(18,IPF)= MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH)) * ZNVANG**3
    ENDIF
  ENDIF

  IYEAR   = KOBDATE(IPF)/10000
  IMONTH  = KOBDATE(IPF)/100 - IYEAR*100
  IDAY    = KOBDATE(IPF) - (IYEAR*10000+IMONTH*100)
  IHOUR   = KOBTIME(IPF)/10000
  CALL DIURNAL ( IMONTH, IDAY, IHOUR, PLAT(IPF), PLON(IPF), ZSOLAR_ELEVATION(IPF))

  ! AJGDB to be rationalised (Is this elevation (to3) vs zen (rad) the same?)
  LSOLZEN=.FALSE.
  IF(YDEXTRA_PRED%LMAP(YDEXTRA_PRED%SOLZEANG))THEN
    PSOLZEANG=>YDEXTRA_PRED%VALUE(:,YDEXTRA_PRED%IMAP(YDEXTRA_PRED%SOLZEANG))
    LSOLZEN=.TRUE.
    IF (PSOLZEANG(IPF) /= RMDI)THEN
      IF(PSOLZEANG(IPF) < 90._JPRB .AND. PSOLZEANG(IPF) > -90._JPRB)THEN
        PRED(12,IPF) = COS(PSOLZEANG(IPF) / RDEGREES)
      ELSE
        PRED(12,IPF) = 0.0_JPRB
      ENDIF
      PRED(36,IPF) = COS(PSOLZEANG(IPF) / RDEGREES)
    ENDIF
  ENDIF

  IF(.NOT.LSOLZEN) THEN
    IF (ZSOLAR_ELEVATION(IPF) /= RMDI)THEN
      IF(ZSOLAR_ELEVATION(IPF) < 90._JPRB .AND. ZSOLAR_ELEVATION(IPF) > -90._JPRB)THEN
        PRED(12,IPF) = COS(ZSOLAR_ELEVATION(IPF) / RDEGREES)
      ELSE
        PRED(12,IPF) = 0.0_JPRB
      ENDIF
      PRED(13,IPF) = ZSOLAR_ELEVATION(IPF)

      PRED(36,IPF) = COS(ZSOLAR_ELEVATION(IPF) / RDEGREES)
    ENDIF
  ENDIF

  ! ------------------------------------------------------
  ! GBRAD predictors
  ! predictor(19,:) = ln(rain rate + 1)    * zexpo
  ! predictor(20,:) = ln(rain rate + 1)**2 * zexpo
  ! predictor(21,:) = ln(rain rate + 1)**3 * zexpo
  ! predictor(22,:) = ln(rain rate + 1)    * (1 - zexpo)
  ! predictor(23,:) = ln(rain rate + 1)**2 * (1 - zexpo)
  ! predictor(24,:) = ln(rain rate + 1)**3 * (1 - zexpo)
  IF(YDEXTRA_PRED%LMAP(YDEXTRA_PRED%PREC_FG))THEN
    PREC_FG=>YDEXTRA_PRED%VALUE(:,YDEXTRA_PRED%IMAP(YDEXTRA_PRED%PREC_FG))
    PREC_OB=>YDEXTRA_PRED%VALUE(:,YDEXTRA_PRED%IMAP(YDEXTRA_PRED%PREC_OB))
    IF (PREC_FG(IPF) /= RMDI .AND. PREC_OB(IPF) /= RMDI) THEN 
      ZPREC_MEAN = 0.5_JPRB * (PREC_FG(IPF) + PREC_OB(IPF))
      ! Define shape of weighting curve
      ZEXPO = EXP(-(ZPREC_MEAN/0.8)**4)
      ! Predictors mainly active for lower rain rates
      PRED(19,IPF) = ZPREC_MEAN    * ZEXPO
      PRED(20,IPF) = ZPREC_MEAN**2 * ZEXPO
      PRED(21,IPF) = ZPREC_MEAN**3 * ZEXPO
      ! Predictors mainly active for higher rain rates
      PRED(22,IPF) = ZPREC_MEAN    * (1.0_JPRB - ZEXPO)
      PRED(23,IPF) = ZPREC_MEAN**2 * (1.0_JPRB - ZEXPO)
      PRED(24,IPF) = ZPREC_MEAN**3 * (1.0_JPRB - ZEXPO)
    ENDIF
  ENDIF

  ! Airep predictors
  IF(YDEXTRA_PRED%LMAP(YDEXTRA_PRED%DPDT))THEN
    PDPDT=>YDEXTRA_PRED%VALUE(:,YDEXTRA_PRED%IMAP(YDEXTRA_PRED%DPDT))
    PRED(25,IPF) =  0.0_JPRB
    PRED(26,IPF) =  0.0_JPRB
    IF(PDPDT(IPF) < 0.0_JPRB) THEN
      PRED(25,IPF) = -1.0_JPRB*PDPDT(IPF)
    ELSEIF(PDPDT(IPF) > 0.0_JPRB) THEN
      PRED(26,IPF) =  1.0_JPRB*PDPDT(IPF)
    ENDIF
  ENDIF

  !Night time predictor
  !------------------------
  IF(ZSOLAR_ELEVATION(IPF)>= -90._JPRB .AND. ZSOLAR_ELEVATION(IPF) < 0._JPRB) THEN
    PRED(28,IPF) =  1.0_JPRB  ! 1 during night
  ELSEIF(ZSOLAR_ELEVATION(IPF)>=0._JPRB .AND. ZSOLAR_ELEVATION(IPF) <= 90._JPRB) THEN
    PRED(28,IPF) =  0.0_JPRB  ! 0 during day
  ENDIF

  ! Approximate functional form of the TMI bias dependence on solar hour
  ! See Geer(2008), Satellite Section internal memo R43.8/AG/08108  
  ZLON = PLON(IPF)
  IF (ZLON< 0.0_JPRB) ZLON=ZLON + 360.0_JPRB
  ZSOLHOUR(IPF) = MOD(KOBTIME(IPF)/10000 + MOD(KOBTIME(IPF)/100, 100)/60.0_JPRB &
                        & + ZLON/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 
  PRED(14,IPF) = COS( RPI * (ZSOLHOUR(IPF)/12.0_JPRB + 0.6_JPRB) ) &
   &           - 0.5_JPRB * EXP( -1.0_JPRB * ((ZSOLHOUR(IPF) - 17)/2.0_JPRB) ** 2 )   

  ZLSMASK= 1.0_JPRB - MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH)) ! 1 over sea, 0 over land
  PRED(27,IPF)= ZWS * ZLSMASK ! surface wind over sea and 0 over land

  !Thermal contrast predictor (only over land)
  !------------------------
  PRED(29,IPF) = -(YDGP%TS(IPF,IH)-YDGP%TF(IPF,YDGP%NFLEVG,IH)) !changed sign for test

ENDDO

! Normalize the predictors
! ------------------------
!DIR$ NOINTERCHANGE
DO I = 1, JPMXNPRED
  DO IPF = 1, YDGP%NDLEN
    IF (PRED(I,IPF)/=RMDI) THEN 
      IF ((I>=16 .AND. I<=18) .OR. I==29) THEN
        !we want these predictors to be 0 over sea after normalization
        PRED(I,IPF) = ((PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I))*MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH))
      ELSEIF (I==27) THEN
        !we want this predictor to be 0 over land/sea ice after normalization
        PRED(I,IPF) = ((PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I))*(1._JPRB-MAX(YDGP%LS(IPF,IH),YDGP%CI(IPF,IH)))
      ELSE
        PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
      ENDIF
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_pred:varbc_predictors',1,ZHOOK_HANDLE)

END SUBROUTINE VARBC_PREDICTORS

!-----------------------------------------------------------------------


!-----------------------------------------------------------------------

FUNCTION PWEIGHT(PRES,PC)
!   PWEIGHT - pressure weight funtion with finite support for radiosondes

!   Purpose.
!   --------
!   Calculates  pressure weight for radiosondes
!   pc1 to pc4 define the corners: pc1 < pc2 < pc3 < pc4
!   linear from 0 to 1 from [pc1,pc2]
!                    1 from [pc2,pc3]
!   linear from 1 to 0 from [pc3,pc4]
!                    0 elsewhere

!   Interface.
!   ----------

!   Input arguments:
!      pres    = pressure
!      pc(4)   = weight function corners
!   Output:
!      pweight = weight between 0 and 1

!   Author.
!   -------
!   Hans Hersbach (ECMWF)

!   Modifications.
!   --------------
!   Original    2014/01/23
!-----------------------------------------------------------------------

 REAL(KIND=JPRB)              :: PWEIGHT
 REAL(KIND=JPRB),INTENT( IN)  :: PRES, PC(4)
 REAL(KIND=JPRB)              :: ZHOOK_HANDLE

 CHARACTER(LEN=*), PARAMETER :: MYNAME =MODNAME//' (pweight)'

 IF (LHOOK) CALL DR_HOOK(MYNAME,0,ZHOOK_HANDLE)

!-First some QC on input corners
 IF (PC(1)>PC(2) .OR. PC(2)>PC(3) .OR. PC(3)> PC(4)) THEN
    WRITE(NULOUT,*)MYNAME//' : corners not ordered',PC
    CALL ABOR1(MYNAME//' : corner points not ordered')
 ENDIF

 IF     (PRES<PC(1)) THEN ;  PWEIGHT=0.
 ELSEIF (PRES<PC(2)) THEN ;  PWEIGHT=(PRES-PC(1))/(PC(2)-PC(1))
 ELSEIF (PRES<PC(3)) THEN ;  PWEIGHT=1.0
 ELSEIF (PRES<PC(4)) THEN ;  PWEIGHT=(PRES-PC(4))/(PC(3)-PC(4))
 ELSE                     ;  PWEIGHT=0.
 ENDIF

 IF (LHOOK) CALL DR_HOOK(MYNAME,1,ZHOOK_HANDLE)

END FUNCTION PWEIGHT

SUBROUTINE VARBC_BODY_PREDICTORS (PPREDNORM, YDGP, KOBDATE, KOBTIME, PLAT, PLON, KDBDY, KCOUNT, PBODYPRED, PRESOBS)
!-----------------------------------------------------------------------
!   BODY_PREDICTORS - Computes bias predictors that are body-dependent

!   Body predictors now live in a "reduced" predictor space from 1:JPMXBODYPRED that
!   maps onto the full set of predictors at JBODYPREDSTART:JBODYSTART+JPMXBODYPRED-1

!   Generalised from the old varbc_pred_rsonde 

!   Modifications.
!   --------------
!   Original    27-Jul-2015

!-----------------------------------------------------------------------

REAL(KIND=JPRB), INTENT(IN)     :: PPREDNORM(:,0:) ! predictor normalization: global mean, stdv
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP  ! Model variables at observation locations
INTEGER(KIND=JPIM),INTENT(IN)   :: KOBDATE(YDGP%NDLEN) ! Observation date as read from ODB
INTEGER(KIND=JPIM),INTENT(IN)   :: KOBTIME(YDGP%NDLEN) ! Observation time as read from ODB
REAL(KIND=JPRB),INTENT(IN)      :: PLAT(YDGP%NDLEN)    ! Observation latitude  [degrees]
REAL(KIND=JPRB),INTENT(IN)      :: PLON(YDGP%NDLEN)    ! Observation longitude [degrees]
INTEGER(KIND=JPIM),INTENT(IN)  :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)  :: KCOUNT(YDGP%NDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PBODYPRED(JPMXBODYPRED,YDGP%NDLEN,KDBDY) 
REAL(KIND=JPRD), INTENT(IN):: PRESOBS(YDGP%NDLEN,KDBDY) 


INTEGER(KIND=JPIM) :: IPF,I,I1,I2,I3,J,IBODY,IPRED,IBODYPRED
INTEGER(KIND=JPIM) :: IYEAR,IMONTH,IDAY,IHOUR
REAL(KIND=JPRB)    :: ZHOOK_HANDLE,ZP,ZPW,ZTH,ZDAWN,ZSOLAR_ELEVATION

REAL(KIND=JPRB)    :: ZC(8) ! corners for constant        predictors
REAL(KIND=JPRB)    :: ZT(4) ! corners for solar-elevation predictors
REAL(KIND=JPRB)    :: ZN(4) ! corners for night-time      predictors

DATA ZC/-1._JPRB, 0._JPRB,  3000._JPRB,  6000._JPRB, 10000._JPRB, 20000._JPRB, 70000._JPRB, 85000._JPRB/
DATA ZT/-1._JPRB, 0._JPRB, 10000._JPRB, 20000._JPRB/

IF (LHOOK) CALL DR_HOOK('VarBC_pred:body_predictors',0,ZHOOK_HANDLE)

! Constants that shape the predictor functions
I1=5 ! window from 100 to 850 hPa
I2=3 ! window from 30  to 200 hPa
I3=1 ! window from top to  60 hPa

ZN(1:3)=LOG(1000._JPRB) ; ZN(4)=LOG(20000._JPRB) ! log(Pascal)

ZDAWN=-7.5_JPRB ! in degrees

DO IBODY = 1, KDBDY
  DO IPF = 1,YDGP%NDLEN
    ZP = PRESOBS(IPF,IBODY)

    IF(IBODY<=KCOUNT(IPF) .AND. ZP/=RMDI) THEN

      PBODYPRED(30-JBODYPREDSTART+1,IPF,IBODY) = PWEIGHT(ZP,ZC(I1:I1+3))           ! window from 100 to 850 hPa
      PBODYPRED(31-JBODYPREDSTART+1,IPF,IBODY) = PWEIGHT(ZP,ZC(I2:I2+3))           ! window from 30  to 200 hPa
      PBODYPRED(32-JBODYPREDSTART+1,IPF,IBODY) = PWEIGHT(ZP,ZC(I3:I3+3))           ! window from top to  60 hPa

      ! Transform solar elevation to normalized quantity >0 day time, <0 night time
      IYEAR   = KOBDATE(IPF)/10000
      IMONTH  = KOBDATE(IPF)/100 - IYEAR*100
      IDAY    = KOBDATE(IPF) - (IYEAR*10000+IMONTH*100)
      IHOUR   = KOBTIME(IPF)/10000
      CALL DIURNAL ( IMONTH, IDAY, IHOUR, PLAT(IPF), PLON(IPF), ZSOLAR_ELEVATION)
      ZTH=(ZSOLAR_ELEVATION-ZDAWN)/(90._JPRB-ZDAWN)

      IF (ZTH>=0) THEN
        ZPW=PWEIGHT(ZP,ZT)                            ! window from top to 200 hPa
        PBODYPRED(33-JBODYPREDSTART+1,IPF,IBODY) = ZPW*ZTH
        PBODYPRED(34-JBODYPREDSTART+1,IPF,IBODY) = ZPW*ZTH*ZTH
        PBODYPRED(35-JBODYPREDSTART+1,IPF,IBODY) = 0._JPRB
      ELSE
        PBODYPRED(33-JBODYPREDSTART+1,IPF,IBODY) = 0._JPRB
        PBODYPRED(34-JBODYPREDSTART+1,IPF,IBODY) = 0._JPRB
        IF(ZP>0.)PBODYPRED(35-JBODYPREDSTART+1,IPF,IBODY) = PWEIGHT(LOG(ZP),ZN) ! window from 10  to 200 hPa
      ENDIF

    ELSE
      PBODYPRED(:,IPF,IBODY) =RMDI
    ENDIF
  ENDDO
ENDDO

! Normalize the predictors
! ------------------------
DO IBODY = 1, KDBDY
  DO IPF = 1,YDGP%NDLEN
    IF(IBODY > KCOUNT(IPF)) CONTINUE

    DO IBODYPRED = 1, JPMXBODYPRED
      IPRED = IBODYPRED+JBODYPREDSTART-1  ! Mapping into the full predictor space

      IF (PBODYPRED(IBODYPRED,IPF,IBODY)/=RMDI) THEN
        PBODYPRED(IBODYPRED,IPF,IBODY) = (PBODYPRED(IBODYPRED,IPF,IBODY)-PPREDNORM(1,IPRED))/PPREDNORM(2,IPRED)
      ENDIF

    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBC_pred:body_predictors',1,ZHOOK_HANDLE)

END SUBROUTINE VARBC_BODY_PREDICTORS

!-----------------------------------------------------------------------


!-----------------------------------------------------------------------

SUBROUTINE VARBC_ACCUM_STATS (YDVARBC, KOBGROUP, PRED, PBODYPRED, KIX, KNPRED, KLEN, KBDLEN )

!  Accumulate bias predictor statistics

!   Input arguments: 
!      pred   = predictor values
!      kix    = VarBC obs group ID for each obs
!      knpred = number of predictors required
!      klen   = actual number of obs (profiles)
!      kbdlen = max number of body entries

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM),INTENT(IN) :: KOBGROUP 
INTEGER(KIND=JPIM),INTENT(IN) :: KNPRED 
INTEGER(KIND=JPIM),INTENT(IN) :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN) :: KBDLEN 
REAL(KIND=JPRB)   ,INTENT(IN) :: PRED(0:JPMXNPRED,KLEN) 
REAL(KIND=JPRB), POINTER, INTENT(IN) :: PBODYPRED(:,:,:) !(JPMXBODYPRED,KLEN,KBDLEN) 
INTEGER(KIND=JPIM),INTENT(IN) :: KIX(KLEN,KBDLEN)

INTEGER(KIND=JPIM) :: I, IPF, J, IX, IBD, INPRED, IP, JP, IPB, JPB
LOGICAL            :: LL_MASK_KIX(KLEN)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (varbc_accum_stats)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:varbc_accum_stats',0,ZHOOK_HANDLE)

IF (.NOT. LREPRO4DVAR) THEN

!$OMP ORDERED
  DO IX = 1, KOBGROUP
    ASSOCIATE(AQREDMEAN=>YDVARBC(IX)%APREDMEAN,MQREDXCNT=>YDVARBC(IX)%MPREDXCNT,&
   &          AQREDXCOV=>YDVARBC(IX)%APREDXCOV,  NQREDCS=>YDVARBC(IX)%NPREDCS)

    !-See if any pred data applies to this obgroup
    LL_MASK_KIX(:) = .FALSE.
    DO IBD=1, KBDLEN
      LL_MASK_KIX(:) = LL_MASK_KIX(:) .OR. (KIX(:,IBD) == IX)
    ENDDO
    IF( .NOT. ANY( LL_MASK_KIX ) ) CYCLE

    INPRED=YDVARBC(IX)%NPARAM
    DO I = 1, INPRED
      IP=NQREDCS(I)
      IF(IP >= JBODYPREDSTART .AND. IP <= JBODYPREDSTART+JPMXBODYPRED-1) THEN

        ! Body predictors 
        ! AJGDB Cross-correlations with non-body predictors not yet allowed,
        ! just as in HHack - relying on the fact that only ERA radiosonde use body predictors as yet. 
        ! AJGDB definitely improving on HHack but could be better...
        ! AJGDB ... long term aim is to make all predictors "body" but to store only the relevant
        !       predictor in a single PRED array.
        ! AJGDB SIGSEGV intended if this pointer isn't allocated - if you're using body predictors it should be!
        IPB = IP-JBODYPREDSTART+1

        AQREDMEAN(I) = AQREDMEAN(I) + &
         & SUM( PBODYPRED(IPB,:,:), MASK = (PBODYPRED(IPB,:,:)/=RMDI) .AND. (KIX(:,:)==IX))
 
        DO J = I, JPMXBODYPRED
          JP=NQREDCS(J)
          JPB=JP-JBODYPREDSTART+1
          MQREDXCNT(I,J) = MQREDXCNT(I,J) + &
            & COUNT((PBODYPRED(IPB,:,:)/=RMDI) .AND. (PBODYPRED(JPB,:,:)/=RMDI) .AND. (KIX(:,:)==IX))
          AQREDXCOV(I,J) = AQREDXCOV(I,J) + SUM(PBODYPRED(IPB,:,:)*PBODYPRED(JPB,:,:), &
            &  MASK= (PBODYPRED(IPB,:,:)/=RMDI) .AND. (PBODYPRED(JPB,:,:)/=RMDI) .AND. (KIX(:,:)==IX))
        ENDDO

      ELSE

        ! Ordinary predictors (not varying by body entry)
        AQREDMEAN(I) = AQREDMEAN(I) + &
         & SUM( PRED(IP,:), MASK = (PRED(IP,:)/=RMDI) .AND. LL_MASK_KIX)
 
        DO J = I, INPRED
          JP=NQREDCS(J)
          MQREDXCNT(I,J) = MQREDXCNT(I,J) + &
            & COUNT((PRED(IP,:)/=RMDI) .AND. (PRED(JP,:)/=RMDI) .AND. LL_MASK_KIX)
          AQREDXCOV(I,J) = AQREDXCOV(I,J) + SUM(PRED(IP,:)*PRED(JP,:), &
            &  MASK= (PRED(IP,:)/=RMDI) .AND. (PRED(JP,:)/=RMDI) .AND. LL_MASK_KIX)
        ENDDO

      ENDIF

    ENDDO
    END ASSOCIATE
  ENDDO

!$OMP END ORDERED

ELSE

 ! AJGDB - repro version needs to be updated after the pre-OOPS VarBC changes
 ! note that it probably won't work in OOPS - uses all kind of globals :)

!$OMP CRITICAL
  DO I = 1, KLEN
    IF (NMIXBUF_CNT+2+KBDLEN > NMIXBUF_LEN) &
      & CALL ABOR1(MYNAME//': nmixbuf_len too small')
    IF (NAPREDBUF_CNT+KNPRED+1 > NAPREDBUF_LEN) &
      & CALL ABOR1(MYNAME//': napredbuf_len too small')

    MIXBUF(NMIXBUF_CNT+1) = KBDLEN
    MIXBUF(NMIXBUF_CNT+2) = KNPRED
    MIXBUF(NMIXBUF_CNT+3:NMIXBUF_CNT+3+KBDLEN-1) = KIX(I,1:KBDLEN)
    NMIXBUF_CNT = NMIXBUF_CNT + 2 + KBDLEN

    APREDBUF(NAPREDBUF_CNT+1:NAPREDBUF_CNT+1+KNPRED) = PRED(0:KNPRED,I)
    NAPREDBUF_CNT = NAPREDBUF_CNT + KNPRED + 1
  ENDDO
!$OMP END CRITICAL

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBC_pred:varbc_accum_stats',1,ZHOOK_HANDLE)

END SUBROUTINE VARBC_ACCUM_STATS

!-----------------------------------------------------------------------

SUBROUTINE PRED_STATS(YDVARBC, CPREDDESC, PPREDNORM, KOBGROUP)
!-----------------------------------------------------------------------
!   PRINT_STATS - Finalize and print bias predictor statistics

!   Purpose. 
!   --------
!   Finalizes bias predictor statistics collected in EVAL_PREDICTORS
!   and prints them

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!   30-Jun-2011  A. Geer     Less verbose output 
!   18-Jul-2012  A. Geer     Bugfix for LREPRO4DVAR when some PEs have no obs
!-----------------------------------------------------------------------

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
CHARACTER(LEN=JPREDNAME), INTENT(IN) :: CPREDDESC(0:) ! predictor descriptions
REAL(KIND=JPRB), INTENT(IN)   :: PPREDNORM(:,0:) ! predictor normalization: global mean, stdv
INTEGER(KIND=JPIM),INTENT(IN) :: KOBGROUP 

INTEGER(KIND=JPIM)              :: I_NW  
INTEGER(KIND=JPIM)              :: I_NW2 
REAL(KIND=JPRB)                 :: ZCORR
REAL(KIND=JPRB)   , ALLOCATABLE :: ZWORK_COV(:), ZWORK_MEAN(:), ZXCOV(:,:), ZMEAN(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IWORK_CNT(:),IXCNT(:,:)
REAL(KIND=JPRB)   , ALLOCATABLE :: ZPREDS(:,:), ZPREDXCOV(:,:), ZPREDXCOVG(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IPREDXCNT(:), INL(:)
INTEGER(KIND=JPIM)              :: I, J, I_K, II, JJ, I_KK, I_KKG
INTEGER(KIND=JPIM)              :: IX, ICOUNT, INPRED, INOBS, INPARAM
INTEGER(KIND=JPIM)              :: IMIXBUF_IDX, IAPREDBUF_IDX
INTEGER(KIND=JPIM)              :: IXS(SIZE(YDVARBC))
CHARACTER(LEN=3)                :: CLPRED(0:JPMXNPRED)
CHARACTER(LEN=8)                :: CLCORR(0:JPMXNPRED)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (print_stats)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:print_stats',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') MYNAME//': Gather and print predictor statistics'

IF (LIFSTRAJ) THEN
  IF (.NOT. LREPRO4DVAR) THEN  

    ! Size of packed arrays for message passing
    I_NW =0
    I_NW2=0
    DO IX=1,KOBGROUP
       I_NW = I_NW + YDVARBC(IX)%NPARAM
       I_NW2= I_NW2+ YDVARBC(IX)%NPARAM*(1+YDVARBC(IX)%NPARAM)/2
    ENDDO

    ALLOCATE( IWORK_CNT(I_NW2) )
    ALLOCATE( ZWORK_COV(I_NW2), ZWORK_MEAN(I_NW) )

    ! Sum across processors
    ! ---------------------
    II = 0
    JJ = 0
    DO IX = 1,KOBGROUP
      ASSOCIATE(YD => YDVARBC(IX))
       INPARAM=YD%NPARAM
       DO I = 1, INPARAM
        II = II + 1
        ZWORK_MEAN(II) = YD%APREDMEAN(I)
        DO J = I, INPARAM
          JJ = JJ + 1
          IWORK_CNT(JJ) = YD%MPREDXCNT(I,J)
          ZWORK_COV(JJ) = YD%APREDXCOV(I,J)
        ENDDO
       ENDDO
      END ASSOCIATE
    ENDDO

    CALL GSTATS(308,0)
    CALL MPL_ALLREDUCE(IWORK_CNT, 'sum',LDREPROD=.FALSE.,CDSTRING='VARBC_PRED:PRINT_STATS')
    CALL MPL_ALLREDUCE(ZWORK_MEAN,'sum',LDREPROD=.TRUE. ,CDSTRING='VARBC_PRED:PRINT_STATS')
    CALL MPL_ALLREDUCE(ZWORK_COV, 'sum',LDREPROD=.TRUE. ,CDSTRING='VARBC_PRED:PRINT_STATS')
    CALL GSTATS(308,1)

    II = 0
    JJ = 0
    DO IX = 1,KOBGROUP
      ASSOCIATE(YD => YDVARBC(IX))
       INPARAM=YD%NPARAM
       DO I = 1, INPARAM
        II = II + 1
        YD%APREDMEAN(I) = ZWORK_MEAN(II)
        DO J = I, INPARAM
          JJ = JJ + 1
          YD%MPREDXCNT(I,J) = IWORK_CNT(JJ)
          YD%APREDXCOV(I,J) = ZWORK_COV(JJ)
        ENDDO
       ENDDO
      END ASSOCIATE
    ENDDO

    DEALLOCATE( IWORK_CNT )
    DEALLOCATE( ZWORK_COV, ZWORK_MEAN )

  ELSE

    CALL ABOR1('AJGDB: lrepro4dvar currently broken')

! AJGDB lrepro4dvar currently broken    INOBS = SUM(MLNSET(1:NSETOT)) + NSETOT + 1
    I_NW  = (JPMXNPRED+1) * (JPMXNPRED+2)/2 ! triangular
    I_NW2 = JPMXNPRED+1

    ALLOCATE( ZPREDS(INOBS+1,0:JPMXNPRED) )
    ALLOCATE( IPREDXCNT(I_NW) )
    ALLOCATE( ZPREDXCOV(INOBS+1,I_NW) )
    ALLOCATE( ZPREDXCOVG(I_NW) )
    ALLOCATE( INL(I_NW) )
    ALLOCATE( IXCNT(0:JPMXNPRED,0:JPMXNPRED) )
    ALLOCATE( ZXCOV(0:JPMXNPRED,0:JPMXNPRED) )
    ALLOCATE( ZMEAN(0:JPMXNPRED            ) )
    
    DO IX = 1,KOBGROUP
      IMIXBUF_IDX = 0
      IAPREDBUF_IDX = 0
      I_KK = 0
      DO I = 1, INOBS
        ZPREDS(I_KK+1,0:JPMXNPRED) = 0.0_JPRB
        IF (IMIXBUF_IDX >= NMIXBUF_CNT) GOTO 100
        ICOUNT = MIXBUF(IMIXBUF_IDX+1)
        INPRED = MIXBUF(IMIXBUF_IDX+2)        
        IF (ICOUNT > SIZE(YDVARBC)) &
        & CALL ABOR1(MYNAME//': too many groups')
        IF (INPRED > JPMXNPRED) &
        & CALL ABOR1(MYNAME//': too many preds')
        IXS(1:ICOUNT) = MIXBUF(IMIXBUF_IDX+3:IMIXBUF_IDX+3+ICOUNT-1)
        IMIXBUF_IDX = IMIXBUF_IDX + 2 + ICOUNT
        ZPREDS(I_KK+1,0:INPRED) = APREDBUF(IAPREDBUF_IDX+1:IAPREDBUF_IDX+1+INPRED)
        IAPREDBUF_IDX = IAPREDBUF_IDX + INPRED + 1
        IF (ANY(IXS(1:ICOUNT) == IX)) I_KK = I_KK + 1
      ENDDO

      PRINT *, 'Not enough inobs',inobs
      CALL ABOR1(MYNAME//': more observations than inobs')

100   CONTINUE

      I_KKG = I_KK
      CALL GSTATS(308,0)
      CALL MPL_ALLREDUCE(I_KKG,'sum',LDREPROD=.FALSE.,CDSTRING='VARBC_PRED:PRINT_STATS')
      CALL GSTATS(308,1)

      IF (I_KKG == 0) CYCLE

      IPREDXCNT(:) = 0
      ZPREDXCOV(:,:) = 0.0_JPRB

      IF (I_KK > 0) THEN
        JJ = 0
          DO I = 0, JPMXNPRED
            DO J = I, INPRED
            JJ = JJ + 1
            DO I_K = 1, I_KK
              IF ((ZPREDS(I_K,I) /= RMDI) .AND. ZPREDS(I_K,J) /= RMDI) THEN
                ZPREDXCOV(I_K,JJ) = ZPREDS(I_K,I)*ZPREDS(I_K,J)             
                IPREDXCNT(JJ)   = IPREDXCNT(JJ) + 1
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDIF


      INL(:) = I_KK
      CALL ORDER_INDEP_GLOBAL_SUM2(ZPREDS(1:I_KK,:),ZMEAN,I_NW2,1,INL(1:I_NW2))
      CALL ORDER_INDEP_GLOBAL_SUM2(ZPREDXCOV(1:I_KK,:),ZPREDXCOVG,I_NW,1,INL(1:I_NW))
      CALL MPL_ALLREDUCE(IPREDXCNT(:),'sum',LDREPROD=.FALSE.,CDSTRING='VARBC_PRED:PRINT_STATS')

      CALL GSTATS(308,0)
      JJ = 0
      DO I = 0, JPMXNPRED
        DO J = I, JPMXNPRED
          JJ = JJ + 1
          IXCNT(I,J) = IPREDXCNT(JJ)
          ZXCOV(I,J) = ZPREDXCOVG(JJ)
        ENDDO
      ENDDO

      ASSOCIATE(YD => YDVARBC(IX))
      DO I = 1, YD%NPARAM
         II=YD%NPREDCS(I)
         DO J = I, YD%NPARAM
           JJ=YD%NPREDCS(J)
           YD%MPREDXCNT(I,J) = IXCNT(II,JJ)
           YD%APREDXCOV(I,J) = ZXCOV(II,JJ)
         ENDDO
         YD%APREDMEAN(I) = ZMEAN(II)
      ENDDO
      END ASSOCIATE
      CALL GSTATS(308,1)
    ENDDO

    DEALLOCATE( ZPREDS )
    DEALLOCATE( IPREDXCNT )
    DEALLOCATE( ZPREDXCOV )
    DEALLOCATE( ZPREDXCOVG )
    DEALLOCATE( INL )
    DEALLOCATE( IXCNT,ZXCOV,ZMEAN )
  ENDIF

  ! Compute predictor means and covariances
  ! ---------------------------------------
  DO IX = 1,KOBGROUP
   ASSOCIATE(YD => YDVARBC(IX))
    DO I = 1, YD%NPARAM
      IF (YD%MPREDXCNT(I,I)>0) THEN
        YD%APREDMEAN(I) = YD%APREDMEAN(I)/YD%MPREDXCNT(I,I)
      ELSE
        YD%APREDMEAN(I) = RMDI
      ENDIF
    ENDDO
   END ASSOCIATE
  ENDDO

  DO IX = 1,KOBGROUP
   ASSOCIATE(YD => YDVARBC(IX))
    DO I = 1, YD%NPARAM
      DO J = I, YD%NPARAM
        IF (YD%MPREDXCNT(I,J)>0) THEN
          YD%APREDXCOV(I,J) = YD%APREDXCOV(I,J)/YD%MPREDXCNT(I,J) - &
            & YD%APREDMEAN(I)*YD%APREDMEAN(J)
        ELSE
          YD%APREDXCOV(I,J) = RMDI
        ENDIF
        YD%APREDXCOV(J,I) = YD%APREDXCOV(I,J)
      ENDDO
      YD%APREDXCOV(I,I) = MAX(0.0_JPRB,YD%APREDXCOV(I,I))
    ENDDO
   END ASSOCIATE
  ENDDO

ENDIF

! Print predictor descriptions and statistics
! ------------------------------------------- 
WRITE(NULOUT,'(/,a,/)') 'Predictor definitions:'
DO I = 0, JPMXNPRED
  IF (I<10) THEN
    WRITE(CLPRED(I),'(a1,i1,1x)') 'p', I
  ELSE
    WRITE(CLPRED(I),'(a1,i2)') 'p', I
  ENDIF
  IF (I==0) THEN
     WRITE(NULOUT,'(3a)') CLPRED(0), ': ', CPREDDESC(0)
  ELSE
    IF (SIZE(PPREDNORM,1)==1) &
     & WRITE(NULOUT,'(4a,f8.1)') &
     & CLPRED(I), ': ', CPREDDESC(I), ' divided by ', PPREDNORM(1,I)
    IF (SIZE(PPREDNORM,1)==2) &
     & WRITE(NULOUT,'(4a,f10.1,a,f10.1)') &
     & CLPRED(I), ': ', CPREDDESC(I), ' minus ', PPREDNORM(1,I), &
     &                               ' divided by ', PPREDNORM(2,I)
  ENDIF
ENDDO

IF (.FALSE.) THEN

  ! With the introudction of AIREPs this level of output has become excessive
  ! It remains in the code in case we add a future "verbose" option for VarBC

  WRITE(NULOUT,'(/,a,/)') 'Cross-correlations:'    

  ALLOCATE( IXCNT(0:JPMXNPRED,0:JPMXNPRED) )
  ALLOCATE( ZXCOV(0:JPMXNPRED,0:JPMXNPRED) )
  ALLOCATE( ZMEAN(0:JPMXNPRED            ) )

  DO IX = 1,KOBGROUP

    WRITE(NULOUT,*) 'ix', IX
    WRITE(NULOUT,'(4x,a,4x,a,4x,a,99(5x,a3))') 'nsample','mean','stdv', CLPRED

    IXCNT(:,:)=0
    ZXCOV(:,:)=0.0_JPRB
    ZMEAN(:  )=0.0_JPRB
    ASSOCIATE(YD => YDVARBC(IX))
     DO I = 1, YD%NPARAM
      II=YD%NPREDCS(I)
      DO J = I, YD%NPARAM
        JJ=YD%NPREDCS(J)
        IXCNT(II,JJ) = YD%MPREDXCNT(I,J)
        ZXCOV(II,JJ) = YD%APREDXCOV(I,J)
      ENDDO
      ZMEAN(II) = YD%APREDMEAN(I)
     ENDDO
    END ASSOCIATE

    DO I = 0, JPMXNPRED
      IF (I<10) THEN
        WRITE(CLPRED(I),'(a1,i1,1x)') 'p', I
      ELSE
        WRITE(CLPRED(I),'(a1,i2)') 'p', I
      ENDIF
      IF (IXCNT(I,I)>0) THEN
        CLCORR(0:JPMXNPRED) = '       '
        DO J = 0, JPMXNPRED
          IF (IXCNT(I,J)>0 .AND. ZXCOV(I,I)*ZXCOV(J,J)>0) THEN
            ZCORR = ZXCOV(I,J)/SQRT(ZXCOV(I,I)*ZXCOV(J,J))
            WRITE(CLCORR(J),'(f8.3)') ZCORR
          ENDIF
        ENDDO
        WRITE(NULOUT,'(a,i8,2f8.3,99a8)') &
       & CLPRED(I),IXCNT(I,I),ZMEAN(I),SQRT(ZXCOV(I,I)),CLCORR  
      ELSE
        WRITE(NULOUT,'(a,i8)') CLPRED(I),IXCNT(I,I)
      ENDIF
    ENDDO

  ENDDO
  DEALLOCATE( IXCNT, ZXCOV, ZMEAN )

ENDIF

WRITE(NULOUT,'(/)')

IF (LHOOK) CALL DR_HOOK('VarBC_pred:print_stats',1,ZHOOK_HANDLE)

END SUBROUTINE PRED_STATS

!-----------------------------------------------------------------------

END MODULE VARBC_PRED
