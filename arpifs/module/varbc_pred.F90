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
!------------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCT0    , ONLY : LIFSTRAJ, LECMWF
USE YOMOBSET  , ONLY : MLNSET, NSETOT
USE YOMANCS   , ONLY : RMDI, RDEGREES 
USE YOMCST    , ONLY : RG, RPI
USE YOMVAR    , ONLY : LREPRO4DVAR, LTOY42
USE YOMLUN    , ONLY : NULOUT
USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE VARBC_TABLE, ONLY : YVARBC, NOBGROUP, JPMXNGROUP, JPMXNQCPARMS
USE ORDER_INDEPENDENT_SUMMATION_MOD , ONLY : ORDER_INDEP_GLOBAL_SUM2

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC VARBC_PRED_RAD, VARBC_PRED_TO3, VARBC_PRED_AIREP, VARBC_PRED_STATS, &
        & VARBC_PRED_SETUP, VARBC_PRED_GBRAD, VARBC_PRED_RSONDE, VARBC_PRED_SFCOBS, VARBC_ACCUM_STATS
PUBLIC JPMXNPRED, NPREDCS_RAD, NPREDCS_TO3, NPREDCS_AIREP, NPREDCS_GBRAD, &
        & NPREDCS_RSONDE, NPREDCS_SFCOBS
PUBLIC NQCPARMS
PUBLIC NMIXBUF_LEN, NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT, MIXBUF, APREDBUF

INTERFACE VARBC_PRED_RAD
  MODULE PROCEDURE PREDICTORS_RAD
END INTERFACE VARBC_PRED_RAD

INTERFACE VARBC_PRED_TO3
  MODULE PROCEDURE PREDICTORS_TO3
END INTERFACE VARBC_PRED_TO3

INTERFACE VARBC_PRED_AIREP
  MODULE PROCEDURE PREDICTORS_AIREP
END INTERFACE VARBC_PRED_AIREP

INTERFACE VARBC_PRED_GBRAD
  MODULE PROCEDURE PREDICTORS_GBRAD
END INTERFACE VARBC_PRED_GBRAD

INTERFACE VARBC_PRED_RSONDE
  MODULE PROCEDURE PREDICTORS_RSONDE
END INTERFACE VARBC_PRED_RSONDE

INTERFACE VARBC_PRED_SFCOBS
  MODULE PROCEDURE PREDICTORS_SFCOBS
END INTERFACE VARBC_PRED_SFCOBS

INTERFACE VARBC_PRED_STATS
  MODULE PROCEDURE PRINT_STATS
END INTERFACE VARBC_PRED_STATS

INTERFACE VARBC_PRED_SETUP
  MODULE PROCEDURE PREDICTORS_SETUP
END INTERFACE VARBC_PRED_SETUP


CHARACTER(LEN=*), PARAMETER :: MODNAME = 'VarBC_pred'

! Maximum number of QC parameters:
! ---------------------------------
INTEGER(KIND=JPIM), PARAMETER :: NQCPARMS = JPMXNQCPARMS

! Predictor information:
! ---------------------
!   jpmxnpred     predictors are indexed from 0 to jpmxnpred
!   cpreddesc     predictor descriptions (for printing)
!   pprednorm     predictor normalization: global mean, stdv

INTEGER(KIND=JPIM), PARAMETER :: JPMXNPRED = 36
CHARACTER(LEN=21) :: CPREDDESC(0:JPMXNPRED)
REAL(KIND=JPRB) :: PPREDNORM(2,0:JPMXNPRED)

! Lists of available predictors by data type
! ------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: NPREDCS_RAD  (19) = (/0,1,2,3,4,5,6,7,8,9,10,11,12,   14,15,16,17,18         ,36/)
INTEGER(KIND=JPIM), PARAMETER :: NPREDCS_TO3  ( 7) = (/0,1,                         13,   15,         27,28,29   /)
INTEGER(KIND=JPIM), PARAMETER :: NPREDCS_AIREP( 3) = (/0,25,26                                                   /)
INTEGER(KIND=JPIM), PARAMETER :: NPREDCS_GBRAD( 6) = (/19,20,21,22,23,24                                         /)
INTEGER(KIND=JPIM), PARAMETER :: NPREDCS_RSONDE(6) = (/30,31,32,33,34,35                                      /)
INTEGER(KIND=JPIM), PARAMETER :: NPREDCS_SFCOBS(1) = (/0                                                      /)
! Extra arrays for computing reproducible predictor statistics
! ------------------------------------------------------------
INTEGER(KIND=JPIM) :: NMIXBUF_LEN, NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT
INTEGER(KIND=JPIM), ALLOCATABLE :: MIXBUF(:)
REAL(KIND=JPRB),    ALLOCATABLE :: APREDBUF(:)

!-----------------------------------------------------------------------

#include "abor1.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE PREDICTORS_SETUP

! Different setup for ECMWF and METEO-FRANCE

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_setup',0,ZHOOK_HANDLE)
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

SUBROUTINE PREDICTORS_RAD (KDLEN, KLEN, PPRES, &
                         & PZPP5, PQPP5, PLS5, PCI5, &
                         & PTS5, PUS5,  PVS5, PNVANG, PSOLZEANG, &
                         & PSOLHOUR, KLEV,  KNPRED, PRED)
!-----------------------------------------------------------------------
!   PREDICTORS_RAD - Radiance bias predictors

!   Purpose. 
!   --------
!   Calculates radiance bias predictors and accumulates statistics

!   Interface.
!   ----------
!   Input arguments: 
!      kdlen  = maximum number of obs (profiles)
!      klen   = actual number of obs (profiles)
!      ppres  = pressure levels
!      pzpp5  = model geopotential
!      pqpp5  = model humidities
!      pts5   = model surface temperatures
!      pus5   = model surface u-wind
!      pvs5   = model surface v-wind
!      pnvang = satellite nadir viewing angle
!      psolzeang = solar zenith angle at observation point
!      psolhour = fractional solar hour at observation point
!      klev   = number of pressure levels
!      knpred = number of predictors required
!   Output arguments:
!      pred   = bias predictors 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!      P.Burton : 29-09-04 LVARBC cleanup & OpenMP bit-reprod fix.
!      T.Auligne: 09-12-05 Added Nadir viewing angle (and powers) 
!                             for scan component of the bias
!      D.Dee    : 2008/03/01 Moved to this module
!      A.Geer   : 03-Oct-2008 Solar zenith angle is now input, rather than 
!                             directly read from ODB.
!      A.Geer   : 03-Dec-2008 Calculate a TMI diurnal bias correction
!      B.Krzeminski: 16-Feb-2008 added new predictors for AMSU-A over land
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)  :: KNPRED 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRES(KDLEN,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PZPP5(KDLEN,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PQPP5(KDLEN,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCI5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PTS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PUS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PVS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PNVANG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PSOLZEANG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PSOLHOUR(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRED(0:KNPRED,KLEN) 

REAL(KIND=JPRB), ALLOCATABLE :: ZQ(:)   ! model specific humidity profile
REAL(KIND=JPRB), ALLOCATABLE :: ZP(:)   ! pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZLP(:)  ! log pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZDP(:)  ! delta pressure

! Required pressure levels
REAL(KIND=JPRB) :: ZPLEV(7)

! Etc.

REAL(KIND=JPRB)    :: ZTS ! model skin temperature
REAL(KIND=JPRB)    :: ZWS ! model surface wind speed
REAL(KIND=JPRB)    :: ZNVANG ! satellite nadir viewing angle
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPRB)    :: ZZLEV(SIZE(ZPLEV))
REAL(KIND=JPRB)    :: ZLPLEV(SIZE(ZPLEV))

INTEGER(KIND=JPIM) :: ILEV
INTEGER(KIND=JPIM) :: I, IPF, J
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (predictors_rad)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_rad',0,ZHOOK_HANDLE)

IF (KNPRED>JPMXNPRED) CALL ABOR1(MYNAME//': Requesting unsupported predictors')

! ------------------------------------------------------
! pred(0,:) -  1 (constant)
! pred(1,:) -  1000-300 thickness
! pred(2,:) -  200-50 thickness
! pred(3,:) -  T_skin
! pred(4,:) -  total column precipitable water
! pred(5,:) -  Stratosphere 1 2-10 hPa thickness
! pred(6,:) -  Stratosphere 2
! pred(7,:) -  surface wind speed
! pred(8,:) -  satellite nadir viewing angle
! pred(9,:) -  satellite nadir viewing angle **2
! pred(10,:)-  satellite nadir viewing angle **3
! pred(11,:)-  satellite nadir viewing angle **4
! pred(12,:)-  cosine solar zenith angle
! pred(14,:)-  TMI diurnal bias
! pred(15,:)-  0 over sea, 1 over land
! predictor(16,:) - 0 over sea, nadir viewing angle over land
! predictor(17,:) - 0 over sea, nadir viewing angle **2  over land
! predictor(18,:) - 0 over sea, nadir viewing angle **3  over land
! predictor(19,:) - ln(rain rate+1)    (1)
! predictor(20,:) - ln(rain rate+1)**2 (1)
! predictor(21,:) - ln(rain rate+1)**3 (1)
! predictor(22,:) - ln(rain rate+1)    (2)
! predictor(23,:) - ln(rain rate+1)**2 (2)
! predictor(24,:) - ln(rain rate+1)**3 (2)
! predictor(36,:) - cosine solar zenith angle (between 1 and -1)

ALLOCATE (ZQ(KLEV), ZP(KLEV), ZLP(KLEV), ZDP(KLEV-1))

PRED(0,:) = 1.0_JPRB

IF(LECMWF)THEN
  ZPLEV(:)=(/1.0_JPRB,   5.0_JPRB,   10.0_JPRB,&
 &                  50.0_JPRB,200.0_JPRB,300.0_JPRB,1000.0_JPRB/)*100.0_JPRB
ELSE ! METEO-FRANCE
  ZPLEV(:)=(/2.0_JPRB,   5.0_JPRB,   10.0_JPRB,&
 &                  50.0_JPRB,200.0_JPRB,300.0_JPRB,1000.0_JPRB/)*100.0_JPRB
ENDIF

ZLPLEV = LOG(ZPLEV)

DO IPF = 1, KLEN

  ZP (1:KLEV) = PPRES(IPF,1:KLEV)  ! [Pa]
  ZLP(1:KLEV) = LOG(PPRES(IPF,1:KLEV))
  ZQ (1:KLEV) = PQPP5(IPF,1:KLEV)
  ZTS = PTS5(IPF)
  ZWS = SQRT(PUS5(IPF)*PUS5(IPF) + PVS5(IPF)*PVS5(IPF))
  ZNVANG = PNVANG(IPF)

  ! Interpolate geopotential to required levels
  ! (also extrapolates linearly if requested level below the surface,
  ! e.g., for z1000)
  IF (.NOT. LTOY42) THEN
     DO J = 1, SIZE(ZPLEV)
        ILEV = KLEV
        DO I = KLEV-1, 1, -1
           IF (ZP(I) > ZPLEV(J)) THEN
              ILEV = I
           ELSE
              EXIT
           ENDIF
        ENDDO
        ZW1 = (ZLPLEV(J)-ZLP(ILEV-1))/(ZLP(ILEV)-ZLP(ILEV-1))
        ZW2 = 1.0_JPRB-ZW1
        ZZLEV(J) = ZW1*PZPP5(IPF,ILEV) + ZW2*PZPP5(IPF,ILEV-1)
     ENDDO
  ELSE
     ZZLEV(1:SIZE(ZPLEV)) = 0.0_JPRB
  ENDIF


  ZDP(1:KLEV-1) = ZP(2:KLEV) - ZP(1:KLEV-1)

  PRED(1,IPF) = (ZZLEV(6)-ZZLEV(7))/RG   ! 1000-300 hPa
  PRED(2,IPF) = (ZZLEV(4)-ZZLEV(5))/RG   ! 200-50 hPa
  PRED(3,IPF) = ZTS
  PRED(4,IPF) = 0.5*SUM((ZQ(2:KLEV)+ZQ(1:KLEV-1))*ZDP(1:KLEV-1))/RG
! "Total column equivalent total water vapour"
! This approximates what was done when predictors were calculated
! on RTTOV levels, ie hold q constant below the surface.
  IF (ZP(KLEV) < 101325.0_JPRB) THEN
    PRED(4,IPF) = PRED(4,IPF) + ZQ(KLEV)*(101325.0_JPRB - ZP(KLEV))/RG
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
  IF (ZNVANG /= RMDI)THEN
    PRED(8,IPF) = ZNVANG
    PRED(9,IPF) = ZNVANG**2
    PRED(10,IPF)= ZNVANG**3
    PRED(11,IPF)= ZNVANG**4
    PRED(15,IPF)= MAX(PLS5(IPF),PCI5(IPF))
    PRED(16,IPF)= MAX(PLS5(IPF),PCI5(IPF)) * ZNVANG
    PRED(17,IPF)= MAX(PLS5(IPF),PCI5(IPF)) * ZNVANG**2
    PRED(18,IPF)= MAX(PLS5(IPF),PCI5(IPF)) * ZNVANG**3
  ENDIF
  IF (PSOLZEANG(IPF) /= RMDI)THEN
    IF(PSOLZEANG(IPF) < 90._JPRB .AND. PSOLZEANG(IPF) > -90._JPRB)THEN
      PRED(12,IPF) = COS(PSOLZEANG(IPF) / RDEGREES)
    ELSE
      PRED(12,IPF) = 0.0_JPRB
    ENDIF
    PRED(36,IPF) = COS(PSOLZEANG(IPF) / RDEGREES)
  ENDIF

  ! Approximate functional form of the TMI bias dependence on solar hour
  ! See Geer(2008), Satellite Section internal memo R43.8/AG/08108  
  PRED(14,IPF) = COS( RPI * (PSOLHOUR(IPF)/12.0_JPRB + 0.6_JPRB) ) &
   &           - 0.5_JPRB * EXP( -1.0_JPRB * ((PSOLHOUR(IPF) - 17)/2.0_JPRB) ** 2 )   

ENDDO

DEALLOCATE(ZQ, ZP, ZLP, ZDP)

! Normalize the predictors
! ------------------------
!DIR$ NOINTERCHANGE
DO I = 1, JPMXNPRED
  DO IPF = 1, KLEN
    IF (PRED(I,IPF)/=RMDI) THEN 
      IF (I>=16 .AND. I<=18) THEN
        !we want these predictors to be 0 over sea after normalization
        PRED(I,IPF) = ((PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I))*MAX(PLS5(IPF),PCI5(IPF))
      ELSE
      PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
    ENDIF
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------

!WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_rad',1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_RAD
!-----------------------------------------------------------------------

SUBROUTINE PREDICTORS_TO3 (KDLEN,KLEN, PPRES, PZPP5, PTS5,PTAIR5, PSOLAR, &
 & PUS5, PVS5, PLS5, PCI5, PTCC5, KLEV, KNPRED, PRED)
!----------------------------------------------------------------------
!   PREDICTORS_TO3 - Ozone bias predictors

!   Purpose. 
!   --------
!   Calculates ozone bias predictors and accumulates statistics

!   Interface.
!   ----------

!   Input arguments: 
!      kdlen  = maximum number of obs (profiles)
!      klen   = actual number of obs (profiles)
!      pts5   = Model surfact temperatures
!      ptair5 = Temperature of lowest model level
!      ppres  = pressure levels
!      pzpp5  = model geopotential
!      psolar = solar elevation for each obs
!      pus5   = model surface u-wind
!      pvs5   = model surface v-wind
!      pls5 = land 
!      pci5 = sea ice
!      ptcc5 = total cloud cover
!      klev   = number of pressure levels
!      knpred = number of predictors required
!   Output arguments:
!      pred   = bias predictors 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PTS5(KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PTAIR5(KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRES(KDLEN,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PZPP5(KDLEN,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PSOLAR(KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PUS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PVS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PLS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCI5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PTCC5(KDLEN)
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)  :: KNPRED 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRED(0:KNPRED,KLEN) 

REAL(KIND=JPRB), ALLOCATABLE :: ZP(:)   ! pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZLP(:)  ! log pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZDP(:)  ! delta pressure

! Required pressure levels
REAL(KIND=JPRB) :: ZPLEV(2)

! Etc.

INTEGER(KIND=JPIM) :: I, J, IPF, ILEV
REAL(KIND=JPRB)    :: ZWS, ZLSMASK
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPRB)    :: ZZLEV(SIZE(ZPLEV))
REAL(KIND=JPRB)    :: ZLPLEV(SIZE(ZPLEV))

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (predictors_to3)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_to3',0,ZHOOK_HANDLE)

IF (KNPRED>JPMXNPRED) CALL ABOR1(MYNAME//': Requesting unsupported predictors')

! ------------------------------------------------------
! pred( 0,:) -  1 (constant)
! pred(1,:) -  1000-300 thickness
! pred(13,:) -  solar elevation
! pred(15,:)-  0 over sea, 1 over land and sea ice
! pred(27,:) -  surface wind speed multiplied by land/sea mask 
! pred(28,:)-  1 for day, 0 for night
! pred(29,:)-  thermal contrast: pts5-ptair5 (only over land)
! pred(30,:)-  total cloud cover 
! ------------------------------------------------------

ALLOCATE (ZP(KLEV), ZLP(KLEV), ZDP(KLEV-1))

PRED( 0,:) = 1.0_JPRB
PRED(13,:) = PSOLAR(:)
!pred(30,:) = ptcc5(:)

!Thickness predictor
!------------------------
ZPLEV(:)=(/300.0_JPRB,1000.0_JPRB/)*100.0_JPRB
ZLPLEV = LOG(ZPLEV)

DO IPF = 1, KLEN
  ZP (1:KLEV) = PPRES(IPF,1:KLEV)  ! [Pa]
  ZLP(1:KLEV) = LOG(PPRES(IPF,1:KLEV))

  ! Interpolate geopotential to required levels
  ! (also extrapolates linearly if requested level below the surface,
  ! e.g., for z1000)
  IF (.NOT. LTOY42) THEN
     DO J = 1, SIZE(ZPLEV)
        ILEV = KLEV
        DO I = KLEV-1, 1, -1
           IF (ZP(I) > ZPLEV(J)) THEN
              ILEV = I
           ELSE
              EXIT
           ENDIF
        ENDDO
        ZW1 = (ZLPLEV(J)-ZLP(ILEV-1))/(ZLP(ILEV)-ZLP(ILEV-1))
        ZW2 = 1.0_JPRB-ZW1
        ZZLEV(J) = ZW1*PZPP5(IPF,ILEV) + ZW2*PZPP5(IPF,ILEV-1)
     ENDDO
  ELSE
     ZZLEV(1:SIZE(ZPLEV)) = 0.0_JPRB
  ENDIF


  ZDP(1:KLEV-1) = ZP(2:KLEV) - ZP(1:KLEV-1)

  PRED(1,IPF) = (ZZLEV(1)-ZZLEV(2))/RG   ! 1000-300 hPa
ENDDO

!Land-Sea predictor
!------------------------
PRED(15,:) = 0.0_JPRB
DO IPF = 1, KLEN
  PRED(15,IPF)= MAX(PLS5(IPF),PCI5(IPF))
ENDDO

!Wind speed predictor for AER
!------------------------
DO IPF = 1, KLEN
  ZWS = SQRT(PUS5(IPF)*PUS5(IPF) + PVS5(IPF)*PVS5(IPF))
  ZLSMASK= 1.0_JPRB - MAX(PLS5(IPF),PCI5(IPF)) ! 1 over sea, 0 over land
  PRED(27,IPF)= ZWS * ZLSMASK ! surface wind over sea and 0 over land
ENDDO

!Night time predictor
!------------------------
DO IPF = 1, KLEN
  IF(PSOLAR(IPF)>= -90._JPRB .AND. PSOLAR(IPF) < 0._JPRB) THEN
    PRED(28,IPF) =  1.0_JPRB  ! 1 during night
  ELSEIF(PSOLAR(IPF)>=0._JPRB .AND. PSOLAR(IPF) <= 90._JPRB) THEN
    PRED(28,IPF) =  0.0_JPRB  ! 0 during day
  ENDIF
ENDDO

!Thermal contrast predictor (only over land)
!------------------------
DO IPF = 1, KLEN
    IF (PTS5(IPF)/=RMDI .AND. PTAIR5(IPF)/= RMDI) THEN
      PRED(29,IPF) = -(PTS5(IPF)-PTAIR5(IPF)) !changed sign for test
    ENDIF
ENDDO

! Normalize the predictors
! ------------------------
DO I = 1, JPMXNPRED
  DO IPF = 1, KLEN
    IF (PRED(I,IPF)/=RMDI) THEN
      IF (I==27) THEN
        !we want this predictor to be 0 over land/sea ice after normalization
        PRED(I,IPF) = ((PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I))*(1._JPRB-MAX(PLS5(IPF),PCI5(IPF)))
      ELSEIF (I==29 ) THEN
        !we want this predictor to be 0 over sea after normalization
        PRED(I,IPF) = ((PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I))*MAX(PLS5(IPF),PCI5(IPF))
      ELSE
        PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
      ENDIF
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------

!WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_to3',1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_TO3

SUBROUTINE PREDICTORS_AIREP (KLEN, PDPDT, KNPRED, PRED)
!----------------------------------------------------------------------
!   PREDICTORS_AIREP - AIREP bias predictors

!   Purpose. 
!   --------
!   Calculates AIREP bias predictors and accumulates statistics

!   Interface.
!   ----------

!   Input arguments: 
!      klen   = actual number of obs (profiles)
!      knpred = number of predictors required
!   Output arguments:
!      pred   = bias predictors 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KNPRED 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRED(0:KNPRED,KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDPDT(KLEN) 

! Etc.

INTEGER(KIND=JPIM) :: I, IPF, JRATE
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (predictors_airep)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_airep',0,ZHOOK_HANDLE)

IF (KNPRED>JPMXNPRED) CALL ABOR1(MYNAME//': Requesting unsupported predictors')

PRED( 0,:) = 1.0_JPRB
PRED(25,:) =  0.0_JPRB
PRED(26,:) =  0.0_JPRB
DO JRATE = 1 , KLEN
  IF(PDPDT(JRATE) < 0.0_JPRB) THEN
    PRED(25,JRATE) = -1.0_JPRB*PDPDT(JRATE)
  ELSEIF(PDPDT(JRATE) > 0.0_JPRB) THEN
    PRED(26,JRATE) =  1.0_JPRB*PDPDT(JRATE)
  ENDIF
ENDDO

! Normalize the predictors
! ------------------------
DO I = 1, JPMXNPRED
  DO IPF = 1, KLEN
    IF (PRED(I,IPF)/=RMDI) THEN 
      PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------

!WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_airep',1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_AIREP

!-----------------------------------------------------------------------

SUBROUTINE PREDICTORS_GBRAD (KDLEN, KLEN, &
                           & PREC_FG, PREC_OB, &
                           & KNPRED, PRED)
!-----------------------------------------------------------------------
!   PREDICTORS_GBRAD - Ground-based radar precipitation bias predictors

!   Purpose. 
!   --------
!   Calculates ground-based radar precipitation bias predictors and 
!   accumulates statistics

!   Interface.
!   ----------
!   Input arguments: 
!      kdlen   = maximum number of obs (profiles)
!      klen    = actual number of obs (profiles)
!      prec_fg = model first-guess precipitation (log-space)
!      prec_ob = observed precipitation (log-space)
!      knpred  = number of predictors required
!   Output arguments:
!      pred    = bias predictors 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Original    2004/03/19

!   Modifications.
!   --------------
!   P.Lopez : 27-09-2010 Version for ground-based radar precipitation assimilation.
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KNPRED 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PREC_FG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PREC_OB(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRED(0:KNPRED,KLEN) 

INTEGER(KIND=JPIM) :: I, IPF, J
REAL(KIND=JPRB)    :: ZPREC_MEAN, ZEXPO
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (predictors_gbrad)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_gbrad',0,ZHOOK_HANDLE)

IF (KNPRED>JPMXNPRED) CALL ABOR1(MYNAME//': Requesting unsupported predictors')

! ------------------------------------------------------
! predictor(19,:) = ln(rain rate + 1)    * zexpo
! predictor(20,:) = ln(rain rate + 1)**2 * zexpo
! predictor(21,:) = ln(rain rate + 1)**3 * zexpo
! predictor(22,:) = ln(rain rate + 1)    * (1 - zexpo)
! predictor(23,:) = ln(rain rate + 1)**2 * (1 - zexpo)
! predictor(24,:) = ln(rain rate + 1)**3 * (1 - zexpo)


DO IPF = 1, KLEN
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
ENDDO

! Normalize the predictors
! ------------------------
DO I = 1, JPMXNPRED
  DO IPF = 1, KLEN
    IF (PRED(I,IPF)/=RMDI) THEN 
      PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------

!WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('VarBC_pred:predictors_gbrad',1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_GBRAD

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

 IF (LHOOK) CALL DR_HOOK(MYNAME,0,ZHOOK_HANDLE)

END FUNCTION PWEIGHT

SUBROUTINE PREDICTORS_RSONDE (KLEN, PPRES, PSOLAR, KNPRED, PRED)
!---------------------------------------------------------------------------------------------
!   PREDICTORS_RSONDE - radiosonde bias predictors

!   Purpose.
!   --------
!   Calculates radiosonde (temperature) bias predictors and accumulates statistics

!   Interface.
!   ----------

!   Input arguments:
!      klen   = actual number of obs (profiles)
!      ppress = observed pressure level
!      psolar = solar elevation for each obs
!      knpred = number of predictors required
!   Output arguments:
!      pred   = bias predictors

!   Author.
!   -------
!   Marco Milan (Uni Vienna) and Hans Hersbach (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRES(KLEN)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PSOLAR(KLEN)
INTEGER(KIND=JPIM),INTENT(IN)  :: KNPRED
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRED(0:KNPRED,KLEN)

INTEGER(KIND=JPIM) :: IPF,I,I1,I2,I3,J
REAL(KIND=JPRB)    :: ZHOOK_HANDLE,ZP,ZPW,ZTH,ZDAWN

REAL(KIND=JPRB)    :: ZC(8) ! corners for constant        predictors
REAL(KIND=JPRB)    :: ZT(4) ! corners for solar-elevation predictors
REAL(KIND=JPRB)    :: ZN(4) ! corners for night-time      predictors

DATA ZC/-1._JPRB, 0._JPRB,  3000._JPRB,  6000._JPRB, 10000._JPRB, 20000._JPRB, 70000._JPRB, 85000._JPRB/
DATA ZT/-1._JPRB, 0._JPRB, 10000._JPRB, 20000._JPRB/

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (rsonde)'

IF (LHOOK) CALL DR_HOOK(MYNAME,0,ZHOOK_HANDLE)

IF (KNPRED>JPMXNPRED) CALL ABOR1(MYNAME//': Requesting unsupported predictors')

! Constants that shape the predictor functions
I1=5 ! window from 100 to 850 hPa
I2=3 ! window from 30  to 200 hPa
I3=1 ! window from top to  60 hPa

ZN(1:3)=LOG(1000._JPRB) ; ZN(4)=LOG(20000._JPRB) ! log(Pascal)

ZDAWN=-7.5_JPRB ! in degrees

DO IPF = 1, KLEN
  PRED( :,IPF) =RMDI
  ZP =PPRES(IPF)
  IF ( ZP==RMDI ) CYCLE

  PRED(30,IPF) = PWEIGHT(ZP,ZC(I1:I1+3))           ! window from 100 to 850 hPa
  PRED(31,IPF) = PWEIGHT(ZP,ZC(I2:I2+3))           ! window from 30  to 200 hPa
  PRED(32,IPF) = PWEIGHT(ZP,ZC(I3:I3+3))           ! window from top to  60 hPa

! Transform solar elevation to normalized quantity >0 day time, <0 night time
  ZTH=(PSOLAR(IPF)-ZDAWN)/(90._JPRB-ZDAWN)

  PRED(33:35,IPF) = 0._JPRB
  IF (ZTH>=0) THEN
     ZPW=PWEIGHT(ZP,ZT)                            ! window from top to 200 hPa
     PRED(33,IPF) = ZPW*ZTH
     PRED(34,IPF) = ZPW*ZTH*ZTH
  ELSE
     IF(ZP>0.)PRED(35,IPF) = PWEIGHT(LOG(ZP),ZN) ! window from 10  to 200 hPa
  ENDIF

ENDDO

! Normalize the predictors
! ------------------------
DO I = 1, JPMXNPRED
  DO IPF = 1, KLEN
    IF (PRED(I,IPF)/=RMDI) THEN
      PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------

!WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK(MYNAME,1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_RSONDE

!-----------------------------------------------------------------------

SUBROUTINE PREDICTORS_SFCOBS (KDLEN, KLEN, &
                            & KNPRED, PRED)
!-----------------------------------------------------------------------
!   PREDICTORS_SFCOBS - Surface observation predictors

!   Purpose. 
!   --------
!   Calculates surface observation bias predictors and accumulates statistics

!   Interface.
!   ----------

!   Input arguments: 
!      kdlen   = maximum number of obs (profiles)
!      klen    = actual number of obs (profiles)
!      knpred = number of predictors required

!   Output arguments:
!      pred   = bias predictors 

!   Author.
!   --------
!   Dick Dee (ECMWF)    Template         2004/03/19
!   Paul Poli (ECMWF)   Sfc.obs. version 2011/03/03

!   Modifications.
!   --------------

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KNPRED
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRED(0:KNPRED,KLEN) 

INTEGER(KIND=JPIM) :: I, IPF
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (predictors_sfcobs)'

IF (LHOOK) CALL DR_HOOK(MYNAME,0,ZHOOK_HANDLE)

IF (KNPRED>JPMXNPRED) CALL ABOR1(MYNAME//': Requesting unsupported predictors')

! ------------------------------------------------------
! pred( 0,:) -  1 (constant)

PRED( 0,:) = 1.0_JPRB

! Normalize the predictors
! ------------------------
DO I = 1, JPMXNPRED
  DO IPF = 1, KLEN
    IF (PRED(I,IPF)/=RMDI) THEN 
      PRED(I,IPF) = (PRED(I,IPF)-PPREDNORM(1,I))/PPREDNORM(2,I)
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------

!WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK(MYNAME,1,ZHOOK_HANDLE)

END SUBROUTINE PREDICTORS_SFCOBS

!-----------------------------------------------------------------------

SUBROUTINE VARBC_ACCUM_STATS ( PRED, KIX, KNPRED, KLEN, KBDLEN )

!  Accumulate bias predictor statistics

!   Input arguments: 
!      pred   = predictor values
!      kix    = VarBC obs group ID for each obs
!      knpred = number of predictors required
!      klen   = actual number of obs (profiles)
!      kbdlen = max number of body entries

INTEGER(KIND=JPIM),INTENT(IN) :: KNPRED 
INTEGER(KIND=JPIM),INTENT(IN) :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN) :: KBDLEN 
REAL(KIND=JPRB)   ,INTENT(IN) :: PRED(0:KNPRED,KLEN) 
INTEGER(KIND=JPIM),INTENT(IN) :: KIX(KLEN,KBDLEN)

INTEGER(KIND=JPIM) :: I, IPF, J, IX, IBD, INPRED, IP, JP
LOGICAL            :: LL_MASK_KIX(KLEN)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (varbc_accum_stats)'

IF (LHOOK) CALL DR_HOOK('VarBC_pred:varbc_accum_stats',0,ZHOOK_HANDLE)

IF (.NOT. LREPRO4DVAR) THEN

!$OMP ORDERED
  DO IX = 1, NOBGROUP
    ASSOCIATE(AQREDMEAN=>YVARBC(IX)%APREDMEAN,MQREDXCNT=>YVARBC(IX)%MPREDXCNT,&
   &          AQREDXCOV=>YVARBC(IX)%APREDXCOV,  NQREDCS=>YVARBC(IX)%NPREDCS)

    !-See if any pred data applies to this obgroup
     LL_MASK_KIX(:) = .FALSE.
     DO IBD=1, KBDLEN
       LL_MASK_KIX(:) = LL_MASK_KIX(:) .OR. (KIX(:,IBD) == IX)
     ENDDO
     IF( .NOT. ANY( LL_MASK_KIX ) ) CYCLE

     INPRED=YVARBC(IX)%NPARAM
     DO I = 1, INPRED
        IP=NQREDCS(I)
        AQREDMEAN(I) = AQREDMEAN(I) + &
         & SUM( PRED(IP,:), MASK = (PRED(IP,:)/=RMDI) .AND. LL_MASK_KIX)
 
        DO J = I, INPRED
          JP=NQREDCS(J)
          MQREDXCNT(I,J) = MQREDXCNT(I,J) + &
            & COUNT((PRED(IP,:)/=RMDI) .AND. (PRED(JP,:)/=RMDI) .AND. LL_MASK_KIX)
          AQREDXCOV(I,J) = AQREDXCOV(I,J) + SUM(PRED(IP,:)*PRED(JP,:), &
            &  MASK= (PRED(IP,:)/=RMDI) .AND. (PRED(JP,:)/=RMDI) .AND. LL_MASK_KIX)
        ENDDO
      ENDDO
 
    END ASSOCIATE
  ENDDO

!$OMP END ORDERED

ELSE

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

SUBROUTINE PRINT_STATS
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
INTEGER(KIND=JPIM)              :: IXS(JPMXNGROUP)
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
    DO IX=1,NOBGROUP
       I_NW = I_NW + YVARBC(IX)%NPARAM
       I_NW2= I_NW2+ YVARBC(IX)%NPARAM*(1+YVARBC(IX)%NPARAM)/2
    ENDDO

    ALLOCATE( IWORK_CNT(I_NW2) )
    ALLOCATE( ZWORK_COV(I_NW2), ZWORK_MEAN(I_NW) )

    ! Sum across processors
    ! ---------------------
    II = 0
    JJ = 0
    DO IX = 1,NOBGROUP
      ASSOCIATE(YD => YVARBC(IX))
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
    DO IX = 1,NOBGROUP
      ASSOCIATE(YD => YVARBC(IX))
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

    INOBS = SUM(MLNSET(1:NSETOT)) + NSETOT + 1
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
    
    DO IX = 1,NOBGROUP
      IMIXBUF_IDX = 0
      IAPREDBUF_IDX = 0
      I_KK = 0
      DO I = 1, INOBS
        ZPREDS(I_KK+1,0:JPMXNPRED) = 0.0_JPRB
        IF (IMIXBUF_IDX >= NMIXBUF_CNT) GOTO 100
        ICOUNT = MIXBUF(IMIXBUF_IDX+1)
        INPRED = MIXBUF(IMIXBUF_IDX+2)        
        IF (ICOUNT > JPMXNGROUP) &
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

      ASSOCIATE(YD => YVARBC(IX))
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
  DO IX = 1,NOBGROUP
   ASSOCIATE(YD => YVARBC(IX))
    DO I = 1, YD%NPARAM
      IF (YD%MPREDXCNT(I,I)>0) THEN
        YD%APREDMEAN(I) = YD%APREDMEAN(I)/YD%MPREDXCNT(I,I)
      ELSE
        YD%APREDMEAN(I) = RMDI
      ENDIF
    ENDDO
   END ASSOCIATE
  ENDDO

  DO IX = 1,NOBGROUP
   ASSOCIATE(YD => YVARBC(IX))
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

  DO IX = 1,NOBGROUP

    WRITE(NULOUT,*) 'ix', IX
    WRITE(NULOUT,'(4x,a,4x,a,4x,a,99(5x,a3))') 'nsample','mean','stdv', CLPRED

    IXCNT(:,:)=0
    ZXCOV(:,:)=0.0_JPRB
    ZMEAN(:  )=0.0_JPRB
    ASSOCIATE(YD => YVARBC(IX))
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

END SUBROUTINE PRINT_STATS

!-----------------------------------------------------------------------

END MODULE VARBC_PRED
