MODULE varbc_pred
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
!------------------------------------------------------------------------

USE parkind1  , ONLY : JPIM, JPRB, JPIB
USE yomhook   , ONLY : LHOOK, DR_HOOK
USE yomct0    , ONLY : NCONF
USE yomancs   , ONLY : RMDI, RDEGREES 
USE yomcst    , ONLY : RG, RPI
USE yomvar    , ONLY : LREPRO4DVAR
USE yomlun    , ONLY : NULOUT
USE mpl_module, ONLY : MPL_ALLREDUCE

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC varbc_pred_rad, varbc_pred_to3, varbc_pred_stats
PUBLIC jpmxnpred, npredcs_rad, npredcs_to3
PUBLIC mpredxcnt,      apredmean,      apredxcov
PUBLIC mpredxcnt_comp, apredmean_comp, apredxcov_comp
PUBLIC ipredmean_comp, ipredxcov_comp

INTERFACE varbc_pred_rad
  MODULE PROCEDURE predictors_rad
END INTERFACE varbc_pred_rad

INTERFACE varbc_pred_to3
  MODULE PROCEDURE predictors_to3
END INTERFACE varbc_pred_to3

INTERFACE varbc_pred_stats
  MODULE PROCEDURE print_stats
END INTERFACE varbc_pred_stats


CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_pred'

! Predictor information:
! ---------------------
!   jpmxnpred     predictors are indexed from 0 to jpmxnpred
!   cpreddesc     predictor descriptions (for printing)
!   pprednorm     predictor normalization: global mean, stdv

INTEGER(KIND=JPIM), PARAMETER :: jpmxnpred = 18
CHARACTER(LEN=21),  PARAMETER :: cpreddesc(0:jpmxnpred) = &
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
                               &    'view angle **3 (land)' /)
REAL(KIND=JPRB),    PARAMETER :: pprednorm(2,0:jpmxnpred) = &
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
                               &     9300.0_JPRB,   46700.0_JPRB /),&
                               & (/ 2, jpmxnpred+1 /) )

! Lists of available predictors by data type
! ------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: npredcs_rad(18) = (/0,1,2,3,4,5,6,7,8,9,10,11,12,   14,15,16,17,18/)
INTEGER(KIND=JPIM), PARAMETER :: npredcs_to3( 2) = (/0,                           13               /)

! Arrays for computing predictor statistics
! -----------------------------------------
INTEGER(KIND=JPIM) :: mpredxcnt(0:jpmxnpred,0:jpmxnpred)
REAL(KIND=JPRB)    :: apredmean(0:jpmxnpred)
REAL(KIND=JPRB)    :: apredxcov(0:jpmxnpred,0:jpmxnpred)

! Arrays for parallel summation
! -----------------------------
INTEGER(KIND=JPIM), ALLOCATABLE :: mpredxcnt_comp(:,:,:)   ! mpredxcnt partial sum
REAL(KIND=JPRB),    ALLOCATABLE :: apredmean_comp(:,:)     ! apredmean partial sum
REAL(KIND=JPRB),    ALLOCATABLE :: apredxcov_comp(:,:,:)   ! apredxcov ""    ""
INTEGER(KIND=JPIB), ALLOCATABLE :: ipredmean_comp(:,:)     ! apredmean partial sum
INTEGER(KIND=JPIB), ALLOCATABLE :: ipredxcov_comp(:,:,:)   ! apredxcov ""    ""

!-----------------------------------------------------------------------

#include "abor1.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE predictors_rad (kset, kdlen, klen, ppres,  pzpp5, pqpp5, pls5, pci5, &
                         & pts5, pus5,  pvs5, pnvang, psolzeang, &
                         & psolhour, klev,  knpred, pred)
!-----------------------------------------------------------------------
!   PREDICTORS_RAD - Radiance bias predictors

!   Purpose. 
!   --------
!   Calculates radiance bias predictors and accumulates statistics

!   Interface.
!   ----------
!   CALL predictors_rad (kset, kdlen, klen, ppres,  pzpp5, pqpp5, pls5, pci5, &
!                      & pts5, pus5,  pvs5, pnvang, psolzeang, &
!                      & psolhour, klev,  knpred, pred)

!   Input arguments: 
!      kset   = Number of the obs set to be treated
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
!              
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

INTEGER(KIND=JPIM),INTENT(IN)  :: kset
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
INTEGER(KIND=JPIM),INTENT(IN)  :: klev 
INTEGER(KIND=JPIM),INTENT(IN)  :: knpred 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppres(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pzpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pqpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pls5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pci5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pts5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pus5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pvs5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pnvang(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: psolzeang(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: psolhour(kdlen) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pred(0:knpred,klen) 

REAL(KIND=JPRB), ALLOCATABLE :: zq(:)   ! model specific humidity profile
REAL(KIND=JPRB), ALLOCATABLE :: zp(:)   ! pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: zlp(:)  ! log pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: zdp(:)  ! delta pressure

! Required pressure levels
REAL(KIND=JPRB), PARAMETER   :: zplev(7)=(/2.0_JPRB,   5.0_JPRB,   10.0_JPRB,&
 &                  50.0_JPRB,200.0_JPRB,300.0_JPRB,1000.0_JPRB/)*100.0_JPRB

! Etc.

REAL(KIND=JPRB)    :: zts ! model skin temperature
REAL(KIND=JPRB)    :: zws ! model surface wind speed
REAL(KIND=JPRB)    :: znvang ! satellite nadir viewing angle
REAL(KIND=JPRB)    :: zw1, zw2
REAL(KIND=JPRB)    :: zzlev(SIZE(zplev))
REAL(KIND=JPRB)    :: zlplev(SIZE(zplev))

INTEGER(KIND=JPIM) :: ilev
INTEGER(KIND=JPIM) :: i, ipf, j
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (predictors_rad)'

IF (lhook) CALL DR_HOOK(myname,0,zhook_handle)

IF (knpred>jpmxnpred) CALL ABOR1(myname//': Requesting unsupported predictors')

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

ALLOCATE (zq(klev), zp(klev), zlp(klev), zdp(klev-1))

pred(:,:) = RMDI
pred(0,:) = 1.0_JPRB
zlplev = LOG(zplev)

DO ipf = 1, klen

  zp (1:klev) = ppres(ipf,1:klev)  ! [Pa]
  zlp(1:klev) = log(ppres(ipf,1:klev))
  zq (1:klev) = pqpp5(ipf,1:klev)
  zts = pts5(ipf)
  zws = SQRT(pus5(ipf)*pus5(ipf) + pvs5(ipf)*pvs5(ipf))
  znvang = pnvang(ipf)

  ! Interpolate geopotential to required levels
  ! (also extrapolates linearly if requested level below the surface,
  ! e.g., for z1000)
  DO j = 1, SIZE(zplev)
    ilev = klev
    DO i = klev-1, 1, -1
      IF (zp(i) > zplev(j)) THEN
        ilev = i
      ELSE
        EXIT
      ENDIF
    ENDDO
    zw1 = (zlplev(j)-zlp(ilev-1))/(zlp(ilev)-zlp(ilev-1))
    zw2 = 1.0_JPRB-zw1
    zzlev(j) = zw1*pzpp5(ipf,ilev) + zw2*pzpp5(ipf,ilev-1)
  ENDDO

  zdp(1:klev-1) = zp(2:klev) - zp(1:klev-1)

  pred(1,ipf) = (zzlev(6)-zzlev(7))/RG   ! 1000-300 hPa
  pred(2,ipf) = (zzlev(4)-zzlev(5))/RG   ! 200-50 hPa
  pred(3,ipf) = zts
  pred(4,ipf) = 0.5*SUM((zq(2:klev)+zq(1:klev-1))*zdp(1:klev-1))/RG
! "Total column equivalent total water vapour"
! This approximates what was done when predictors were calculated
! on RTTOV levels, ie hold q constant below the surface.
  IF (zp(klev) < 101325.0_JPRB) THEN
    pred(4,ipf) = pred(4,ipf) + zq(klev)*(101325.0_JPRB - zp(klev))/RG
  ENDIF
  pred(5,ipf) = (zzlev(1)-zzlev(3))/RG   ! 2-10 hPa
  pred(6,ipf) = (zzlev(2)-zzlev(4))/RG   ! 5-50 hPa
  pred(7,ipf) = zws
  IF (znvang /= RMDI)THEN
    pred(8,ipf) = znvang
    pred(9,ipf) = znvang**2
    pred(10,ipf)= znvang**3
    pred(11,ipf)= znvang**4
    pred(15,ipf)= MAX(pls5(ipf),pci5(ipf))
    pred(16,ipf)= MAX(pls5(ipf),pci5(ipf)) * znvang
    pred(17,ipf)= MAX(pls5(ipf),pci5(ipf)) * znvang**2
    pred(18,ipf)= MAX(pls5(ipf),pci5(ipf)) * znvang**3
  ENDIF
  IF (psolzeang(ipf) /= RMDI)THEN
    IF(psolzeang(ipf) < 90._JPRB .AND. psolzeang(ipf) > -90._JPRB)THEN
      pred(12,ipf) = COS(psolzeang(ipf) / RDEGREES)
    ELSE
      pred(12,ipf) = 0.0_JPRB
    ENDIF
  ENDIF

  ! Approximate functional form of the TMI bias dependence on solar hour
  ! See Geer(2008), Satellite Section internal memo R43.8/AG/08108  
  pred(14,ipf) = cos( RPI * (psolhour(ipf)/12.0_JPRB + 0.6_JPRB) ) &
   &           - 0.5_JPRB * exp( -1.0_JPRB * ((psolhour(ipf) - 17)/2.0_JPRB) ** 2 )   

ENDDO

DEALLOCATE(zq, zp, zlp, zdp)

! Normalize the predictors
! ------------------------
DO i = 1, jpmxnpred
  DO ipf = 1, klen
    IF (pred(i,ipf)/=RMDI) THEN 
      IF (i>=16 .AND. i<=18) THEN
        !we want these predictors to be 0 over sea after normalization
        pred(i,ipf) = ((pred(i,ipf)-PPREDNORM(1,i))/PPREDNORM(2,i))*MAX(pls5(ipf),pci5(ipf))
      ELSE
      pred(i,ipf) = (pred(i,ipf)-PPREDNORM(1,i))/PPREDNORM(2,i)
    ENDIF
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------
IF (iabs(NCONF/100)==0) CALL accum_stats ( kset, pred, knpred, klen  )

WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (lhook) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE predictors_rad
!-----------------------------------------------------------------------

SUBROUTINE predictors_to3 (kset, klen, psolar, knpred, pred)
!-----------------------------------------------------------------------
!   PREDICTORS_TO3 - Ozone bias predictors

!   Purpose. 
!   --------
!   Calculates ozone bias predictors and accumulates statistics

!   Interface.
!   ----------
!   CALL predictors_to3 (kset, klen, psolar, knpred, pred)

!   Input arguments: 
!      kset   = Number of the obs set to be treated
!      klen   = actual number of obs (profiles)
!      psolar = solar elevation for each obs
!      knpred = number of predictors required
!              
!   Output arguments:
!      pred   = bias predictors 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)  :: kset
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
REAL(KIND=JPRB)   ,INTENT(IN)  :: psolar(klen) 
INTEGER(KIND=JPIM),INTENT(IN)  :: knpred 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pred(0:knpred,klen) 

! Etc.

INTEGER(KIND=JPIM) :: i, ipf, j
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (predictors_to3)'

IF (lhook) CALL DR_HOOK(myname,0,zhook_handle)

IF (knpred>jpmxnpred) CALL ABOR1(myname//': Requesting unsupported predictors')

! pred( 0,:) -  1 (constant)
! pred(13,:) -  solar elevation

pred( :,:) = RMDI
pred( 0,:) = 1.0_JPRB
pred(13,:) = psolar(:)

! Normalize the predictors
! ------------------------
DO i = 1, jpmxnpred
  DO ipf = 1, klen
    IF (pred(i,ipf)/=RMDI) THEN 
      pred(i,ipf) = (pred(i,ipf)-PPREDNORM(1,i))/PPREDNORM(2,i)
    ENDIF
  ENDDO
ENDDO

! Trajectory run: accumulate statistics
! -------------------------------------
IF (iabs(NCONF/100)==0) CALL accum_stats ( kset, pred, knpred, klen )

WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB

IF (lhook) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE predictors_to3
!-----------------------------------------------------------------------

SUBROUTINE accum_stats ( kset, pred, knpred, klen )

!  Accumulate bias predictor statistics

INTEGER(KIND=JPIM),INTENT(IN) :: kset
REAL(KIND=JPRB)   ,INTENT(IN) :: pred(0:knpred,klen) 
INTEGER(KIND=JPIM),INTENT(IN) :: knpred 
INTEGER(KIND=JPIM),INTENT(IN) :: klen 

INTEGER(KIND=JPIM) :: i, ipf, j
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (accum_stats)'

IF (lhook) CALL DR_HOOK(myname,0,zhook_handle)
 
DO i = 0, knpred
  IF (.NOT. LREPRO4DVAR) THEN
    apredmean_comp(i,kset) = apredmean_comp(i,kset)+ &
                       & SUM(pred(i,:),MASK=pred(i,:)/=RMDI)
  ELSE

! For bit reproducible sum we do sum's in 64-bit integer. The reals have
! been scaled by 10**6 before summing.

    DO ipf = 1, klen
      IF (pred(i,ipf)/=RMDI) ipredmean_comp(i,kset) = ipredmean_comp(i,kset) + &
                       & INT(1000000.0_JPRB*pred(i,ipf))
    ENDDO
  ENDIF
  DO j = i, knpred
    mpredxcnt_comp(i,j,kset) = mpredxcnt_comp(i,j,kset) + &
     & COUNT((pred(i,:)/=RMDI).AND.(pred(j,:)/=RMDI))
    IF (.NOT. LREPRO4DVAR) THEN
      apredxcov_comp(i,j,kset) = apredxcov_comp(i,j,kset) + &
       & SUM(pred(i,:)*pred(j,:),MASK=(pred(i,:)/=RMDI).AND.(pred(j,:)/=RMDI))
    ELSE
      DO ipf = 1, klen
        IF (pred(i,ipf)/=RMDI .AND. pred(j,ipf)/=RMDI) &
         & ipredxcov_comp(i,j,kset) = ipredxcov_comp(i,j,kset) + &
         & INT(1000000.0_JPRB*pred(i,ipf)*pred(j,ipf))
      ENDDO
    ENDIF
  ENDDO
ENDDO

IF (lhook) CALL DR_HOOK(myname,1,zhook_handle)

END SUBROUTINE accum_stats
!-----------------------------------------------------------------------

SUBROUTINE print_stats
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
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: nw = (jpmxnpred+1)*(jpmxnpred+1)
REAL(KIND=JPRB)               :: zcorr, zwork(nw)
INTEGER(KIND=JPIM)            :: i, j, ii, iwork(nw)
CHARACTER(LEN=3)              :: clpred(0:jpmxnpred)
CHARACTER(LEN=8)              :: clcorr(0:jpmxnpred)
REAL(KIND=JPRB)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (print_stats)'

IF (lhook) CALL DR_HOOK(myname,0,zhook_handle)

WRITE(nulout,'(/,a)') myname//': Gather and print predictor statistics'

! Sum across processors
! ---------------------
ii = 0
zwork=0.0_JPRB
DO i = 0, jpmxnpred
  DO j = i, jpmxnpred
    ii = ii + 1
    iwork(ii) = mpredxcnt(i,j)
    zwork(ii) = apredxcov(i,j)
 ENDDO
ENDDO
CALL mpl_allreduce(   iwork,'sum',ldreprod=.false.,CDSTRING=myname)
IF(.NOT.LREPRO4DVAR)THEN
  CALL mpl_allreduce(apredmean,'sum',ldreprod=.true.,CDSTRING=myname)
  CALL mpl_allreduce(   zwork,'sum',ldreprod=.true.,CDSTRING=myname)
ENDIF
ii = 0
DO i = 0, jpmxnpred
  DO j = i, jpmxnpred
    ii = ii + 1
    mpredxcnt(i,j) = iwork(ii)
    apredxcov(i,j) = zwork(ii)
  ENDDO
ENDDO

! Compute predictor means
! ----------------------- 
DO i = 0, jpmxnpred
  IF (mpredxcnt(i,i)>0) THEN
    apredmean(i) = apredmean(i)/mpredxcnt(i,i)
  ELSE
    apredmean(i) = rmdi
  ENDIF
ENDDO

! Compute predictor covariances
! -----------------------------
DO i = 0, jpmxnpred
  DO j = i, jpmxnpred
    IF (mpredxcnt(i,j)>0) THEN
      apredxcov(i,j) = apredxcov(i,j)/mpredxcnt(i,j) - apredmean(i)*apredmean(j)
    ELSE
      apredxcov(i,j) = rmdi
    ENDIF
    apredxcov(j,i) = apredxcov(i,j)
  ENDDO
  apredxcov(i,i) = max(0.0_JPRB,apredxcov(i,i))
ENDDO

! Print predictor descriptions and statistics
! ------------------------------------------- 
WRITE(nulout,'(/,a,/)') 'Predictor definitions:'
DO i = 0, jpmxnpred
  IF (i<10) THEN
    WRITE(clpred(i),'(a1,i1,1x)') 'p', i
  ELSE
    WRITE(clpred(i),'(a1,i2)') 'p', i
  ENDIF
  IF (i==0) THEN
     WRITE(nulout,'(3a)') clpred(0), ': ', cpreddesc(0)
  ELSE
    IF (SIZE(pprednorm,1)==1) &
     & WRITE(nulout,'(4a,f8.1)') &
     & clpred(i), ': ', cpreddesc(i), ' divided by ', pprednorm(1,i)
    IF (SIZE(pprednorm,1)==2) &
     & WRITE(nulout,'(4a,f10.1,a,f10.1)') &
     & clpred(i), ': ', cpreddesc(i), ' minus ', pprednorm(1,i), &
     &                               ' divided by ', pprednorm(2,i)
  ENDIF
ENDDO

WRITE(nulout,'(/,a,/)') 'Cross-correlations:'    
WRITE(nulout,'(4x,a,4x,a,4x,a,99(5x,a3))') 'nsample','mean','stdv', clpred

DO i = 0, jpmxnpred
  IF (i<10) THEN
    WRITE(clpred(i),'(a1,i1,1x)') 'p', i
  ELSE
    WRITE(clpred(i),'(a1,i2)') 'p', i
  ENDIF
  IF (mpredxcnt(i,i)>0) THEN
    clcorr(0:jpmxnpred) = '       '
    DO j = 0, jpmxnpred
      IF (mpredxcnt(i,j)>0 .AND. apredxcov(i,i)*apredxcov(j,j)>0) THEN
        zcorr = apredxcov(i,j)/sqrt(apredxcov(i,i)*apredxcov(j,j))
        WRITE(clcorr(j),'(f8.3)') zcorr
      ENDIF
    ENDDO
    WRITE(nulout,'(a,i8,2f8.3,99a8)') &
     & clpred(i),mpredxcnt(i,i),apredmean(i),sqrt(apredxcov(i,i)),clcorr  
  ELSE
    WRITE(nulout,'(a,i8)') clpred(i),mpredxcnt(i,i)
  ENDIF 
ENDDO
WRITE(nulout,'(/)')

IF (lhook) CALL dr_hook(myname,1,zhook_handle)

END SUBROUTINE print_stats
!-----------------------------------------------------------------------

END MODULE varbc_pred
