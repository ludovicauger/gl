SUBROUTINE biaspred (kset,kdlen, klen, ppres, pzpp5, pqpp5, &
                  &  pts5, pus5, pvs5, pnvang, klev, knpred, pred)
!-----------------------------------------------------------------------
!   BIASPRED - Calculate bias predictors

!   Purpose. 
!   --------
!   Calculates bias predictors and accumulates their statistics

!   Interface.
!   ----------
!   CALL biaspred (kdlen, klen, ppres, pzpp5, pqpp5, pts5, klev, knpred, pred)

!   Input arguments: 
!      kset     = Number (numero) of the obs set to be treated
!      kdlen    = maximum number of obs (profiles)
!      klen     = actual number of obs (profiles)
!      ppres    = pressure levels
!      pzpp5    = model geopotential
!      pqpp5    = model humidities
!      pts5     = model surface temperatures
!      pus5     = model surface u-wind
!      pvs5     = model surface v-wind
!      pnvang   = satellite nadir viewing angle
!      klev     = number of pressure levels
!      knpred   = number of predictors required
!              
!   Output arguments:
!      pred     = bias predictors 

!   Implicit input:  
!      PPREDNORM - predictor scaling constants

!   Implicit output: 
!      MPREDXCNT - matrix with sample counts
!      APREDMEAN - predictor sums
!      APREDXCOV - predictor products

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup & OpenMP bit-reprod fix.
!        T.Auligne : 09-12-05 Added Nadir viewing angle (and powers) 
!                               for scan component of the bias
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : lhook, dr_hook
USE yomcst  , ONLY : rg, rd
USE yomct0  , ONLY : nconf
USE YOMANCS , ONLY : RMDI
USE yomvarbc, ONLY : JPMXNPRED, PPREDNORM, MPREDXCNT_COMP, &
                   & APREDMEAN_COMP, APREDXCOV_COMP, &
                   & IPREDMEAN_COMP, IPREDXCOV_COMP
USE YOMVAR, ONLY : LREPRO4DVAR
                   
IMPLICIT NONE

! Arguments

INTEGER(KIND=JPIM),INTENT(IN)  :: kset
INTEGER(KIND=JPIM),INTENT(IN)  :: kdlen 
INTEGER(KIND=JPIM),INTENT(IN)  :: klen 
INTEGER(KIND=JPIM),INTENT(IN)  :: klev 
INTEGER(KIND=JPIM),INTENT(IN)  :: knpred 
REAL(KIND=JPRB)   ,INTENT(IN)  :: ppres(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pzpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pqpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pts5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pus5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pvs5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pnvang(kdlen) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pred(0:knpred,klen) 

REAL(KIND=JPRB), ALLOCATABLE :: zq(:)   ! model specific humidity profile
REAL(KIND=JPRB), ALLOCATABLE :: zp(:)   ! pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: zlp(:)   ! log pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: zdp(:)  ! delta pressure

! Required pressure levels
REAL(KIND=JPRB), PARAMETER   :: zplev(7)=(/1.0_JPRB,   5.0_JPRB,   10.0_JPRB,&
 &                  50.0_JPRB,200.0_JPRB,300.0_JPRB,1000.0_JPRB/)*100.0_JPRB

! Etc.

REAL(KIND=JPRB)    :: zts ! model skin temperature
REAL(KIND=JPRB)    :: zws ! model surface wind speed
REAL(KIND=JPRB)    :: zkth, zkpc
REAL(KIND=JPRB)    :: znvang ! satellite nadir viewing angle
REAL(KIND=JPRB)    :: zw1, zw2
REAL(KIND=JPRB)    :: zzlev(SIZE(zplev))
REAL(KIND=JPRB)    :: zlplev(SIZE(zplev))

INTEGER(KIND=JPIM) :: ilev
INTEGER(KIND=JPIM) :: i, ipf, j
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"

!------------------------------------------------------------------------

! ***FOR NOW*** compute predictors exactly as in GETPRED
! ------------------------------------------------------

IF (lhook) CALL DR_HOOK('BIASPRED',0,zhook_handle)
IF (knpred>JPMXNPRED) CALL ABOR1('BIASPRED: Requesting unsupported predictors')

zlplev = LOG(zplev)

! pred(0,:) -  1 (constant)
! pred(1,:) -  1000-300 thickness
! pred(2,:) -  200-50 thickness
! pred(3,:) -  T_skin
! pred(4,:) -  total column precipitable water
! pred(5,:) -  Stratosphere 1
! pred(6,:) -  Stratosphere 2
! pred(7,:) -  surface wind speed
! pred(8,:) -  satellite nadir viewing angle
! pred(9,:) -  satellite nadir viewing angle **2
! pred(10,:)-  satellite nadir viewing angle **3
! pred(11,:)-  satellite nadir viewing angle **4

ALLOCATE (zq(klev), zp(klev), zlp(klev), zdp(klev-1))

zkth =  rd/rg   ! thickness conversion factor
zkpc = 1.0/rg   ! tcpw conversion factor

pred(:,:) = RMDI
pred(0,:) = 1.0_JPRB

DO ipf = 1, klen

  zp (1:klev) = ppres(ipf,1:klev)  ! [Pa]
  zlp (1:klev) = log(ppres(ipf,1:klev))  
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
      IF(zp(i) > zplev(j))THEN
        ilev = i
      ELSE
        EXIT
      ENDIF
    ENDDO
    zw1 = (zlplev(j)-zlp(ilev-1))/(zlp(ilev)-zlp(ilev-1))
    zw2 = 1.0_JPRB-zw1
    zzlev(j) = zw1*pzpp5(ipf,ilev) + zw2*pzpp5(ipf,ilev-1)
  ENDDO

  zdp (1:klev-1) =     zp(2:klev) -    zp(1:klev-1)

  pred(1,ipf) = (zzlev(6)-zzlev(7))/rg   ! 1000-300 hPa
  pred(2,ipf) = (zzlev(4)-zzlev(5))/rg   ! 200-50 hPa
  pred(3,ipf) = zts
  pred(4,ipf) = zkpc*0.5*SUM((zq(2:klev)+zq(1:klev-1))*zdp(1:klev-1))
! "Total column equivalent total water vapour"
! This approximates what was done when predictors were calculated
! on RTTOV levels, ie hold q constant below the surface.
  IF(zp(klev) < 101325.0_JPRB) THEN
    pred(4,ipf) = pred(4,ipf) + zkpc*zq(klev)*(101325.0_JPRB - zp(klev))
  ENDIF
  pred(5,ipf) = (zzlev(1)-zzlev(3))/rg   ! 1-10 hPa
  pred(6,ipf) = (zzlev(2)-zzlev(4))/rg   ! 5-50 hPa
  pred(7,ipf) = zws
  IF (znvang == RMDI) CYCLE
  pred(8,ipf) = znvang
  pred(9,ipf) = znvang**2
  pred(10,ipf)= znvang**3
  pred(11,ipf)= znvang**4

ENDDO

DEALLOCATE(zq, zp, zlp, zdp)

! Normalize the predictors
! ------------------------
DO i = 1, JPMXNPRED
!  WHERE (pred(i,:)/=RMDI) &
!  & pred(i,:) = (pred(i,:)-PPREDNORM(1,i))/PPREDNORM(2,i)
  DO ipf=1,klen
    if (pred(i,ipf)/=RMDI) then
      pred(i,ipf) = (pred(i,ipf)-PPREDNORM(1,i))/PPREDNORM(2,i)
    end if
  ENDDO
ENDDO

! Trajectory run: accumulate statistics (to be finalized in statpred)
! -------------------------------------------------------------------
IF (iabs(nconf/100)==0) THEN
  DO i = 0, knpred
    IF(.NOT.LREPRO4DVAR)THEN
      APREDMEAN_COMP(i,kset)=APREDMEAN_COMP(i,kset)+ &
                         & SUM(pred(i,:),MASK=pred(i,:)/=RMDI)
    ELSE

! For bit reproducible sum we do sum's in 64-bit integer. The reals have
! been scaled by 10**6 before summing.

      DO ipf=1,klen
        IF(pred(i,ipf)/=RMDI)IPREDMEAN_COMP(i,kset)=IPREDMEAN_COMP(i,kset)+ &
                         & INT(1000000.0_JPRB*pred(i,ipf))
      ENDDO
    ENDIF
    DO j = i, knpred
      MPREDXCNT_COMP(i,j,kset)=MPREDXCNT_COMP(i,j,kset)+ &
       & COUNT((pred(i,:)/=RMDI).AND.(pred(j,:)/=RMDI))
      IF(.NOT.LREPRO4DVAR)THEN
        APREDXCOV_COMP(i,j,kset) = APREDXCOV_COMP(i,j,kset) + &
         & SUM(pred(i,:)*pred(j,:),MASK=(pred(i,:)/=RMDI).AND.(pred(j,:)/=RMDI))
      ELSE
        DO ipf=1,klen
          IF(pred(i,ipf)/=RMDI .AND. pred(j,ipf)/=RMDI) &
           & IPREDXCOV_COMP(i,j,kset) = IPREDXCOV_COMP(i,j,kset) + &
           & INT(1000000.0_JPRB*pred(i,ipf)*pred(j,ipf))
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDIF

WHERE (pred(:,:)==RMDI) pred = 0.0_JPRB
IF (lhook) CALL DR_HOOK('BIASPRED',1,zhook_handle)

END SUBROUTINE biaspred
