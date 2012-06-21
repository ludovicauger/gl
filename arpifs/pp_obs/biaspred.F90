SUBROUTINE biaspred (kset,kdlen, klen, ppres, ptpp5, pqpp5, &
                  &  pts5, pus5, pvs5, pnvang, klev, knpred, pred)
!-----------------------------------------------------------------------
!   BIASPRED - Calculate bias predictors
!
!   Purpose. 
!   --------
!   Calculates bias predictors and accumulates their statistics
!
!   Interface.
!   ----------
!   CALL biaspred (kdlen, klen, ppres, ptpp5, pqpp5, pts5, klev, knpred, pred)
!
!   Input arguments: 
!      kset     = Number (numero) of the obs set to be treated
!      kdlen    = maximum number of obs (profiles)
!      klen     = actual number of obs (profiles)
!      ppres    = pressure levels
!      ptpp5    = model temperatures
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
!
!   Implicit input:  
!      PPREDNORM - predictor scaling constants
!
!   Implicit output: 
!      MPREDXCNT - matrix with sample counts
!      APREDMEAN - predictor sums
!      APREDXCOV - predictor products
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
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
REAL(KIND=JPRB)   ,INTENT(IN)  :: ptpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pqpp5(kdlen,klev) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pts5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pus5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pvs5(kdlen) 
REAL(KIND=JPRB)   ,INTENT(IN)  :: pnvang(kdlen) 
REAL(KIND=JPRB)   ,INTENT(OUT) :: pred(0:knpred,klen) 

REAL(KIND=JPRB), ALLOCATABLE :: zq(:)   ! model specific humidity profile
REAL(KIND=JPRB), ALLOCATABLE :: ztv(:)  ! model virtual temperature profile
REAL(KIND=JPRB), ALLOCATABLE :: zp(:)   ! pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: zdp(:)  ! delta pressure
REAL(KIND=JPRB), ALLOCATABLE :: zdlp(:) ! delta log(pressure)

! Etc.

REAL(KIND=JPRB)    :: zts ! model skin temperature
REAL(KIND=JPRB)    :: zws ! model surface wind speed
REAL(KIND=JPRB)    :: zkth, zkpc
REAL(KIND=JPRB)    :: znvang ! satellite nadir viewing angle
INTEGER(KIND=JPIM) :: i, i1, i5, i10, i50, i200, i300, i1000, ipf, j
REAL(KIND=JPRB)    :: zhook_handle

#include "abor1.intfb.h"

!------------------------------------------------------------------------

! ***FOR NOW*** compute predictors exactly as in GETPRED
! ------------------------------------------------------

IF (lhook) CALL DR_HOOK('BIASPRED',0,zhook_handle)
IF (knpred>JPMXNPRED) CALL ABOR1('BIASPRED: Requesting unsupported predictors')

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

ALLOCATE (zq(klev), ztv(klev), zp(klev), zdp(klev-1), zdlp(klev-1))

zkth =  rd/rg   ! thickness conversion factor
zkpc = 1.0/rg   ! tcpw conversion factor

pred(:,:) = RMDI
pred(0,:) = 1.0_JPRB

DO ipf = 1, klen

  zp (1:klev) = ppres(ipf,1:klev)  ! [Pa]
  zq (1:klev) = pqpp5(ipf,1:klev)
  ztv(1:klev) = ptpp5(ipf,1:klev)/(1.0 - 0.6*zq(1:klev))
  zts = pts5(ipf)
  zws = SQRT(pus5(ipf)*pus5(ipf) + pvs5(ipf)*pvs5(ipf))
  znvang = pnvang(ipf)

  DO i = klev, 1, -1
    IF (zp(i)>   1e2) i1    = i    ! =  4
    IF (zp(i)>   5e2) i5    = i    ! =  7
    IF (zp(i)>  10e2) i10   = i    ! =  8
    IF (zp(i)>  50e2) i50   = i-1  ! = 13, for consistency with GETPRED
    IF (zp(i)> 200e2) i200  = i-1  ! = 21, for consistency with GETPRED
    IF (zp(i)> 300e2) i300  = i    ! = 25
    IF (zp(i)>1000e2) i1000 = i    ! = 42
  ENDDO

  zdp (1:klev-1) =     zp(2:klev) -    zp(1:klev-1)
  zdlp(1:klev-1) = log(zp(2:klev))-log(zp(1:klev-1))

  pred(1,ipf) = zkth*0.5*SUM((ztv(i300+1:i1000)+ztv(i300:i1000-1))*zdlp(i300:i1000-1))
  pred(2,ipf) = zkth*0.5*SUM((ztv(i50+1:i200)+ztv(i50:i200-1))*zdlp(i50:i200-1))
  pred(3,ipf) = zts
  pred(4,ipf) = zkpc*0.5*SUM((zq(2:klev)+zq(1:klev-1))*zdp(1:klev-1))
  pred(5,ipf) = zkth*0.5*SUM((ztv(i1+1:i10)+ztv(i1:i10-1))*zdlp(i1:i10-1))
  pred(6,ipf) = zkth*0.5*SUM((ztv(i5+1:i50)+ztv(i5:i50-1))*zdlp(i5:i50-1))
  pred(7,ipf) = zws
  IF (znvang == RMDI) CYCLE
  pred(8,ipf) = znvang
  pred(9,ipf) = znvang**2
  pred(10,ipf)= znvang**3
  pred(11,ipf)= znvang**4

ENDDO

DEALLOCATE(zq, ztv, zp, zdp, zdlp)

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
!
! For bit reproducible sum we do sum's in 64-bit integer. The reals have
! been scaled by 10**6 before summing.
!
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
