SUBROUTINE DIAGRAD &
 &( KIDIA, KFDIA , KLON  , KLEV &
 &, PAP  , PAPH  , PCLFR , PQIWP, PQLWP, PQ  , PT &
 &, PLSM , PNBAS , PNTOP &
 &, PRADI, PCFUDG &
 &)
 
!**** *DIAGRAD* -DIAGNOSTICS OF INPUTS TO RADIATION SCHEME
!
!     AUTHORS.
!     --------
!        J.-J. MORCRETTE         *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-09-21

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RTT      ,RPI
USE YOERAD   , ONLY : LINHOM   ,NRADIP   ,NRADLP
USE YOERDI   , ONLY : REPCLC
USE YOERDU   , ONLY : REPSC
USE YOETHF   , ONLY : RTICE

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------
REAL_B :: PAP(KLON,KLEV)  , PT (KLON,KLEV)  , PAPH(KLON,KLEV+1)
REAL_B :: PCLFR(KLON,KLEV)
REAL_B :: PQ (KLON,KLEV)  , PQIWP(KLON,KLEV), PQLWP(KLON,KLEV)
REAL_B :: PLSM(KLON)      , PNBAS(KLON)     , PNTOP(KLON)

REAL_B :: PRADI(KLON,KLEV), PCFUDG(KLON,KLEV)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

INTEGER_M :: IBAS(KLON)     , ITOP(KLON)

REAL_B ::&
 & ZCFUDG(KLON), ZCLFR(KLON,KLEV), ZDESR(KLON), &
 & ZFIWP(KLON) , ZFLWP(KLON)     , ZIWC(KLON)  , &
 & ZLWC(KLON)  , ZRADIP(KLON)    , ZRADLP(KLON)
 
!     LOCAL INTEGER SCALARS
INTEGER_M :: JL,  JK

!     LOCAL LOGICAL SCALARS

!     LOCAL REAL SCALARS
REAL_B :: ZIWGKG, ZLWGKG, ZMTCONV, ZMTFUDG, ZTEMPC, ZPAVE
REAL_B :: ZALND, ZASEA, ZD, ZDEN, ZDP, ZNTOT, ZNUM, ZTCELS
REAL_B :: ZAIWC, ZBIWC, ZFSR

!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------

 
IF (LINHOM) THEN
  ZMTFUDG=0.7_JPRB
  ZMTCONV=0.4_JPRB
ELSE
  ZMTFUDG=0.7_JPRB
  ZMTCONV=0.7_JPRB
ENDIF

DO JL=KIDIA,KFDIA    
  IBAS(JL) = INT ( 0.01_JPRB + PNBAS(JL) )
  ITOP(JL) = INT ( 0.01_JPRB + PNTOP(JL) )
ENDDO  

DO JK = 1 , KLEV
  DO JL = KIDIA,KFDIA
  
    ZCLFR(JL,JK)=MAX(REPSC,MIN(PCLFR(JL,JK),_ONE_-REPSC))

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
    ZLWGKG=MAX(PQLWP(JL,JK)*1000._JPRB,_ZERO_)
    ZIWGKG=MAX(PQIWP(JL,JK)*1000._JPRB,_ZERO_)
    IF (PCLFR(JL,JK) > (_TWO_*REPCLC)) THEN
      ZLWGKG=ZLWGKG/PCLFR(JL,JK)
      ZIWGKG=ZIWGKG/PCLFR(JL,JK)
    ELSE
      ZLWGKG=_ZERO_
      ZIWGKG=_ZERO_
    ENDIF
    
    IF (IBAS(JL) /= 1.AND. ITOP(JL) /= 1 ) THEN
      ZCFUDG(JL)=ZMTCONV
    ELSE
      ZCFUDG(JL)=ZMTFUDG
    ENDIF
    ZDP=PAPH(JL,JK+1)-PAPH(JL,JK)
    ZPAVE=(PAPH(JL,JK+1)+PAPH(JL,JK))*0.5
    
    ZFLWP(JL)= ZCFUDG(JL)*ZLWGKG*ZDP /RG
    ZFIWP(JL)= ZCFUDG(JL)*ZIWGKG*ZDP /RG
    ZLWC(JL)=ZLWGKG*ZPAVE/(RD*PT(JL,JK))
    ZIWC(JL)=ZIWGKG*ZPAVE/(RD*PT(JL,JK))
    
    IF (NRADLP.EQ.0) THEN
!-- very old parametrization as f(pressure) ERA-15
      ZRADLP(JL)=10._JPRB + (100000._JPRB-PAP(JL,JK))*3.5_JPRB

    ELSE IF (NRADLP.EQ.1) THEN
! old simple distinction between land (10) and ocean (13)
      IF (PLSM(JL) < _HALF_) THEN
        ZRADLP(JL)=13._JPRB
      ELSE
        ZRADLP(JL)=10._JPRB
      ENDIF
      
    ELSE IF (NRADLP.EQ.2) THEN
!--  based on Martin et al., 1994, JAS
      IF (PLSM(JL) < _HALF_) THEN
        ZASEA=150._JPRB
        ZD=0.33_JPRB
        ZNTOT=-1.15E-03_JPRB*ZASEA*ZASEA+0.963_JPRB*ZASEA+5.30_JPRB
      ELSE
        ZALND=900._JPRB
        ZD=0.43_JPRB
        ZNTOT=-2.10E-04_JPRB*ZALND*ZALND+0.568_JPRB*ZALND-27.9_JPRB
      ENDIF
      ZNUM=3._JPRB*ZLWC(JL)*(1._JPRB+3._JPRB*ZD*ZD)**2
      ZDEN=4._JPRB*RPI*ZNTOT*(1._JPRB+ZD*ZD)**3
      ZRADLP(JL)=100.*(ZNUM/ZDEN)**0.333_JPRB
      ZRADLP(JL)=MAX(ZRADLP(JL), 4._JPRB)
      ZRADLP(JL)=MIN(ZRADLP(JL),16._JPRB)
    END IF  

    
    IF (PT(JL,JK) < RTICE) THEN
      ZTEMPC=PT(JL,JK)-RTT
    ELSE
      ZTEMPC=RTICE-RTT
    ENDIF

    ZRADIP(JL)=326.3_JPRB+ZTEMPC*(12.42_JPRB + ZTEMPC*(0.197_JPRB + ZTEMPC*&
     &0.0012_JPRB))
    
    IF (NRADIP.EQ. 0) THEN
!-- fixed 40 micron effective radius
      ZRADIP(JL)= 40._JPRB
      
    ELSE IF (NRADIP.EQ. 1) THEN 
!-- old formulation based on Liou & Ou (1994) temperature (40-130microns)    
      ZRADIP(JL)=MAX(ZRADIP(JL),40._JPRB)
      
    ELSE IF (NRADIP.EQ. 2) THEN  
!-- formulation following Jakob, Klein modifications to ice content    
      ZRADIP(JL)=MAX(ZRADIP(JL),30._JPRB)
      ZRADIP(JL)=MIN(ZRADIP(JL),60._JPRB)
 
    ELSE IF (NRADIP.EQ. 3 .AND. ZIWC(JL).GT. _ZERO_ ) THEN
!- ice particle effective radius =f(T,IWC) from Sun and Rikus (1999)
! revised by Sun (2001)
      IF (ZIWC(JL) > _ZERO_ ) THEN
        ZTEMPC = PT(JL,JK)-83.15_JPRB
        ZTCELS = PT(JL,JK)-RTT
        ZFSR = 1.2351_JPRB +0.0105_JPRB * ZTCELS
! Sun & Rikus, 1999      
!        ZLOG10 = LOG10( REPCLC + ZIWC(JL) )
!        ZAIWC = 26.1571_JPRB / ( ABS(ZLOG10) ** 0.5995_JPRB )
!        ZBIWC = 0.6402_JPRB + 0.1810_JPRB * ZLOG10
! Sun, 2001
        ZAIWC = 45.8966_JPRB * ZIWC(JL)**0.2214_JPRB
        ZBIWC = 0.7957_JPRB * ZIWC(JL)**0.2535_JPRB
        ZDESR(JL) = ZFSR * (ZAIWC + ZBIWC*ZTEMPC)
        ZDESR(JL) = MIN ( MAX( ZDESR(JL), 3._JPRB), 350._JPRB)
        ZRADIP(JL)= 0.5 * ZDESR(JL)
      END IF  
      
    END IF  

    IF (PCLFR(JL,JK) > (_TWO_*REPCLC)) THEN     
      IF (PT(JL,JK) < RTICE) THEN
        PRADI(JL,JK)=ZRADIP(JL)
      ELSE IF (PT(JL,JK) > RTT) THEN
        PRADI(JL,JK)=ZRADLP(JL)
      ELSE
!        PRADI(JL,JK)=(ZRADIP(JL)*ZIWGKG+ZRADLP(JL)*ZLWGKG)/(ZIWGKG+ZLWGKG)
         PRADI(JL,JK)=33.33333
      END IF
      PCFUDG(JL,JK)=ZCFUDG(JL)
    ELSE
      PRADI(JL,JK)=_ZERO_
      PCFUDG(JL,JK)=_ZERO_
    END IF    
    
  ENDDO
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE DIAGRAD
