SUBROUTINE DIAGRAD &
 & ( KIDIA, KFDIA , KLON  , KLEV,&
 & PAP  , PAPH  , PCLFR , PQIWP, PQLWP, PQ  , PT,&
 & PLSM , PNBAS , PNTOP,&
 & PRADI, PCFUDG &
 & )  
 
!**** *DIAGRAD* -DIAGNOSTICS OF INPUTS TO RADIATION SCHEME

!     AUTHORS.
!     --------
!        J.-J. MORCRETTE         *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-09-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-- Not really relevant anymore. Should be discarded. 041214 JJM

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RTT      ,RPI
USE YOERAD   , ONLY : NINHOM   ,NRADIP   ,NRADLP
USE YOERDI   , ONLY : REPCLC
USE YOERDU   , ONLY : REPSC
USE YOETHF   , ONLY : RTICE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLFR(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLWP(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PQ(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNBAS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNTOP(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRADI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFUDG(KLON,KLEV) 
!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------
!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

INTEGER(KIND=JPIM) :: IBAS(KLON)     , ITOP(KLON)

REAL(KIND=JPRB) ::&
 & ZCFUDG(KLON), ZCLFR(KLON,KLEV), ZDESR(KLON), &
 & ZFIWP(KLON) , ZFLWP(KLON)     , ZIWC(KLON)  , &
 & ZLWC(KLON)  , ZRADIP(KLON)    , ZRADLP(KLON)  
 
INTEGER(KIND=JPIM) :: JL,  JK


REAL(KIND=JPRB) :: ZIWGKG, ZLWGKG, ZMTCONV, ZMTFUDG, ZTEMPC, ZPAVE
REAL(KIND=JPRB) :: ZALND, ZASEA, ZD, ZDEN, ZDP, ZNTOT, ZNUM, ZTCELS
REAL(KIND=JPRB) :: ZAIWC, ZBIWC, ZFSR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------

IF (LHOOK) CALL DR_HOOK('DIAGRAD',0,ZHOOK_HANDLE)
IF (NINHOM == 1) THEN
  ZMTFUDG=0.7_JPRB
  ZMTCONV=0.7_JPRB
ELSE
  ZMTFUDG=1.0_JPRB
  ZMTCONV=1.0_JPRB
ENDIF

DO JL=KIDIA,KFDIA    
  IBAS(JL) = INT ( 0.01_JPRB + PNBAS(JL) )
  ITOP(JL) = INT ( 0.01_JPRB + PNTOP(JL) )
ENDDO  

DO JK = 1 , KLEV
  DO JL = KIDIA,KFDIA
  
    ZCLFR(JL,JK)=MAX(REPSC,MIN(PCLFR(JL,JK),1.0_JPRB-REPSC))

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
    ZLWGKG=MAX(PQLWP(JL,JK)*1000._JPRB,0.0_JPRB)
    ZIWGKG=MAX(PQIWP(JL,JK)*1000._JPRB,0.0_JPRB)
    IF (PCLFR(JL,JK) > (2.0_JPRB*REPCLC)) THEN
      ZLWGKG=ZLWGKG/PCLFR(JL,JK)
      ZIWGKG=ZIWGKG/PCLFR(JL,JK)
    ELSE
      ZLWGKG=0.0_JPRB
      ZIWGKG=0.0_JPRB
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
    
    IF (NRADLP == 0) THEN
!-- very old parametrization as f(pressure) ERA-15
      ZRADLP(JL)=10._JPRB + (100000._JPRB-PAP(JL,JK))*3.5_JPRB

    ELSEIF (NRADLP == 1) THEN
! old simple distinction between land (10) and ocean (13)
      IF (PLSM(JL) < 0.5_JPRB) THEN
        ZRADLP(JL)=13._JPRB
      ELSE
        ZRADLP(JL)=10._JPRB
      ENDIF
      
    ELSEIF (NRADLP == 2) THEN
!--  based on Martin et al., 1994, JAS
      IF (PLSM(JL) < 0.5_JPRB) THEN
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
    ENDIF  

    IF (PT(JL,JK) < RTICE) THEN
      ZTEMPC=PT(JL,JK)-RTT
    ELSE
      ZTEMPC=RTICE-RTT
    ENDIF

    ZRADIP(JL)=326.3_JPRB+ZTEMPC*(12.42_JPRB + ZTEMPC*(0.197_JPRB + ZTEMPC*&
     & 0.0012_JPRB))  
    
    IF (NRADIP == 0) THEN
!-- fixed 40 micron effective radius
      ZRADIP(JL)= 40._JPRB
      
    ELSEIF (NRADIP == 1) THEN 
!-- old formulation based on Liou & Ou (1994) temperature (40-130microns)    
      ZRADIP(JL)=MAX(ZRADIP(JL),40._JPRB)
      
    ELSEIF (NRADIP == 2) THEN  
!-- formulation following Jakob, Klein modifications to ice content    
      ZRADIP(JL)=MAX(ZRADIP(JL),30._JPRB)
      ZRADIP(JL)=MIN(ZRADIP(JL),60._JPRB)
 
    ELSEIF (NRADIP == 3 .AND. ZIWC(JL) > 0.0_JPRB ) THEN
!- ice particle effective radius =f(T,IWC) from Sun and Rikus (1999)
! revised by Sun (2001)
      IF (ZIWC(JL) > 0.0_JPRB ) THEN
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
      ENDIF  
      
    ENDIF  

    IF (PCLFR(JL,JK) > (2.0_JPRB*REPCLC)) THEN     
      IF (PT(JL,JK) < RTICE) THEN
        PRADI(JL,JK)=ZRADIP(JL)
      ELSEIF (PT(JL,JK) > RTT) THEN
        PRADI(JL,JK)=ZRADLP(JL)
      ELSE
!        PRADI(JL,JK)=(ZRADIP(JL)*ZIWGKG+ZRADLP(JL)*ZLWGKG)/(ZIWGKG+ZLWGKG)
        PRADI(JL,JK)=33.33333
      ENDIF
      PCFUDG(JL,JK)=ZCFUDG(JL)
    ELSE
      PRADI(JL,JK)=0.0_JPRB
      PCFUDG(JL,JK)=0.0_JPRB
    ENDIF    
    
  ENDDO
ENDDO

!     --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DIAGRAD',1,ZHOOK_HANDLE)
END SUBROUTINE DIAGRAD
