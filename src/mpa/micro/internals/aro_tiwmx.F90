FUNCTION ARO_TIWMX(P,T,QR,FICE,QRSN,RS,EPS)

!     Purpose:  (*)
!     The fuction arotiwmx returns the wet bulb temperature, but also the
!     corresponding saturation specific humidity as an output parameter.
!     -------------------------------------------------------------------
!     Computation of wet bulb temperature.
!     TIW is found iteratively. Note that Q is used instead of WV.
!     Converges VERY quickly. EPS is the threshold value for
!     TIW(n)-TIW(n-1) at wich the iteration is interupted. (n is
!     iteration number).Modified in July 1988 by Stefan Gollvik
!     Convereted to new fortran standard in Dec. 2006 by Karl-Ivar Ivarsson.

!     INTERFACE  :  the function is intended to be used everywhere.
!     INPUT  arguments  (arguments d'entree)
!     -----------------------------------------------------
!     P        : pressure  (Pa)
!     T        : temperature (K)
!     QR       : mixing ratio humidity (kg/Kg)
!     FICE     : fraction of ice (0 to 1)
!     EPS      : The value determens the accuracy of the output value. 0.1
!              : is suffient in most cases. Low value means high accuracy but
!              : also high computational cost.

!     OUTPUT  arguments  (arguments d'sortie)
!     -----------------------------------------------------
!     RS        : saturation mixing ratio (fice determines if it is over ice or water)
!                
!     QRSN     : saturation mixing ratio for the wet bulb temperature.
!                (Kg/Kg)
!     ( the function itself is the wet bulb temperature (K) )

!     Work  variables  :
!     -----------------------------------------------------
!      f        : temporary variable , temperature (K)
!      dfdt     : temporary variable   (K/K)
!      t2       : temperature used in iteration (K)
!      thigh    : temperature ( t2 + EPS K )
!      tlow     : temperature ( t2 - EPS K )
!      dt       : temperature residual (K)
!      dqsdt    : approximative d(qsat)/d(T) in iteration (1/K)
!      b        : (latent heat)/(heat capacity for dry air)  (K)
!      iter     : iteration number

!     1. Declarations.
!     ==================================================================
!     1.1 MODULES USED

  IMPLICIT NONE

  REAL :: AROQSATMX
!     1.2 ARGUMENT DECLARATIONS


!  Function name :
  REAL                        :: ARO_TIWMX

!  Input Arguments

  REAL,  INTENT(IN)           ::  P,T,QR,FICE,EPS

!  Output Arguments

  REAL,  INTENT(OUT)          :: QRSN,RS

!  Work variables :

  REAL :: F,DFDT,T2,DT,Q,QSN,      &
       &     THIGH,TLOW,DQSDT,B,ZDIF,ZXTDF, XCPD,XCPV,XLVTT,&
       &     XLSTT,ZRAIR,ZEPSILO

  INTEGER :: ITER

  XCPD=1004.7088578330674
  XCPV=1846.0999732335515
  XLVTT= 2500800.
  XLSTT= 2834500.
  ZRAIR=XCPD*(2./7.)
  ZEPSILO=0.62197

  T2=T
  Q=QR !approximation

  B=( XLVTT*(1.-FICE) + FICE*XLSTT)/XCPD

  ZXTDF=ZRAIR/ZEPSILO/( XLVTT*(1.-FICE) + FICE*XLSTT)

  ZDIF = AROQSATMX(P,T2,FICE)-Q

  ARO_TIWMX=T2
  QSN=AROQSATMX(P,T2,FICE)
  RS = QSN
  DO ITER=1,100
     F=T2-T+B*(AROQSATMX(P,T2,FICE)-Q)
     TLOW=T2-EPS
     THIGH=T2+EPS
     DQSDT=0.5/EPS*(AROQSATMX(P,THIGH,FICE)-AROQSATMX(P,TLOW,FICE))
     DFDT = 1. + B*DQSDT
     DT = -F / DFDT
     T2 = T2 + DT
     IF(ABS(DT) <= EPS)THEN
        ARO_TIWMX=T2
        QSN=MIN(1.,AROQSATMX(P,T2,FICE))
        QRSN=QSN ! approximation
        RETURN
     ENDIF
  ENDDO


  ! if(lhook) call dr_hook('aroqsatmx',1,zhook_handle)

END FUNCTION ARO_TIWMX
!!!!!!!!!!!!
FUNCTION AROQSATMX(P,T,FICE)
  IMPLICIT NONE
  REAL XALPW,XBETAW,XGAMW,XALPI,XBETAI,XGAMI,ZESW,ZESI,ZES,ZQS,P,T,FICE,&
       &AROQSATMX

  XALPW=60.222747883722590
  XBETAW=6822.4002100956159
  XGAMW=5.1392666944508489
  XALPI=32.621179808194711
  XBETAI=6295.4213389048064
  XGAMI=0.56313315754231552

  ZESW = EXP( XALPW - XBETAW/T - XGAMW*ALOG(T))
  ZESI = ZESW 
  IF(T < 273.15) ZESI = EXP( XALPI - XBETAI/T - XGAMI*ALOG(T))
  ZES  = ZESI*FICE + (1-FICE)*ZESW

  IF(ZES >= P)THEN ! temp > boiling point, condensation not possible.
                   ! Then this function lacks physical meaning, 
                   ! here set to one
     ZQS=1.
  ELSE
!     ZQS=0.622*ZES/(P-0.378*ZES) !q
     ZQS=0.62197*ZES/(P-ZES) !r
  ENDIF
  AROQSATMX=ZQS

END FUNCTION AROQSATMX
