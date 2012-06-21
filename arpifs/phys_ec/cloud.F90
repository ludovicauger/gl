SUBROUTINE CLOUD ( KIDIA  , KFDIA , KLON   , KTDIA  , KLEV &
                 &, KBASECM, KTOPCM &
                 &, PAPM1  , PARPRCM &
                 &, PQM1   , PQS   , PTM1   , PVERVEL &
                 &, PCC    , PCH   , PCL    , PCM &
                 &, PCLC   , PCT   , PQIWP  , PQLWP )

!**** *CLOUD*  - COMPUTES CLOUD COVER AND LIQUID WATER PATH

!     PURPOSE.
!     --------
!         THIS ROUTINE COMPUTES CLOUD AMOUNTS WHICH ARE REQUIRED BY THE
!     RADIATION SCHEME FOR COMPUTATION OF THE FLUXES.FOUR SPECIFIC CLOUD
!     TYPES ARE ALLOWED FOR.
!        (1) CONVECTIVE CLOUD(CC).CLOUD AMOUNTS ARE DERIVED FROM
!            TIME AVERAGED PRECIPITATION RATES FROM *CUM* SCHEME.
!            AN EMPIRICAL SCALING BASED ON CLOUD DATA FROM GATE
!            IS USED TO CONVERT THEM TO CLOUD AMOUNTS.
!            BASE AND TOP LEVELS ARE ALSO PASSED.
!            THE CONVECTIVE CLOUD COVER IS RESTRICTED TO A MAXIMUM OF
!            80%.
!                WHEN CC EXISTS IN A LAYER THE RELATIVE HUMIDITY OF THE
!            ENVIRONMENT IS ADJUSTED ASSUMING THAT THE AIR IN
!            THE CLOUDY PART IS SATURATED.THIS ADJUSTED RELATIVE
!            HUMIDITY IS USED IN THE CALCULATION OF LAYER CLOUD AMOUNTS.

!        (2) HIGH CLOUD(CH).WHEN STRONG DEEP CONVECTION EXISTS (CC>40%
!            AND CC TOP ABOVE 400MB)THEN HIGH (ANVIL CIRRUS) CLOUD
!            COVER IS A LINEAR FUNCTION OF CC.OTHERWISE CH IS COMPUTED
!            AS A FUNCTION OF RELATIVE HUMIDITY.

!        (3) MIDDLE CLOUD(CM).AMOUNTS OF MIDDLE LEVEL CLOUD ARE
!            COMPUTED FROM A FUNCTION OF RELATIVE HUMIDITY AND
!            VERTICAL VELLCITY.

!        (4) LOW CLOUD(CL).THREE PARAMETERS ARE USED FOR THE
!            CALCULATION OF LOW CLOUD AMMOUNTS.
!            (A) STABILITY.THE VERTICAL GRADIENT OF POTENTIAL
!                TEMPERATURE IS USED TO PREDICT SUBTROPICAL COASTAL
!                STRATUS/SRATOCUMULUS,EXTRATROPICAL ANTICYCLONIC STRATUS
!                AND SUMMERTIME ARCTIC STRATUS.CLOUD COVER IS ALSO
!                DEPENDENT ON THE RELATIVE HUMIDITY AT THE BASE OF THE
!                INVERSION.
!            (B) RELATIVE HUMIDITY AND VERTICAL VELLCITY ARE USED TO
!                PREDICT FRONTAL STRATUS ASSOCIATED WITH RISING AIR.

!**   INTERFACE.
!     ----------
!              *CLOUD* IS CALLED FROM *CALLPAR*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KBASECM*      CONVECTIVE CLOUD BASE
!    *KTOPCM*       CONVECTIVE CLOUD TOP

!    INPUT PARAMETERS (REAL):

!    *PQM1*         SPECIFIC HUMIDITY AT T-1                     KG/KG
!    *PQS*          SATURATION SPECIFIC HUMIDITY                 KG/KG
!    *PTM1*         TEMPERATURE AT T-1                             K
!    *PAPM1*        PRESSURE AT FULL LEVELS AT T-1                PA    [#]
!    *PVERVEL*      VERTICAL VELOCITY                            PA/S  
!    *PARPRCM*      CONVECTIVE PRECIPITATION                      MM

!    OUTPUT PARAMETERS (REAL):

!    *PCLC*         CLOUD COVER OF INDIVIDUAL LAYER
!    *PCT*          TOTAL CLOUD COVER
!    *PQIWP*        ICE WATER CONTENT                             KG/KG
!    *PQLWP*        LIQUID WATER CONTENT                          KG/KG
!    *PCC*          TOTAL CONVECTIVE CLOUD COVER                        [#]
!    *PCH*          CLOUD COVER AT HIGH LEVELS                          [#]
!    *PCL*          CLOUD COVER AT LOW LEVELS                           [#]
!    *PCM*          CLOUD COVER AT MEDIUM LEVELS                        [#]


!     REMARK: [#] UNUSED PARAMETERS IN TANGENT LINEAR AND ADJOINT VERSIONS
!     ------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     JULIA M. SLINGO  E.C.M.W.F.    85/01/10

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE  E.C.M.W.F.    89/07/14       ADAPTATION TO I.F.S.
!     J.-J. MORCRETTE  E.C.M.W.F.    91/02/09
!       - TO TEST MIDDLE CLOUD FOR SUBSIDENCE
!     J.-J. MORCRETTE  E.C.M.W.F.    91/03/15
!       - TO ALLOW STRATIFORM CLOUDS IN ANY NUMBER OF LAYERS
!       - TO ASSIGN DIFFERENT L.W.C. TO STRATIFORM AND CONVECTIVE CLOUDS
!       - TO COMPUTE TOTAL CLOUDINESS ASSUMING MAXIMUM-RANDOM OVERLAP
!     92-09-17 : Update to Cy44       J.-J. MORCRETTE
!     94-09-29 : separate LWP and IWP  J.-J. MORCRETTE
!     96-06-18 : simplifications for TL/AD versions J.F. MAHFOUF
!   2002-05-10 : - different computation of RHcrit    |
!                - modified ZOELFA for TL/AD versions |-> M. Janiskova  
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RD       ,RCPD     ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOECLD   , ONLY : CETA     ,RANVA    ,RANVB    ,RANVH    ,&
            &RCCA     ,RCCB     ,RCCC     ,RCFCT    ,RCLWMR   ,&
            &RCSCAL   ,RETAHB   ,RETAMB   ,RLOIA    ,RLOIB    ,&
            &RLOIC    ,RLOID    ,RLONIA   ,RLONIB   ,RRHH     ,&
            &RRHL     ,RGAMMAS  ,REPSCR   ,REPSEC   ,LOMEGA
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA



!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

INTEGER_M :: KBASECM(KLON),KTOPCM(KLON)

REAL_B :: PAPM1(KLON,KLEV)   , PARPRCM(KLON)&
  &,  PQM1(KLON,KLEV)&
  &,  PQS(KLON,KLEV)     , PTM1(KLON,KLEV)  , PVERVEL(KLON,KLEV)

REAL_B :: PCLC(KLON,KLEV)    , PCT(KLON)&
  &,  PQIWP(KLON,KLEV)   , PQLWP(KLON,KLEV) , PCC(KLON)&
  &,  PCH(KLON)          , PCL(KLON)        , PCM(KLON)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

INTEGER_M :: INVB(KLON)

LOGICAL LLCC(KLON), LLHH(KLON), LLLL(KLON), LLMM(KLON)&
  &,     LLO1(KLON), LLO2(KLON), LLO3(KLON)

REAL_B :: ZCC(KLON)&
  &,  ZDTHMIN(KLON) , ZFICE(KLON)&
  &,  ZRH(KLON,KLEV), ZTHETA(KLON,KLEV),ZWCRIT(KLEV)&
  &,  ZANVC(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IANV, IB, ILEV2, ILEV2P1, JK, JL
INTEGER_M :: IPCLO1,IPCLO2

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLM

!     LOCAL REAL SCALARS
REAL_B :: Z1S, ZCANV, ZCLL, ZCLL1, ZCLOUD, ZCRH, ZDTHDP,&
          &ZFACTW, ZOEALFA, ZQLAY, ZRDCPD, ZRHB, ZZRH
REAL_B :: ZEPS1,ZHUCOE,ZHUTIL

!     ------------------------------------------------------------------
#include "fcttre.h"
!     ------------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES
!                 -----------------------

ZEPS1  = 1.E-12_JPRB
ZHUCOE = 1.8_JPRB
ZHUTIL = 0.9_JPRB
IPCLO1 = 1
IPCLO2 = 1

!     ------------------------------------------------------------------

!*         1.1    COMPUTE RELATIVE HUMIDITY WITHOUT VERTICAL SMOOTING
!                 ---------------------------------------------------


DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRH(JL,JK)=PQM1(JL,JK)/PQS(JL,JK)
    ZRH(JL,JK)=MIN(_ONE_,MAX(_ZERO_,ZRH(JL,JK)))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         1.2    COMPUTE ETA AT FULL LEVELS
!                 --------------------------


DO JK=1,KLEV
  LLM     =CETA(JK) > RETAHB.AND.CETA(JK) <= RETAMB
  ZFACTW = MAX( _ZERO_ , MIN (_ONE_, (CETA(JK)-RETAHB)/(RETAMB-RETAHB)  )  )
  IF (LLM     .AND..NOT.LOMEGA) ZFACTW=_ZERO_
  ZWCRIT(JK)=ZFACTW*RLONIA
ENDDO

!     ------------------------------------------------------------------

!*         1.3    CLEAR CLOUD ARRAYS
!                 ------------------


DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PCLC(JL,JK)=_ZERO_
    PQIWP(JL,JK)=_ZERO_
    PQLWP(JL,JK)=_ZERO_
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZCC(JL)=_ZERO_
  PCT(JL)=_ZERO_
  ZDTHMIN(JL)=_ZERO_
  INVB(JL)=1
  LLCC(JL)=.FALSE.
  LLHH(JL)=.FALSE.
  LLLL(JL)=.FALSE.
  LLMM(JL)=.FALSE.
ENDDO

!     ------------------------------------------------------------------

!*         1.4    CALCULATE POTENTIAL TEMPERATURES
!                 --------------------------------


ILEV2=KLEV/2
ZRDCPD=RD/RCPD
DO JK=KLEV,ILEV2,-1
  DO JL=KIDIA,KFDIA
    ZTHETA(JL,JK)=PTM1(JL,JK)*(1.0E5_JPRB/PAPM1(JL,JK))**ZRDCPD
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------


DO JL=KIDIA,KFDIA
  IF(PARPRCM(JL) > _ZERO_) THEN
    ZCC(JL)= RCCA * LOG(MAX(REPSCR ,PARPRCM(JL)*RCSCAL))-RCCB
    ZCC(JL)= MIN(RCCC ,MAX(_ZERO_,ZCC(JL)))
  ENDIF
  ZCANV=RANVA*(ZCC(JL)-RANVB)
  IANV=KTOPCM(JL)
  IF(ZCC(JL) >= RANVH.AND.CETA(KTOPCM(JL)) <= RETAHB) THEN
    PCLC(JL,IANV)= MAX(ZCC(JL)*RCFCT,ZCANV)
  ELSE
    PCLC(JL,IANV)=       ZCC(JL)*RCFCT
  ENDIF
  PQLWP(JL,IANV)=RGAMMAS*PQS(JL,IANV)*PCLC(JL,IANV)
  ZRH(JL,IANV)=ZRH(JL,IANV)-PCLC(JL,IANV)
ENDDO

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZZRH=ZRH(JL,JK)-ZCC(JL)*RCFCT
    ZQLAY=RCLWMR       *ZCC(JL)*RCFCT
    IF(JK > KTOPCM(JL).AND.JK <= KBASECM(JL)) THEN
      ZRH  (JL,JK)=ZZRH
      PCLC (JL,JK)=ZCC(JL)*RCFCT
      PQLWP(JL,JK)=ZQLAY
    ENDIF
    ZRH(JL,JK)=MIN(_ONE_,MAX(_ZERO_,ZRH(JL,JK)))
  ENDDO
ENDDO

!*         2.2    CHECK FOR PRESENCE OF LOW-LEVEL INVERSION
!                 -----------------------------------------

ILEV2P1=ILEV2+1
DO JK=KLEV-3,ILEV2P1,-1
  DO JL=KIDIA,KFDIA
    ZDTHDP=(ZTHETA(JL,JK)-ZTHETA(JL,JK-1))* RLOIA /(PAPM1(JL,JK)&
     &-PAPM1(JL,JK-1))
    IF(ZDTHDP < ZDTHMIN(JL)) THEN
      ZDTHMIN(JL)=ZDTHDP
      INVB   (JL)=JK
    ENDIF
  ENDDO
ENDDO


!     ------------------------------------------------------------------

!*        3. COMPUTE LAYER CLOUD AMOUNTS
!            ---------------------------



DO JK=2,KLEV-1

  IF (LPHYLIN) THEN
! new version
    ZCRH = _ONE_-MAX( ZHUCOE*CETA(JK)**IPCLO1*&
     &(_ONE_-CETA(JK))**IPCLO2*&
     &(_ONE_+SQRT(ZHUTIL)*(CETA(JK)-_HALF_)),ZEPS1)
  ELSE
! original version
    ZCRH = MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*&
     &(RETAMB-CETA(JK))/(RETAMB-RETAHB)),RRHH)
  ENDIF

  DO JL=KIDIA,KFDIA
    ZQLAY=RGAMMAS*PQS(JL,JK)
    Z1S = (ZRH(JL,JK)-ZCRH)/(_ONE_-ZCRH)
    IF (Z1S < _ZERO_) THEN
      Z1S = _ZERO_
    ENDIF
    ZCLOUD=Z1S*Z1S

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

    IF (.NOT. LPHYLIN) THEN
! original version
      IF(CETA(JK) > RETAHB)THEN
        IF(PVERVEL(JL,JK) >= _ZERO_)THEN
          ZCLOUD=_ZERO_
        ELSEIF(PVERVEL(JL,JK) >= ZWCRIT(JK))THEN
          ZCLOUD=ZCLOUD*PVERVEL(JL,JK)* RLONIB
        ENDIF
      ENDIF
    ENDIF

    PCLC(JL,JK) =PCLC(JL,JK)+ZCLOUD
    PQLWP(JL,JK)=PQLWP(JL,JK)+ZCLOUD*ZQLAY
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.5 COMPUTE LOW CLOUD ASSOCIATED WITH INVERSIONS
!            --------------------------------------------



IF (.NOT.LPHYLIN) THEN
  DO JL=KIDIA,KFDIA
    ZCLL1= RLOIB * ZDTHMIN(JL) + RLOIC
    ZCLL1=MIN(_ONE_,MAX(_ZERO_,ZCLL1))
    IB=INVB(JL)
    ZQLAY=RGAMMAS*PQS(JL,IB)
    ZRHB=ZRH(JL,IB)
! original version
    ZCRH=MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*(RETAMB-CETA(IB))/&
     &(RETAMB-RETAHB)),RRHH)

    IF(ZCLL1 > _ZERO_.AND.ZRHB < ZCRH)THEN
      ZCLL=ZCLL1*(_ONE_-(ZCRH-ZRHB)*RLOID)
    ELSE
      ZCLL=ZCLL1
    ENDIF
    ZCLL=MIN(_ONE_,MAX(_ZERO_,ZCLL))
    LLLL(JL)=ZCLL > PCLC(JL,IB)
    IF(LLLL(JL)) THEN
      PCLC(JL,IB) = ZCLL
      PQLWP(JL,IB)= ZCLL*ZQLAY
    ENDIF
  ENDDO

  DO JK=KLEV,ILEV2P1,-1
    DO JL=KIDIA,KFDIA
      IF (LLLL(JL).AND.JK > INVB(JL)) THEN
        PCLC(JL,JK)=_ZERO_
        PQLWP(JL,JK)=_ZERO_
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------


DO JL=KIDIA,KFDIA
  PCLC(JL,1)=MIN(_ONE_,MAX(_ZERO_,PCLC(JL,1)))
  PCC(JL)=ZCC(JL)*RCFCT
  PCT(JL)=_ONE_-PCLC(JL,1)
  PCH(JL)=_ONE_-PCLC(JL,1)
  IF(CETA(KTOPCM(JL)) <= RETAHB.AND.CETA(KBASECM(JL)) > RETAHB)THEN
    PCM(JL)=_ONE_-PCC(JL)
  ELSE
    PCM(JL)=_ONE_
  ENDIF
  IF(CETA(KTOPCM(JL)) <= RETAMB.AND.CETA(KBASECM(JL)) > RETAMB)THEN
    PCL(JL)=_ONE_-PCC(JL)
  ELSE
    PCL(JL)=_ONE_
  ENDIF
  IF (LPHYLIN) THEN
! original version
!    ZOEALFA = _HALF_*(TANH(RLPAL1*(PTM1(JL,1)-RLPTRC))+_ONE_)
!    ZFICE(JL)=_ONE_-ZOEALFA

! new version
    ZOEALFA = 0.575_JPRB*(TANH(0.17_JPRB*(PTM1(JL,1)-RLPTRC))+_ONE_)
    IF (PTM1(JL,1) < RTT) THEN
      ZFICE(JL)=_ONE_-ZOEALFA
    ELSE
      ZFICE(JL)=_ZERO_
    ENDIF
  ELSE
    ZFICE(JL)=_ONE_-FOEALFA(PTM1(JL,1))
  ENDIF
  PQIWP(JL, 1)=PQLWP(JL, 1)*ZFICE(JL)
  PQLWP(JL, 1)=PQLWP(JL, 1)*(_ONE_-ZFICE(JL))
ENDDO

DO JK=2,KLEV
  DO JL=KIDIA,KFDIA
    PCLC(JL,JK)=MIN(_ONE_,MAX(_ZERO_,PCLC(JL,JK)))
    PCT(JL)=PCT(JL)*(_ONE_-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))&
     &/(_ONE_-MIN(PCLC(JL,JK-1),_ONE_-REPSEC))
    IF(CETA(JK) <= RETAHB)THEN
      PCH(JL)=PCH(JL)*(_ONE_-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))&
       &/(_ONE_-MIN(PCLC(JL,JK-1),_ONE_-REPSEC))
    ELSEIF(CETA(JK) <= RETAMB)THEN
      PCM(JL)=PCM(JL)*(_ONE_-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))&
       &/(_ONE_-MIN(PCLC(JL,JK-1),_ONE_-REPSEC))
    ELSE
      PCL(JL)=PCL(JL)*(_ONE_-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))&
       &/(_ONE_-MIN(PCLC(JL,JK-1),_ONE_-REPSEC))
    ENDIF
    IF (LPHYLIN) THEN
! original version
!      ZOEALFA = _HALF_*(TANH(RLPAL1*(PTM1(JL,JK)-RLPTRC))+_ONE_)
!      ZFICE(JL)=_ONE_-ZOEALFA

! new version
      ZOEALFA = 0.575_JPRB*(TANH(0.17_JPRB*(PTM1(JL,JK)-RLPTRC))+_ONE_)
      IF (PTM1(JL,JK) < RTT) THEN
        ZFICE(JL)=_ONE_-ZOEALFA
      ELSE
        ZFICE(JL)=_ZERO_
      ENDIF
    ELSE
      ZFICE(JL)=_ONE_-FOEALFA(PTM1(JL,JK))
    ENDIF
    PQIWP(JL,JK)=PQLWP(JL,JK)*ZFICE(JL)
    PQLWP(JL,JK)=PQLWP(JL,JK)*(_ONE_-ZFICE(JL))
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  PCT(JL)=_ONE_-PCT(JL)
  PCH(JL)=_ONE_-PCH(JL)
  PCM(JL)=_ONE_-PCM(JL)
  PCL(JL)=_ONE_-PCL(JL)
ENDDO


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CLOUD
