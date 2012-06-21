SUBROUTINE VDFSURFAD (KIDIA, KFDIA, KLON, KLEV, KLEVS,&
                      &LDLAND , PQM15  ,&
                      &PAPHM15, PTSM1M5, PWSAM1M5, &
                      &PSRFL5 , PWLMX  , PQS5    , PWLMXI, &
                      &PDQS5  , PHUM5  , PQSAM5  , PCPTS5, &
                      &PWET5  , PRS5   , &
                      &PAPHM1 , PTSM1M , PWSAM1M ,&
                      &PSRFL  , PQS    , &
                      &PDQS   , PHUM   , PQSAM   , PCPTS, &
                      &PWET   , PRS0)
!     ------------------------------------------------------------------

!**   *VDFSURFAD* - PREPARES SURFACE BOUNDARY CONDITION FOR T AND Q
!                   (Adjoint)

!     J.F. MAHFOUF         E.C.M.W.F.     07/02/96
!     ACM Beljaars   26/03/99    Surface tiling

!     adapted from

!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18-1-90
!     P.VITERBO AND A.C.M. BELJAARS  E.C.M.W.F.    16-3-93

!     PURPOSE
!     -------

!     PREPARE SURFACE BOUNDARY CONDITION FOR Q AND T, E.G. FRACTIONAL
!     SURFACE COVER (SNOW AND VEGETATION), SATURATION SPECIFIC HUMIDITY
!     AT THE SURFACE, RELATIVE HUMIDITY OVER BARE LAND AND THE STOMATAL
!     RESISTANCE.

!     INTERFACE
!     ---------

!     *VDFSURFAD* IS CALLED BY *VDFMAINAD*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KLEVS*        NUMBER OF SOIL LAYERS


!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND


!     INPUT PARAMETERS (REAL):

!     *PQM15*        SPECIFIC HUMIDITY AT T-1                 (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1                          (Trajectory)
!     *PTSM1M5*      SURFACE TEMPERATURE                      (Trajectory)
!     *PWSAM1M5*     SOIL MOISTURE ALL LAYERS                 (Trajectory)
!     *PSRFL5*       NET SHORT WAVE RADIATION FLUX AT SURFACE (Trajectory)

!     *PAPHM1*       PRESSURE AT T-1
!     *PTSM1M*       SURFACE TEMPERATURE
!     *PWSAM1M*      SOIL MOISTURE ALL LAYERS                   SCALED M
!     *PSRFL*        NET SHORT WAVE RADIATION FLUX AT SURFACE
!     *PWLMX*        MAXIMUM SKIN RESERVOIR CAPACITY


!     OUTPUT PARAMETERS (REAL):

!     *PQS5*         SATURATION Q AT SURFACE                  (Trajectory)
!     *PDQS5*        DERIVATIVE OF SATURATION Q-CURVE AT SURFACE T
!                                                             (Trajectory)
!     *PHUM5*        RELATIVE HUMIDITY OVER BARE SOIL         (Trajectory)
!     *PQSAM5*       SPECIFIC HUMIDITY AT THE SURFACE         (Trajectory)
!     *PCPTS5*       DRY STATIC ENRGY AT SURFACE              (Trajectory)
!     *PWET5*        STOMATAL RESISTANCE                      (Trajectory)
!     *PRS5*         MINIMUM STOMATAL RESISTANCE              (Trajectory)

!     *PQS*          SATURATION Q AT SURFACE
!     *PWLMXI*       1./PWLMX
!     *PDQS*         DERIVATIVE OF SATURATION Q-CURVE AT SURFACE T
!     *PHUM*         RELATIVE HUMIDITY OVER BARE SOIL
!     *PQSAM*        SPECIFIC HUMIDITY AT THE SURFACE
!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PWET*         STOMATAL RESISTANCE
!     *PRS0*         MINIMUM STOMATAL RESISTANCE



!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOEVEG   , ONLY : RCVC     ,RVLT     ,RVRAD    ,RCEPSW   ,&
            &REPSR    ,RVROOTSA
USE YOESOIL  , ONLY : RWPWP    ,RQWEVAP  ,RQWSBCR
USE YOMCST   , ONLY : RCPD     ,RETV     ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,RVTMP2


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLEVS
INTEGER_M :: KLON

LOGICAL LDLAND(KLON)
REAL_B ::      PQM15(KLON,KLEV)  ,PAPHM15(KLON,KLEV+1)
REAL_B ::      PTSM1M5(KLON)     ,&
          &PWSAM1M5(KLON,KLEVS),&
          &PSRFL5(KLON)      &
                            &,PQS5(KLON)        &
                            &,PDQS5(KLON)       ,PHUM5(KLON)    ,&
          &PQSAM5(KLON)      ,PCPTS5(KLON)      ,PWET5(KLON)    ,&
          &PRS5(KLON)

REAL_B ::      PAPHM1(KLON,KLEV+1)
REAL_B ::      PTSM1M(KLON)     ,&
          &PWSAM1M(KLON,KLEVS),&
          &PSRFL(KLON)      ,&
          &PWLMX(KLON)      ,PQS(KLON)        ,&
          &PWLMXI(KLON)     ,PDQS(KLON)       ,PHUM(KLON)       ,&
          &PQSAM(KLON)      ,PCPTS(KLON)      ,PWET(KLON)       ,&
          &PRS0(KLON)

!               Extra fields for trajectory storage
!               -----------------------------------

REAL_B ::      ZRSI55 (KLON)    , Z2S55 (KLON)    ,Z3S55 (KLON)     ,&
          &ZSRFL55(KLON)    , ZSOIL55 (KLON)  ,ZCOR55(KLON)     ,&
          &ZQS55  (KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: Z2S5, Z3S, Z3S5, ZA1, ZA2, ZA3, ZCOR, ZCOR5,&
          &ZRSI, ZRSI5, ZSOIL, ZSOIL5, ZSRFL, ZSRFL5, &
          &ZSRI, ZWROOT, ZWROOT5




!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


ZA1 = 0.19_JPRB
ZA2 = 1128._JPRB
ZA3 = 30.8_JPRB


!     ------------------------------------------------------------------

!          2.    PREPARE SURFACE BOUNDARY CONDITION
!                ------- ------- -------- ---------



!          2.1   COMPUTE FRACTIONAL SURFACE COVERAGES


DO JL = KIDIA, KFDIA

  PWLMXI(JL) = _ONE_/PWLMX(JL)
ENDDO

!------------------------------------------------------------------------

!              --------  TRAJECTORY COMPUTATIONS  --------

!------------------------------------------------------------------------

!*         2.2   SATURATION PARAMETERS,
!*               RELATIVE HUMIDITY OVER THE BARE LAND PART
!*               AND VIRTUAL TEMPERATURE AT THE SURFACE.


DO JL = KIDIA, KFDIA
  IF (PTSM1M5(JL) > RTT) THEN
    Z3S5 = EXP((R3LES*(PTSM1M5(JL)-RTT))/(PTSM1M5(JL)-R4LES))
    PQS5(JL) = (R2ES*Z3S5)/PAPHM15(JL,KLEV+1)
  ELSE
    Z3S5 = EXP((R3IES*(PTSM1M5(JL)-RTT))/(PTSM1M5(JL)-R4IES))
    PQS5(JL) = (R2ES*Z3S5)/PAPHM15(JL,KLEV+1)
  ENDIF
  ZCOR5 = _ONE_/(_ONE_-RETV*PQS5(JL))
  ZCOR55(JL)=ZCOR5
  ZQS55(JL)=PQS5(JL)
  PQS5(JL) = PQS5(JL)*ZCOR5
  IF (PTSM1M5(JL) > RTT) THEN
    PDQS5(JL) = (R5LES*PQS5(JL)*ZCOR5)/(PTSM1M5(JL)-R4LES)**2
  ELSE
    PDQS5(JL) = (R5IES*PQS5(JL)*ZCOR5)/(PTSM1M5(JL)-R4IES)**2
  ENDIF
  PHUM5(JL) = _HALF_*(_ONE_-COS(RQWSBCR*PWSAM1M5(JL,1)))
  IF (.NOT.LDLAND(JL)) THEN
    PQSAM5(JL) = PQS5(JL)
  ENDIF
  PCPTS5(JL) = RCPD*PTSM1M5(JL)*(_ONE_+RVTMP2*PQSAM5(JL))
ENDDO

!*         2.3   DEFINITION OF THE STOMATAL RESISTANCE


DO JL = KIDIA, KFDIA
  ZWROOT5 = RVROOTSA(1,2)*PWSAM1M5(JL,1)+&
   &RVROOTSA(2,2)*PWSAM1M5(JL,2)+&
   &RVROOTSA(3,2)*PWSAM1M5(JL,3)+&
   &RVROOTSA(4,2)*PWSAM1M5(JL,4)
  Z2S5 = RQWEVAP*(ZWROOT5-RWPWP)
  Z2S55(JL) = Z2S5
  IF (Z2S5 > _ONE_) THEN
    Z3S5 = _ONE_
  ELSE
    Z3S5 = RQWEVAP*(ZWROOT5-RWPWP)
  ENDIF
  Z3S55(JL) = Z3S5
  IF (RCEPSW >= Z3S5) THEN
    ZSOIL5 = RCEPSW
  ELSE
    ZSOIL5 = Z3S5
  ENDIF
  ZSOIL55(JL) = ZSOIL5
  IF (REPSR >= (RVRAD*PSRFL5(JL))) THEN
    ZSRFL5 = REPSR
  ELSE
    ZSRFL5 = RVRAD*PSRFL5(JL)
  ENDIF
  ZSRFL55(JL) = ZSRFL5
  ZRSI5=_ONE_-ZA1*LOG((ZA2+ZSRFL5)/(ZA3+ZSRFL5))
  ZRSI55 (JL) = ZRSI5
  PRS5(JL) = (RCVC/RVLT)*_ONE_/ZRSI5
  IF (PQM15(JL,KLEV) > PQS5(JL)) THEN
    PWET5(JL) = _ZERO_
  ELSE
    PWET5(JL) = PRS5(JL)/ZSOIL5
  ENDIF
ENDDO
!------------------------------------------------------------------------

!                --------  ADJOINT COMPUTATIONS  --------

!------------------------------------------------------------------------

!*                           INITIALISATIONS
!                            ---------------

ZSOIL  = _ZERO_
ZRSI   = _ZERO_
ZSRFL  = _ZERO_
Z3S    = _ZERO_
ZWROOT = _ZERO_
ZCOR   = _ZERO_

!*         2.3   DEFINITION OF THE STOMATAL RESISTANCE


DO JL = KIDIA, KFDIA
  IF (PQM15(JL,KLEV) > PQS5(JL)) THEN
    PWET(JL) = _ZERO_
  ELSE
    PRS0 (JL)  = PRS0 (JL) + PWET(JL)/ZSOIL55(JL)
    ZSOIL     = ZSOIL - PWET(JL)*PRS5(JL)/ZSOIL55(JL)**2
    PWET (JL) = _ZERO_
  ENDIF
  ZRSI = ZRSI - PRS0(JL)*(RCVC/RVLT)/ZRSI55(JL)**2
  PRS0 (JL) =_ZERO_
  ZSRFL = ZSRFL + ZRSI*ZA1*(ZA2-ZA3)/((ZA2+ZSRFL55(JL))*(ZA3+ZSRFL55(JL)))
  ZSRI = _ZERO_
  IF (REPSR >= (RVRAD*PSRFL5(JL))) THEN
    ZSRFL = _ZERO_
  ELSE
    PSRFL (JL) = PSRFL (JL)  + RVRAD* ZSRFL
    ZSRFL = _ZERO_
  ENDIF
  IF (RCEPSW >= Z3S55(JL)) THEN
    ZSOIL = _ZERO_
  ELSE
    Z3S = Z3S + ZSOIL
    ZSOIL = _ZERO_
  ENDIF
  IF (Z2S55(JL) > _ONE_) THEN
    Z3S  = _ZERO_
  ELSE
    ZWROOT = ZWROOT + Z3S*RQWEVAP
    Z3S  = _ZERO_
  ENDIF
  PWSAM1M (JL,1) = PWSAM1M (JL,1) + RVROOTSA(1,2)*ZWROOT
  PWSAM1M (JL,2) = PWSAM1M (JL,2) + RVROOTSA(2,2)*ZWROOT
  PWSAM1M (JL,3) = PWSAM1M (JL,3) + RVROOTSA(3,2)*ZWROOT
  PWSAM1M (JL,4) = PWSAM1M (JL,4) + RVROOTSA(4,2)*ZWROOT
  ZWROOT = _ZERO_
ENDDO

!*         2.2   SATURATION PARAMETERS,
!*               RELATIVE HUMIDITY OVER THE BARE LAND PART
!*               AND VIRTUAL TEMPERATURE AT THE SURFACE.


DO JL = KIDIA, KFDIA
  PTSM1M(JL) = PTSM1M(JL) + PCPTS(JL)*RCPD*(_ONE_+RVTMP2*PQSAM5(JL))
  PQSAM (JL) = PQSAM (JL) + PCPTS(JL)*RCPD*PTSM1M5(JL)*RVTMP2
  PCPTS(JL)  = _ZERO_
  IF (.NOT.LDLAND(JL)) THEN
    PQS (JL) = PQS (JL) + PQSAM(JL)
    PQSAM(JL) = _ZERO_
  ENDIF
  PWSAM1M(JL,1) = PWSAM1M(JL,1) + _HALF_*PHUM(JL)*RQWSBCR*&
   &SIN(RQWSBCR*PWSAM1M5(JL,1))
  PHUM(JL) = _ZERO_
  IF (PTSM1M5(JL) > RTT) THEN
    PQS(JL) = PQS(JL) + PDQS(JL)*R5LES*ZCOR55(JL)/(PTSM1M5(JL)-R4LES)**2
    ZCOR  = ZCOR + PDQS(JL)*R5LES*PQS5(JL)/(PTSM1M5(JL)-R4LES)**2
    PTSM1M(JL) = PTSM1M(JL) - _TWO_*PDQS(JL)*R5LES*PQS5(JL)*&
     &ZCOR55(JL)/(PTSM1M5(JL)-R4LES)**3 
    PDQS(JL) = _ZERO_
  ELSE
    PQS(JL) = PQS(JL) + PDQS(JL)*R5IES*ZCOR55(JL)/(PTSM1M5(JL)-R4IES)**2
    ZCOR  = ZCOR + PDQS(JL)*R5IES*PQS5(JL)/(PTSM1M5(JL)-R4IES)**2
    PTSM1M(JL) = PTSM1M(JL) - _TWO_*PDQS(JL)*R5IES*PQS5(JL)*&
     &ZCOR55(JL)/(PTSM1M5(JL)-R4IES)**3 
    PDQS(JL) = _ZERO_
  ENDIF
  ZCOR = ZCOR + PQS(JL)*ZQS55(JL)
  PQS (JL) = PQS (JL)*ZCOR55(JL)
  PQS (JL) = PQS (JL) + ZCOR*RETV/(_ONE_-RETV*ZQS55(JL))**2
  ZCOR = _ZERO_
  IF (PTSM1M5(JL) > RTT) THEN
    Z3S5 = EXP((R3LES*(PTSM1M5(JL)-RTT))/(PTSM1M5(JL)-R4LES))
    Z3S = Z3S + R2ES*PQS(JL)/PAPHM15(JL,KLEV+1)
    PAPHM1 (JL,KLEV+1) = PAPHM1 (JL,KLEV+1) - R2ES*Z3S5*PQS(JL)/&
     &PAPHM15(JL,KLEV+1)**2
    PQS (JL) = _ZERO_
    PTSM1M (JL) = PTSM1M (JL) + Z3S*R3LES*(RTT-R4LES)/&
     &(PTSM1M5(JL)-R4LES)**2*Z3S5
    Z3S = _ZERO_
  ELSE
    Z3S5 = EXP((R3IES*(PTSM1M5(JL)-RTT))/(PTSM1M5(JL)-R4IES))
    Z3S = Z3S + R2ES*PQS(JL)/PAPHM15(JL,KLEV+1)
    PAPHM1 (JL,KLEV+1) = PAPHM1 (JL,KLEV+1) - R2ES*Z3S5*PQS(JL)/&
     &PAPHM15(JL,KLEV+1)**2
    PQS (JL) = _ZERO_
    PTSM1M (JL) = PTSM1M (JL) + Z3S*R3IES*(RTT-R4IES)/&
     &(PTSM1M5(JL)-R4IES)**2*Z3S5
    Z3S = _ZERO_
  ENDIF
ENDDO

RETURN
END SUBROUTINE VDFSURFAD




