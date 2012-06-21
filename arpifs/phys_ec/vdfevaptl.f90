SUBROUTINE VDFEVAPTL (KIDIA,KFDIA,KLON,KLEV,&
                      &LDLAND, PTMST ,&
                      &PTM15 , PQM15 , PAPHM15, PTSM1M5,&
                      &PVGRAT, PCVS5 , PCVW5  , PQS5,&
                      &PCFQ5 , PHUM5 , PWET5  , PCPTS5, &
                      &PCSAT5, PCAIR5, &
                      &PTM1  , PQM1  , PAPHM1 , PTSM1M, &
                      &PCVS  , PCVW  , PQS, &
                      &PCFQ  , PHUM  , PWET   , PCPTS,&
                      &PCSAT , PCAIR)
!     ------------------------------------------------------------------

!**   *VDFEVAPTL* - COMPUTE EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY
!                   (Tangent linear)

!     J.F. MAHFOUF          E.C.M.W.F.    02/10/95

!     adapted from

!     A.C.M. BELJAARS       E.C.M.W.F.    18/01/90.

!     OBUKHOV-L UPDATE      ACMB          26/03/90.
!     (MAINLY TECHNICAL; TO MAKE CODE MORE READABLE)

!     PURPOSE
!     -------

!     COMPUTE EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY

!     INTERFACE
!     ---------

!     *VDFEVAPTL* IS CALLED BY *VDFMAINTL*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND


!     INPUT PARAMETERS (REAL):

!     *PTM15*        TEMPERATURE AT T-1                    (Trajectory)
!     *PQM15*        SPECIFIC HUMUDITY AT T-1              (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1                       (Trajectory)
!     *PTSM1M5*      SURFACE TEMPERATURE                   (Trajectory)
!     *PCVS5*        SNOW COVER (FRACTION)                 (Trajectory)
!     *PCVW5*        SKIN RESERVOIR COVER (FRACTION)       (Trajectory)
!     *PQS5*         SATURATION Q AT SURFACE               (Trajectory)
!     *PCFQ5*        PROP. TO EXCH. COEFF. FOR MOISTURE(C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)                  (Trajectory)
!     *PHUM5*        RELATIVE HUMIDITY OVER BARE SOIL      (Trajectory)
!     *PWET5*        STOMATAL RESISTANCE                   (Trajectory) 

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PTSM1M*       SURFACE TEMPERATURE
!     *PVGRAT*       VEGETATION RATIO
!     *PCVS*         SNOW COVER (FRACTION)
!     *PCVW*         SKIN RESERVOIR COVER (FRACTION)
!     *PQS*          SATURATION Q AT SURFACE
!     *PCFQ*         PROP. TO EXCH. COEFF. FOR MOISTURE(C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)
!     *PHUM*         RELATIVE HUMIDITY OVER BARE SOIL
!     *PWET*         STOMATAL RESISTANCE

!     OUTPUT PARAMETERS (REAL):

!     *PCPTS5*       DRY STATIC ENRGY AT SURFACE           (Trajectory)
!     *PCSAT5*       MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION          (Trajectory)
!     *PCAIR5*       MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION          (Trajectory)

!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOEVDF   , ONLY : RVDIFTS
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
USE YOETHF   , ONLY : RVTMP2


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON

!     DUMMY REAL SCALARS
REAL_B :: PTMST

LOGICAL LDLAND(KLON)
REAL_B ::      PTM15(KLON,KLEV),PQM15(KLON,KLEV),PAPHM15(KLON,KLEV+1)
REAL_B ::      PTSM1M5(KLON)                    ,PCVS5(KLON)         ,&
          &PCVW5(KLON)      ,PQS5(KLON)
REAL_B ::      PCFQ5(KLON)
REAL_B ::      PHUM5(KLON)      ,PWET5(KLON)      ,PCPTS5(KLON)     ,&
          &PCSAT5(KLON)     ,PCAIR5(KLON)

REAL_B ::      PTM1(KLON,KLEV),PQM1(KLON,KLEV),PAPHM1(KLON,KLEV+1)
REAL_B ::      PTSM1M(KLON)    ,PVGRAT(KLON)    ,PCVS(KLON)         ,&
          &PCVW(KLON)      ,PQS(KLON)
REAL_B ::      PCFQ(KLON)
REAL_B ::      PHUM(KLON)      ,PWET(KLON)      ,PCPTS(KLON)     ,&
          &PCSAT(KLON)     ,PCAIR(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: Z1S, Z1S5, ZCONS, ZCONS12, ZCONS5, ZFR12,&
          &ZFR125, ZFR3, ZFR34, ZFR345, ZFR35, ZFR4, &
          &ZFR45, ZZWET, ZZWET5



!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


ZCONS12 = (RVDIFTS*PTMST*RG)/RD

!     ------------------------------------------------------------------

!          2.    COMPUTE EQUIVALENT EFFICIENCY FOR EVAPORATION
!                ------- ---------- ---------- --- -----------


DO JL = KIDIA, KFDIA
  IF (LDLAND(JL).AND.PQM15(JL,KLEV) <= PQS5(JL)) THEN
    ZCONS  =  ZCONS12*PAPHM1 (JL,KLEV+1)/&
     &(PTM15(JL,KLEV)   *(_ONE_+RETV*PQM15(JL,KLEV)))-&
     &ZCONS12*PAPHM15(JL,KLEV+1)*PTM1(JL,KLEV)/&
     &(PTM15(JL,KLEV)**2*(_ONE_+RETV*PQM15(JL,KLEV)))-&
     &ZCONS12*PAPHM15(JL,KLEV+1)*RETV*PQM1(JL,KLEV)/&
     &(PTM15(JL,KLEV)*(_ONE_+RETV*PQM15(JL,KLEV))**2)
    ZCONS5 =  ZCONS12*PAPHM15(JL,KLEV+1)/&
     &(PTM15(JL,KLEV)*(_ONE_+RETV*PQM15(JL,KLEV)))
    ZZWET  = (PWET(JL)*ZCONS5-PWET5(JL)*ZCONS)/ZCONS5**2
    ZZWET5 =  PWET5(JL)/ZCONS5

!             COMPUTE SURFACE FRACTIONS:
!             ZFR12: SNOW+WET SKIN   ; FLUX PROP. TO (QS-Q1)
!             ZFR3 : DRY VEGETATION  ; FLUX PROP. TO (QS-Q1)/(1+CQ*U*R)
!             ZFR4 : BARE SOIL       ; FLUX PROP. TO (H*QS-Q1) (IF POS.)

    ZFR12  = PCVS (JL)+(_ONE_-PCVS5(JL))*PCVW (JL) -PCVS (JL) *PCVW5(JL)
    ZFR125 = PCVS5(JL)+(_ONE_-PCVS5(JL))*PCVW5(JL)
    ZFR34  =    -PCVS (JL) *(_ONE_-PCVW5(JL)) -&
     &(_ONE_-PCVS5(JL))*    PCVW (JL)
    ZFR345 = (_ONE_-PCVS5(JL))*(_ONE_-PCVW5(JL))
    ZFR3  = PVGRAT(JL)*ZFR34
    ZFR35 = PVGRAT(JL)*ZFR345
    ZFR4  = (_ONE_-PVGRAT(JL))*ZFR34
    ZFR45 = (_ONE_-PVGRAT(JL))*ZFR345
    IF (PHUM5(JL) <= PQM15(JL,KLEV)/PQS5(JL)) THEN
      PCSAT (JL) = ZFR12 +ZFR3 /(_ONE_+PCFQ5(JL)*ZZWET5) -&
       &ZFR35*PCFQ (JL)*ZZWET5/&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2 -&
       &ZFR35*PCFQ5(JL)*ZZWET /&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2
      PCSAT5(JL) = ZFR125+ZFR35/(_ONE_+PCFQ5(JL)*ZZWET5)
      PCAIR (JL) = ZFR12 +ZFR3 /(_ONE_+PCFQ5(JL)*ZZWET5) -&
       &ZFR35*PCFQ (JL)*ZZWET5/&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2 -&
       &ZFR35*PCFQ5(JL)*ZZWET /&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2
      PCAIR5(JL) = ZFR125+ZFR35/(_ONE_+PCFQ5(JL)*ZZWET5)
    ELSE
      PCSAT (JL) = ZFR12 +ZFR3 /(_ONE_+PCFQ5(JL)*ZZWET5)-&
       &ZFR35*PCFQ (JL)*ZZWET5/&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2 -&
       &ZFR35*PCFQ5(JL)*ZZWET /&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2 +&
       &ZFR4 *PHUM5(JL) +&
       &ZFR45*PHUM (JL) 
      PCSAT5(JL) = ZFR125+ZFR35/(_ONE_+PCFQ5(JL)*ZZWET5)+ZFR45*PHUM5(JL)
      PCAIR (JL) = ZFR12 +ZFR3 /(_ONE_+PCFQ5(JL)*ZZWET5)-&
       &ZFR35*PCFQ (JL)*ZZWET5/&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2 -&
       &ZFR35*PCFQ5(JL)*ZZWET /&
       &(_ONE_+PCFQ5(JL)*ZZWET5)**2 +&
       &ZFR4 
      PCAIR5(JL) = ZFR125+ZFR35/(_ONE_+PCFQ5(JL)*ZZWET5)+ZFR45
    ENDIF
  ELSE
    PCSAT (JL) = _ZERO_
    PCSAT5(JL) = _ONE_
    PCAIR (JL) = _ZERO_
    PCAIR5(JL) = _ONE_
  ENDIF
  Z1S  = RCPD*PTSM1M (JL)
  Z1S5 = RCPD*PTSM1M5(JL)
  PCPTS (JL) = Z1S *(_ONE_+RVTMP2*(PCSAT5(JL)*PQS5(JL)+&
   &(_ONE_-PCAIR5(JL))*PQM15(JL,KLEV))) +&
   &Z1S5*RVTMP2*(PCSAT (JL)*PQS5(JL)+&
   &PCSAT5(JL)*PQS (JL)+&
   &(_ONE_-PCAIR5(JL))*PQM1 (JL,KLEV)-&
   &PCAIR (JL) *PQM15(JL,KLEV))
  PCPTS5(JL) = Z1S5*(_ONE_+RVTMP2*(PCSAT5(JL)*PQS5(JL)+&
   &(_ONE_-PCAIR5(JL))*PQM15(JL,KLEV)))
ENDDO
RETURN
END SUBROUTINE VDFEVAPTL




