SUBROUTINE VDFEVAP(KIDIA,KFDIA,KLON,KLEV,&
                   &LDLAND,PTMST ,&
                   &PTM1  ,PQM1  ,PAPHM1,&
                   &PTSM1M,PVGRAT,PCVS  ,PCVW ,&
                   &PQS   ,PCFQ  ,PHUM  ,PWET ,&
                   &PCPTS ,PCSAT ,PCAIR )
!     ------------------------------------------------------------------

!**   *VDFEVAP* - COMPUTE EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY


!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18/01/90.

!     OBUKHOV-L UPDATE      ACMB          26/03/90.
!     (MAINLY TECHNICAL; TO MAKE CODE MORE READABLE)

!     PURPOSE
!     -------

!     COMPUTE EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY

!     INTERFACE
!     ---------

!     *VDFEVAP* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND


!     INPUT PARAMETERS (REAL):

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
!                    (SURFACE LAYER ON;Y)
!     *PHUM*         RELATIVE HUMIDITY OVER BARE SOIL
!     *PWET*         STOMATAL RESISTANCE

!     OUTPUT PARAMETERS (REAL):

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

LOGICAL   LDLAND(KLON)
REAL_B ::      PTM1(KLON,KLEV),PQM1(KLON,KLEV),PAPHM1(KLON,KLEV+1)
REAL_B ::      PTSM1M(KLON)    ,PVGRAT(KLON)    ,PCVS(KLON)         ,&
          &PCVW(KLON)      ,PQS(KLON)
REAL_B ::      PCFQ(KLON)
REAL_B ::      PHUM(KLON)      ,PWET(KLON)      ,PCPTS(KLON)     ,&
          &PCSAT(KLON)     ,PCAIR(KLON)

!*    LOCAL STORAGE
!     ----- -------

LOGICAL LO

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCONS, ZCONS12, ZFR12, ZFR3, ZFR34, ZFR4, ZZWET




!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


ZCONS12=RVDIFTS*PTMST*RG/RD

!     ------------------------------------------------------------------

!          2.    COMPUTE EQUIVALENT EFFICIENCY FOR EVAPORATION
!                ------- ---------- ---------- --- -----------


DO JL=KIDIA,KFDIA
  IF (LDLAND(JL) .AND. PQM1(JL,KLEV)  <=  PQS(JL)) THEN
    ZCONS=ZCONS12*PAPHM1(JL,KLEV+1)/&
     &(PTM1(JL,KLEV)*(_ONE_+RETV*PQM1(JL,KLEV)))
    ZZWET=PWET(JL)/ZCONS

!             COMPUTE SURFACE FRACTIONS:
!             ZFR12: SNOW+WET SKIN   ; FLUX PROP. TO (QS-Q1)
!             ZFR3 : DRY VEGETATION  ; FLUX PROP. TO (QS-Q1)/(1+CQ*U*R)
!             ZFR4 : BARE SOIL       ; FLUX PROP. TO (H*QS-Q1) (IF POS.)

    ZFR12 = PCVS(JL)+(_ONE_-PCVS(JL))*PCVW(JL)
    ZFR34 = (_ONE_-PCVS(JL))*(_ONE_-PCVW(JL))
    ZFR3  = ZFR34*PVGRAT(JL)
    ZFR4 =  ZFR34*(_ONE_-PVGRAT(JL))
    IF ( PHUM(JL) <= PQM1(JL,KLEV)/PQS(JL) ) THEN
      PCSAT(JL)=ZFR12 + ZFR3/(_ONE_+PCFQ(JL)*ZZWET)
      PCAIR(JL)=ZFR12 + ZFR3/(_ONE_+PCFQ(JL)*ZZWET)
    ELSE
      PCSAT(JL)=ZFR12 + ZFR3/(_ONE_+PCFQ(JL)*ZZWET) + ZFR4*PHUM(JL)
      PCAIR(JL)=ZFR12 + ZFR3/(_ONE_+PCFQ(JL)*ZZWET) + ZFR4
    ENDIF

  ELSE
    PCSAT(JL)=_ONE_
    PCAIR(JL)=_ONE_
  ENDIF
  PCPTS(JL)=PTSM1M(JL)*RCPD*(_ONE_+RVTMP2*&
   &(PCSAT(JL)*PQS(JL)+(_ONE_-PCAIR(JL))*PQM1(JL,KLEV)))
ENDDO

RETURN
END SUBROUTINE VDFEVAP
