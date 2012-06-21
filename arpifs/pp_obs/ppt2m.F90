SUBROUTINE PPT2M(&
                 &KPROMA,KIDIA,KFDIA,KFLEV,PINTH,&
                 &PQ,PAPHI,&
                 &PCPTGZ,PCPTS,&
                 &PRI,PBN,PBH,&
                 &PT2M)

!**** *PPT2M* - POST-PROCESSED 2 METRES TEMPERATURE

!     PURPOSE
!     -------
!          COMPUTE FROM THE MODEL VALUES AT THE OBSERVATION
!          POINT THE TEMPERATURE AT 2 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPT2M(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               ZQF5(1,NFLEVG),ZAPHI(1,NFLEVG),
!     I               PCPTGZ,PCPTS,
!     I               ZRI,ZBN,ZBH,
!     O               PT2M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.                   (INPUT-C)
!        KIDIA             - INDEX OF START POINT                    (INPUT-C)
!        KFDIA             - INDEX OF END   POINT                    (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS         (INPUT-C)
!        PQ(KPROMA)        - SPECIFIC HUMIDITY               Kg/Kg   (INPUT)
!        PAPHI(KPROMA)     - GEOPOTENTIAL MODEL LEVELS     M**2/S**2 (INPUT)
!        PCPTGZ(KPROMA)    - STATIC ENERGY LOWER LEVEL     M**2/S**2 (INPUT)
!        PCPTS(KPROMA)     - STATIC ENERGY AT THE SURFACE  M**2/S**2 (INPUT)
!        PRI(KPROMA)       - RICHARSON NUMBER                        (OUTPUT)
!        PBN(KPROMA)       - NEUTRAL COEFFICIENT                     (OUTPUT)
!        PBH(KPROMA)       - HEAT COEFFICIENT                        (OUTPUT)
!        PT2M(KPROMA)      - POST-PROCESSED TEMPERATUE               (OUTPUT)   TPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 92-05-22
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!        E. Andersson 97-04-10  Change back from 15m to 2m.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RCPD
USE YOETHF   , ONLY : RVTMP2



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLEV
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

REAL_B :: PQ(KPROMA)
REAL_B :: PAPHI(KPROMA)
REAL_B :: PCPTGZ(KPROMA)
REAL_B :: PCPTS(KPROMA)
REAL_B :: PRI(KPROMA)
REAL_B :: PBN(KPROMA)
REAL_B :: PBH(KPROMA)
REAL_B :: PT2M(KPROMA)
REAL_B :: PINTH(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCBN, ZCBS, ZCBU, ZH2M, ZRAT, ZRED


!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------
!     ZHTQ=2.*RG
!     ZHTQ=PINTH

!     2.    POST-PROCESSED TEMPERATURE

DO JL=KIDIA,KFDIA
!       ZRAT=ZHTQ/PAPHI(JL)
  ZRAT=PINTH(JL)/PAPHI(JL)
  ZCBN=LOG(_ONE_+(EXP(PBN(JL))-_ONE_)*ZRAT)
  ZCBS=-(PBN(JL)-PBH(JL))*ZRAT
  ZCBU=-LOG(_ONE_+(EXP(PBN(JL)-PBH(JL))-_ONE_)*ZRAT)
  IF(PRI(JL) >= _ZERO_) THEN
    ZRED=(ZCBN+ZCBS)/PBH(JL)
  ELSE
    ZRED=(ZCBN+ZCBU)/PBH(JL)
  ENDIF
  ZH2M=PCPTS(JL)+ZRED*(PCPTGZ(JL)-PCPTS(JL))
!       PT2M(JL)=(ZH2M-ZHTQ)/(RCPD*(1.+RVTMP2*PQ(JL)))
  PT2M(JL)=(ZH2M-PINTH(JL))/(RCPD*(_ONE_+RVTMP2*PQ(JL)))
ENDDO

!     ----------------------------------------------------------

RETURN
END SUBROUTINE PPT2M
