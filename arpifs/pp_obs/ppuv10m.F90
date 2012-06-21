SUBROUTINE PPUV10M(&
                  &KPROMA,KIDIA,KFDIA,KFLEV,PINTH,&
                  &PUB,PVB,PAPHI,&
                  &PRI,PBN,PBM,&
                  &PU10M,PV10M)

!**** *PPUV10M* - POST-PROCESSED 10 METRES WIND

!     PURPOSE
!     -------
!          COMPUTE FROM THE MODEL VALUES AT THE OBSERVATION
!          POINT THE TWO HORIZONTAL COMPONENTS OF THE WIND
!          AT 10 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPUV10M(
!     C                 KPROMA,KIDIA,KFDIA,KFLEV,PINTH,
!     I                 PUB,PVB,PAPHI,
!     I                 PRI,PBN,ZBM,
!     O                 PU10M,PV10M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INDEX OF START POINT              (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT              (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PINTH(KPROMA)             - INTERPOLATION HEIGHT              (INPUT)
!        PUB(KPROMA)               - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PVB(KPROMA)               - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PAPHI(KPROMA)             - POST-PROCESSED GEOPOTENTIAL
!                                    FIELD                             (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                  (OUTPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT               (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT              (OUTPUT)
!        PU10M(KPROMA)             - POST-PROCESSED U-COMPONENT      (OUTPUT)TPUT)
!        PV10M(KPROMA)             - POST-PROCESSED V-COMPONENT      (OUTPUT)TPUT)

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
!        ORIGINAL    : 92-05-22
!        L. Isaksen  : 96-02-20 NFLEV --> NFLEVG
!        M.HAMRUD    : 98-10-26 Security if lowest model level below 10m
!        D.VASILJEVIC: 99-02-08 Interpolation level passed as argument
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLEV
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

REAL_B :: PUB(KPROMA)
REAL_B :: PVB(KPROMA)
REAL_B :: PAPHI(KPROMA)
REAL_B :: PRI(KPROMA)
REAL_B :: PBN(KPROMA)
REAL_B :: PBM(KPROMA)
REAL_B :: PU10M(KPROMA)
REAL_B :: PV10M(KPROMA)
REAL_B :: PINTH(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCBN, ZCBS, ZCBU, ZRAT, ZRED


!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------


!     ZHUV=10.*RG

!*         2.      WIND INTERPOLATION.
!                  -------------------
DO JL=KIDIA,KFDIA
  IF (PINTH(JL) < PAPHI(JL)) THEN
    ZRAT=PINTH(JL)/PAPHI(JL)
    ZCBN=LOG(_ONE_+(EXP(PBN(JL))-_ONE_)*ZRAT)
    ZCBS=-(PBN(JL)-PBM(JL))*ZRAT
    ZCBU=-LOG(_ONE_+(EXP(PBN(JL)-PBM(JL))-_ONE_)*ZRAT)
    IF(PRI(JL) >= _ZERO_) THEN
      ZRED=(ZCBN+ZCBS)/PBM(JL)
    ELSE
      ZRED=(ZCBN+ZCBU)/PBM(JL)
    ENDIF
    PU10M(JL)=ZRED*PUB(JL)
    PV10M(JL)=ZRED*PVB(JL)
  ELSE
    PU10M(JL)=PUB(JL)
    PV10M(JL)=PVB(JL)
  ENDIF
ENDDO

!     -----------------------------------------------------------

RETURN
END SUBROUTINE PPUV10M
