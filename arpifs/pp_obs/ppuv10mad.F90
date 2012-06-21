SUBROUTINE PPUV10MAD(&
                  &KPROMA,KIDIA,KFDIA,KFLEV,PINTH,&
                  &PUB5,PVB5,PAPHI5,&
                  &PUB,PVB,PAPHI,&
                  &PRI5,PBN5,PBM5,&
                  &PBN,PBM,&
                  &PU10M,PV10M)

!**** *PPUV10MAD* - ADJOINT OF TANGENT LINEAR OF POST-PROCESSED
!                   10 METRES WIND

!     PURPOSE
!     -------
!          COMPUTE THE ADJOINT OF TANGENT LINEAR OF THE WIND
!          AT 10 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPUV10MAD(
!     C                 KPROMA,KIDIA,KFDIA,KFLEV,PINTH,
!     I                 PUB5,PVB5,PAPHI5,
!     O                 PUB,PVB,PAPHI,
!     I                 PRI5,PBN5,PBM5,
!     O                 PBN,ZBM,
!     I                 PU10M,PV10M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INDEX OF START POINT              (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT              (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PINTH                     - INTERPOLATION HEIGHT              (INPUT)
!        PUB5                      - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PVB5                      - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PAPHI5                    - GEOPOTENTIAL LOWER MODE
!                                    LEVEL                             (INPUT)
!        PUB(KPROMA)               - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PVB(KPROMA)               - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PAPHI(KPROMA)             - GEOPOTENTIAL LOWER MODEL
!                                    LEVEL                             (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                  (OUTPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT               (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT              (OUTPUT)
!        PU10M(KPROMA)             - POST-PROCESSED U-COMPONENT      (OUTPUT)   T)
!        PV10M(KPROMA)             - POST-PROCESSED V-COMPONENT      (OUTPUT)   T)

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
!        ORIGINAL     : 92-05-22
!        M.Hamrud     : 95-09-25 Some cleaning, vectorization problems
!        L. Isaksen   : 96-02-20 NFLEV --> NFLEVG
!        D. VASILJEVIC: 99-02-08 INTRODUCTION OF INTERPOLATION HEIGHT
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMCST   , ONLY : RG



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLEV
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

REAL_B :: PUB5(KPROMA)
REAL_B :: PUB(KPROMA)
REAL_B :: PVB5(KPROMA)
REAL_B :: PVB(KPROMA)
REAL_B :: PAPHI5(KPROMA)
REAL_B :: PAPHI(KPROMA)
REAL_B :: PRI5(KPROMA)
REAL_B :: PBN5(KPROMA)
REAL_B :: PBN(KPROMA)
REAL_B :: PBM5(KPROMA)
REAL_B :: PBM(KPROMA)
REAL_B :: PU10M(KPROMA)
REAL_B :: PV10M(KPROMA)
REAL_B :: PINTH(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCBN, ZCBN5, ZCBS, ZCBS5, ZCBU, ZCBU5, ZRAT, ZRAT5, ZRED, ZRED5



!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------


!     ZHUV=10.*RG


!*         2.      ADJOINT COMPUTATION
!                  -------------------
DO JL=KIDIA,KFDIA
  IF (PINTH(JL) < PAPHI5(JL)) THEN
    ZRAT5=PINTH(JL)/PAPHI5(JL)
    ZCBN5=LOG(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)
    ZCBS5=-(PBN5(JL)-PBM5(JL))*ZRAT5
    ZCBU5=-LOG(_ONE_+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT5)
    IF(PRI5(JL) >= _ZERO_) THEN
      ZRED5=(ZCBN5+ZCBS5)/PBM5(JL)
    ELSE
      ZRED5=(ZCBN5+ZCBU5)/PBM5(JL)
    ENDIF

    ZRED=_ZERO_
    ZCBN=_ZERO_
    ZCBS=_ZERO_
    ZCBU=_ZERO_
    ZRAT=_ZERO_
    PVB(JL)=PVB(JL)+ZRED5*PV10M(JL)
    ZRED=ZRED+PVB5(JL)*PV10M(JL)
    PUB(JL)=PUB(JL)+ZRED5*PU10M(JL)
    ZRED=ZRED+PUB5(JL)*PU10M(JL)
    IF(PRI5(JL) >= _ZERO_) THEN
      ZCBN=ZCBN+_ONE_/PBM5(JL)*ZRED
      ZCBS=ZCBS+_ONE_/PBM5(JL)*ZRED
      PBM(JL)=PBM(JL)-(ZCBN5+ZCBS5)/PBM5(JL)**2*ZRED
    ELSE
      ZCBN=ZCBN+_ONE_/PBM5(JL)*ZRED
      ZCBU=ZCBU+_ONE_/PBM5(JL)*ZRED
      PBM(JL)=PBM(JL)-(ZCBN5+ZCBU5)/PBM5(JL)**2*ZRED
    ENDIF
    PBN(JL)=PBN(JL)-_ONE_/(_ONE_+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT5)*&
     &EXP(PBN5(JL)-PBM5(JL))*ZRAT5*ZCBU
    PBM(JL)=PBM(JL)+_ONE_/(_ONE_+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT5)*&
     &EXP(PBN5(JL)-PBM5(JL))*ZRAT5*ZCBU
    ZRAT=ZRAT-_ONE_/(_ONE_+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT5)*&
     &(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZCBU
    PBN(JL)=PBN(JL)-ZRAT5*ZCBS
    PBM(JL)=PBM(JL)+ZRAT5*ZCBS
    ZRAT=ZRAT-(PBN5(JL)-PBM5(JL))*ZCBS
    PBN(JL)=PBN(JL)+_ONE_/(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)*&
     &EXP(PBN5(JL))*ZRAT5*ZCBN
    ZRAT=ZRAT+_ONE_/(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)*&
     &(EXP(PBN5(JL))-_ONE_)*ZCBN
    PAPHI(JL)=PAPHI(JL)-PINTH(JL)/PAPHI5(JL)**2*ZRAT
  ELSE
    PUB(JL)=PUB(JL)+PU10M(JL)
    PVB(JL)=PVB(JL)+PV10M(JL)
  ENDIF
  PU10M(JL)=_ZERO_
  PV10M(JL)=_ZERO_
ENDDO

!     -----------------------------------------------------------

RETURN
END SUBROUTINE PPUV10MAD




