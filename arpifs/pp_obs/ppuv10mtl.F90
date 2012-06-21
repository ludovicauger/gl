SUBROUTINE PPUV10MTL(&
                  &KPROMA,KIDIA,KFDIA,KFLEV,&
                  &PUB5,PVB5,PAPHI5,&
                  &PUB,PVB,PAPHI,&
                  &PRI5,PBN5,PBM5,&
                  &PBN,PBM,&
                  &PU10M,PV10M)

!**** *PPUV10MTL* - TANGENT LINEAR OF POST-PROCESSED 10 METRES WIND

!     PURPOSE
!     -------
!          COMPUTE THE TANGENT LINEAR OF THE WIND
!          AT 10 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPUV10MTL(
!     C                 KPROMA,KIDIA,KFDIA,NFLEVG,
!     R                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
!     I                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
!     R                 PRI5,PBN5,ZBM5,
!     I                 PBN,PBM,
!     O                 PU10M,PV10M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.           (INPUT-C)
!        KIDIA                     - INDEX OF START POINT            (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT            (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS (INPUT-C)
!        PAPHI(KPROMA)             - GEOPOTENTIAL LOWER MODEL
!                                    LEVEL                           (INPUT)
!        PUB(KPROMA)               - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                           (INPUT)
!        PVB(KPROMA)               - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                           (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                (OUTPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT             (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT            (OUTPUT)
!        PU10M(KPROMA)             - POST-PROCESSED U-COMPONENT      (OUTPUT)
!        PV10M(KPROMA)             - POST-PROCESSED V-COMPONENT      (OUTPUT)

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
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,R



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

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCBN, ZCBN5, ZCBS, ZCBS5, ZCBU, ZCBU5, ZHUV,&
          &ZRAT, ZRAT5, ZRED, ZRED5



!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------


ZHUV=10._JPRB*RG

!*         2.      WIND INTERPOLATION.
!                  -------------------
DO JL=KIDIA,KFDIA
  IF (ZHUV < PAPHI5(JL)) THEN
    ZRAT5=ZHUV/PAPHI5(JL)
    ZCBN5=LOG(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)
    ZCBS5=-(PBN5(JL)-PBM5(JL))*ZRAT5
    ZCBU5=-LOG(_ONE_+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT5)
    IF(PRI5(JL) >= _ZERO_) THEN
      ZRED5=(ZCBN5+ZCBS5)/PBM5(JL)
    ELSE
      ZRED5=(ZCBN5+ZCBU5)/PBM5(JL)
    ENDIF

    ZRAT=-ZHUV/PAPHI5(JL)**2*PAPHI(JL)
    ZCBN=_ONE_/(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)*&
     &( EXP(PBN5(JL))*ZRAT5*PBN(JL)&
     &+(EXP(PBN5(JL))-_ONE_)*ZRAT )
    ZCBS=-(PBN(JL)-PBM(JL))*ZRAT5-(PBN5(JL)-PBM5(JL))*ZRAT
    ZCBU=-_ONE_/(_ONE_+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT5)*&
     &(  EXP(PBN5(JL)-PBM5(JL))*ZRAT5*(PBN(JL)-PBM(JL))&
     &+(EXP(PBN5(JL)-PBM5(JL))-_ONE_)*ZRAT )
    IF(PRI5(JL) >= _ZERO_) THEN
      ZRED=(ZCBN+ZCBS)/PBM5(JL)-(ZCBN5+ZCBS5)/PBM5(JL)**2*PBM(JL)
    ELSE
      ZRED=(ZCBN+ZCBU)/PBM5(JL)-(ZCBN5+ZCBU5)/PBM5(JL)**2*PBM(JL)
    ENDIF
    PU10M(JL)=ZRED5*PUB(JL)+PUB5(JL)*ZRED
    PV10M(JL)=ZRED5*PVB(JL)+PVB5(JL)*ZRED
  ELSE
    PU10M(JL)=PUB(JL)
    PV10M(JL)=PVB(JL)
  ENDIF
ENDDO

!     -----------------------------------------------------------

RETURN
END SUBROUTINE PPUV10MTL
