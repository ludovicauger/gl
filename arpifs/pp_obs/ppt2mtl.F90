SUBROUTINE PPT2MTL(&
                 &KPROMA,KIDIA,KFDIA,KFLEV,PINTH,&
                 &PQ5,PAPHI5,&
                 &PQ,PAPHI,&
                 &PCPTGZ5,PCPTS5,&
                 &PCPTGZ,PCPTS,&
                 &PRI5,PBN5,PBH5,&
                 &PBN,PBH,&
                 &PT2M)

!**** *PPT2MTL* - TANGENT LINEAR OF 2 METRES TEMPERATURE

!     PURPOSE
!     -------
!          COMPUTE THE TANGENT LINEAR OF THE INTERPOLATED
!          TEMPERATURE AT 2 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPT2MTL(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
!     I               PQF(1,NFLEVG),PAPHI(1,NFLEVG),
!     I               PCPTGZ5,PCPTS5,
!     I               PCPTGZ,PCPTS,
!     I               PRI5,PBN5,PBH5,
!     I               PBN,PBH,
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

REAL_B :: PQ5(KPROMA)
REAL_B :: PQ(KPROMA)
REAL_B :: PAPHI5(KPROMA)
REAL_B :: PAPHI(KPROMA)
REAL_B :: PCPTGZ5(KPROMA)
REAL_B :: PCPTGZ(KPROMA)
REAL_B :: PCPTS5(KPROMA)
REAL_B :: PCPTS(KPROMA)
REAL_B :: PRI5(KPROMA)
REAL_B :: PBN5(KPROMA)
REAL_B :: PBN(KPROMA)
REAL_B :: PBH5(KPROMA)
REAL_B :: PBH(KPROMA)
REAL_B :: PT2M(KPROMA)
REAL_B :: PINTH(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCBN, ZCBN5, ZCBS, ZCBS5, ZCBU, ZCBU5, ZH2M,&
          &ZH2M5, ZRAT, ZRAT5, ZRED, ZRED5


!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------
!     ZHTQ=2.*RG


!     2.    TANGENT LINEAR COMPUTATION

DO JL=KIDIA,KFDIA
!       ZRAT5=ZHTQ/PAPHI5(JL)
  ZRAT5=PINTH(JL)/PAPHI5(JL)
  ZCBN5=LOG(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)
  ZCBS5=-(PBN5(JL)-PBH5(JL))*ZRAT5
  ZCBU5=-LOG(_ONE_+(EXP(PBN5(JL)-PBH5(JL))-_ONE_)*ZRAT5)
  IF(PRI5(JL) >= _ZERO_) THEN
    ZRED5=(ZCBN5+ZCBS5)/PBH5(JL)
  ELSE
    ZRED5=(ZCBN5+ZCBU5)/PBH5(JL)
  ENDIF
  ZH2M5=PCPTS5(JL)+ZRED5*(PCPTGZ5(JL)-PCPTS5(JL))
!       ZRAT=-ZHTQ/PAPHI5(JL)**2*PAPHI(JL)
  ZRAT=-PINTH(JL)/PAPHI5(JL)**2*PAPHI(JL)
  ZCBN=_ONE_/(_ONE_+(EXP(PBN5(JL))-_ONE_)*ZRAT5)*&
   &( EXP(PBN5(JL))*ZRAT5*PBN(JL)&
   &+(EXP(PBN5(JL))-_ONE_)*ZRAT )
  ZCBS=-(PBN(JL)-PBH(JL))*ZRAT5-(PBN5(JL)-PBH5(JL))*ZRAT
  ZCBU=-_ONE_/(_ONE_+(EXP(PBN5(JL)-PBH5(JL))-_ONE_)*ZRAT5)*&
   &( EXP(PBN5(JL)-PBH5(JL))*ZRAT5*(PBN(JL)-PBH(JL))&
   &+(EXP(PBN5(JL)-PBH5(JL))-_ONE_)*ZRAT )
  IF(PRI5(JL) >= _ZERO_) THEN
    ZRED=_ONE_/PBH5(JL)*(ZCBN+ZCBS)-(ZCBN5+ZCBS5)/PBH5(JL)**2*PBH(JL)
  ELSE
    ZRED=_ONE_/PBH5(JL)*(ZCBN+ZCBU)-(ZCBN5+ZCBU5)/PBH5(JL)**2*PBH(JL)
  ENDIF
  ZH2M=(_ONE_-ZRED5)*PCPTS(JL)+ZRED5*PCPTGZ(JL)+(PCPTGZ5(JL)-PCPTS5(JL))*ZRED
!       PT2M(JL)=1./(RCPD*(1.+RVTMP2*PQ5(JL)))*ZH2M
!    &          -(ZH2M5-ZHTQ)/(RCPD*(1.+RVTMP2*PQ5(JL))**2)
!    &          *RVTMP2*PQ(JL)
  PT2M(JL)=_ONE_/(RCPD*(_ONE_+RVTMP2*PQ5(JL)))*ZH2M &
   &-(ZH2M5-PINTH(JL))/(RCPD*(_ONE_+RVTMP2*PQ5(JL))**2)&
   &*RVTMP2*PQ(JL)
ENDDO

!     ----------------------------------------------------------

RETURN
END SUBROUTINE PPT2MTL
