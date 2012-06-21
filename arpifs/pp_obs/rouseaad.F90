SUBROUTINE ROUSEAAD(&
                  &KPROMA,KIDIA,KFDIA,KFLEV,&
                  &PAPHI5,PUB5,PVB5,PSLM5,&
                  &PAPHI,PUB,PVB,&
                  &PAZO)

!**** *ROUSEATL* - ADJOINT OF ROUSEATL

!     PURPOSE
!     -------
!          ADJOINT OF THE TANGENT LINEAR OF ROUSEA


!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA             - HORIZONTAL DIMENSION.                    (INPUT-C)
!        KIDIA              - INDEX OF START POINT                     (INPUT-C)
!        KFDIA              - INDEX OF END   POINT                     (INPUT-C)
!        KFLEV              - NUMBER OF INPUT PRESSURE LEVELS          (INPUT-C)
!        PAPHI5(KPROMA)     - GEOPOTENTIAL MODEL LEVELS     M**2/S**2  (INPUT)
!        PUB5(KPROMA)       - U-WIND COMPONENT                 M/S     (INPUT)
!        PVB5(KPROMA)       - V-WIND COMPONENT                 M/S     (INPUT)
!        PSLM5(KPROMA)      - SEA LAND MASK                            (INPUT)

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

!        ORIGINAL : 92-07-14
!        M.Hamrud : 95-09-15  Some cleaning
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG
USE YOEVDF   , ONLY : RKAP



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLEV
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

REAL_B :: PAPHI5(KPROMA)
REAL_B :: PAPHI(KPROMA)
REAL_B :: PUB5(KPROMA)
REAL_B :: PUB(KPROMA)
REAL_B :: PVB5(KPROMA)
REAL_B :: PVB(KPROMA)
REAL_B :: PSLM5(KPROMA)
REAL_B :: PAZO(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZA1, ZA2, ZA3, ZB2, ZB3, ZCDN, ZCDN5, ZNLEV, ZNLEV5, ZWIN, ZWIN5



!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------

!*    1.1    PHISICAL CONSTANTS

!*    1.2  *RKAP* IS THE VON KARMAN CONSTANT

!*    1.3     COMPUTATIONAL CONSTANTS.

ZA1=0.756_JPRB/1000.0_JPRB
ZA2=0.60_JPRB/1000.0_JPRB
ZA3=0.79_JPRB/1000.0_JPRB
ZB2=0.052_JPRB/1000.0_JPRB
ZB3=0.0358_JPRB/1000.0_JPRB

!*         2.     COMPUTATION OF THE ADJOINT

!*         2.1    INITIALIZE LOCAL VARIABLES


DO JL=KIDIA,KFDIA
  IF(PSLM5(JL) < _HALF_) THEN
    ZWIN5=SQRT(PUB5(JL)**2+PVB5(JL)**2)
    ZNLEV5=PAPHI5(JL)/RG
    IF(ZWIN5 < 3.0_JPRB) THEN
      ZCDN5=ZA1
    ELSEIF(ZWIN5 >= 3.0_JPRB.AND.ZWIN5 <= 11.7284_JPRB) THEN
      ZCDN5=ZA2+ZB2*ZWIN5
    ELSE
      ZCDN5=ZA3+ZB3*ZWIN5
    ENDIF
  ENDIF

  IF(PSLM5(JL) < _HALF_) THEN
    ZNLEV=_ZERO_
    ZCDN=_ZERO_
    ZWIN=_ZERO_
    ZNLEV=ZNLEV+EXP(-RKAP/SQRT(ZCDN5))*PAZO(JL)
    ZCDN=ZCDN+ZNLEV5*EXP(-RKAP/SQRT(ZCDN5))&
     &*RKAP/(ZCDN5*_TWO_*SQRT(ZCDN5))*PAZO(JL)
    IF(ZWIN5 < 3.0_JPRB) THEN
      ZWIN=ZWIN
    ELSEIF(ZWIN5 >= 3.0_JPRB.AND.ZWIN5 <= 11.7284_JPRB) THEN
      ZWIN=ZWIN+ZB2*ZCDN
    ELSE
      ZWIN=ZWIN+ZB3*ZCDN
    ENDIF
    PAPHI(JL)=PAPHI(JL)+ZNLEV/RG
    PUB(JL)=PUB(JL)+_ONE_/ZWIN5*PUB5(JL)*ZWIN
    PVB(JL)=PVB(JL)+_ONE_/ZWIN5*PVB5(JL)*ZWIN
  ENDIF
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE ROUSEAAD
