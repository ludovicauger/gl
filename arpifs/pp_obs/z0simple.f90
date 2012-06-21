SUBROUTINE Z0SIMPLE(KN,PW,PZZ0SC)

!**** Z0SIMPLE evaluates Z0 from fg lowest level wind speed

!     C.Gaffard           ECMWF           94-11-01      IFS

!     PURPOSE

!     Evaluate the roughness length over the sea using a simplified
!     physic from the 10m scat wind speed
!     (see rousea.F) This value will
!     be not changed during the minimisation, so no tl and no adjoint


!**   INTERFACE

!     KN        Number of data locations                      (Input)
!     PW        Wind speed  scat measurement(10m wind)        (Input)
!     PZ0SC     Roughness height                              (Output)

!**   METHOD

!     Compute the roughness lenght over the sea using an
!     approximation of the charnock formula in the neutral case
!     the drag coeffecient has been adaptated to the 10 meter level wind
!     observation :
!     C32 =a u32 +b
!     C10 not far to = a u10(1+3  eps)+(1+2 eps) where eps= 8.69 e10-2 at 2m/s
!     9.992 e10-2 at 7m/s,
!     0.1185 at 15m/s


!**   REFERENCES


#include "tsmbkind.h"

USE YOEVDF   , ONLY : RKAP


IMPLICIT NONE
INTEGER_M :: KN
REAL_B :: PW(KN), PZZ0SC(KN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: EPS1, EPS2, EpS3, Z10, ZA1, ZA2, ZA3, ZB2, ZB3, ZCD10M, ZW10M



!     1.1 Computational Constants
!     RKAP is the von Karman constant taken from common deck

ZA1=0.756_JPRB/1000._JPRB
ZA2=0.60_JPRB/1000._JPRB
ZA3=0.79_JPRB/1000._JPRB
ZB2=0.052_JPRB/1000._JPRB
ZB3=0.0358_JPRB/1000._JPRB
!     Correction to apply to the 32m drag coeff
EPS1= 8.69_JPRB/100._JPRB
EPS2= 9.92_JPRB/100._JPRB
EpS3= 11.85_JPRB/100._JPRB
!     Level
Z10=10._JPRB

!*    2. Calculate Roughness Lenghts.

DO J=1,KN
  ZW10M=PW(j)
  IF(ZW10M < 2.76014_JPRB) THEN
    ZCD10M=ZA1 * ( _ONE_ + _TWO_ * EPS1)
  ELSEIF(ZW10M >= 2.76014_JPRB .AND. ZW10M <= 10.54212_JPRB) THEN
    ZCD10M=ZA2 * ( _ONE_ + _TWO_ * EPS2 ) +&
     &ZB2 * ( _ONE_ + 3._JPRB * EPS2 ) * ZW10M
  ELSE
    ZCD10M=ZA3 * ( _ONE_ + _TWO_ * EPS3 ) +&
     &ZB3 * ( _ONE_ + 3._JPRB * EPS3 ) * ZW10M
  ENDIF
  PZZ0SC(J)=Z10 * EXP(-RKAP/SQRT(ZCD10M))
ENDDO

RETURN
END SUBROUTINE Z0SIMPLE
