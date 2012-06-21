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


      USE YOEVDF   , ONLY : RKAP

      INTEGER KN
      REAL PW(KN), PZZ0SC(KN)


!     1.1 Computational Constants
!     RKAP is the von Karman constant taken from common deck

      ZA1=0.756/1000.
      ZA2=0.60/1000.
      ZA3=0.79/1000.
      ZB2=0.052/1000.
      ZB3=0.0358/1000.
!     Correction to apply to the 32m drag coeff
      EPS1= 8.69/100.
      EPS2= 9.92/100.
      EpS3= 11.85/100.
!     Level
      Z10=10.

!*    2. Calculate Roughness Lenghts.

      DO J=1,KN
        ZW10M=PW(j)
        IF(ZW10M.LT.2.76014) THEN
          ZCD10M=ZA1 * ( 1. + 2. * EPS1)
        ELSEIF(ZW10M.GE.2.76014 .AND. ZW10M.LE.10.54212) THEN
          ZCD10M=ZA2 * ( 1. + 2. * EPS2 ) +
     &           ZB2 * ( 1. + 3. * EPS2 ) * ZW10M
        ELSE
          ZCD10M=ZA3 * ( 1. + 2. * EPS3 ) +
     &           ZB3 * ( 1. + 3. * EPS3 ) * ZW10M
        ENDIF
        PZZ0SC(J)=Z10 * EXP(-RKAP/SQRT(ZCD10M))
      ENDDO

      RETURN
      END SUBROUTINE Z0SIMPLE
