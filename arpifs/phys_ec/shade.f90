      FUNCTION SHADE(PHI,SIGMA)

!***  DETERMINE SHADOW FACTOR BY WAVES


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     PHI            REAL         LOOK ANGLE
!     SIGMA          REAL         MEAN SQUARE SLOPE SEA SURFACE

!----------------------------------------------------------------------

      REAL SHADE

!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

      EPS = 0.000001
      PI  = 4.*ATAN(1.)
      V   = ABS(TAN(PHI))/(SQRT(2.)*SIGMA)

      SHADE = 2.*V/( V*(1. + ERF(V)) + EXP(-V**2)/SQRT(PI) )
      IF (SIGMA.LE.0.01) SHADE = 1. 

      RETURN
      END FUNCTION SHADE
