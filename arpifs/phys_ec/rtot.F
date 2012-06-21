      FUNCTION RTOT(THETA)

!***  DETERMINE FRESNEL REFLECTION COEFFICIENTS


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     THETA          REAL         INCIDENCE ANGLE

!----------------------------------------------------------------------

      REAL RTOT

!*    1.0  DETERMINE FRESNEL REFLECTION COEFFICIENTS
!          -----------------------------------------

      R  = 1.334
      R2 = R**2

      S = SIN(THETA)
      C = COS(THETA)

      SQ = SQRT(R2-S**2)

      RPERP = ( (SQ-R2*C)/(SQ+R2*C) )**2
      RPARR = ( (SQ-C)/(SQ+C) )**2

      RTOT = 0.5*(RPERP+RPARR)

      RETURN
      END FUNCTION RTOT
