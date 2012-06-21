      FUNCTION PDSL(S,SIGMA)

!***  DETERMINE PROBABILITY DISTRIBUTION OF SLOPES

!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     S              REAL         SLOPE
!     SIGMA          REAL         RMS SLOPE

!----------------------------------------------------------------------

      REAL PDSL

!*    1.0  DETERMINE PROBABILITY DISTRIBUTION.
!          -----------------------------------

      PI = 4.*ATAN(1.)
      PDSL  = 1./(SIGMA*SQRT(2.*PI))*EXP(-0.5*(S/SIGMA)**2)

      RETURN
      END FUNCTION PDSL
