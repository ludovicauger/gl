      FUNCTION ERF(V)

!***  DETERMINE ERROR FUNCTION


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     V              REAL         SHADE PARAMETER

!----------------------------------------------------------------------

      REAL ERF

!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

      P  = .47047
      A1 = .3480242
      A2 = -.0958798
      A3 = .7478556

      Z = 1./(1.+P*V)  

      ERF = 1. -(A1*Z+A2*Z**2+A3*Z**3)*EXP(-V**2)

      RETURN
      END FUNCTION ERF
