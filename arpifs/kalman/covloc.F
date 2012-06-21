      SUBROUTINE COVLOC

!**** *COVLOC*  - Economical method to predict covariances

!     Purpose.
!     --------
!           Low-cost yet non-trivial Kalman prediction step

!**   Interface.
!     ----------
!        *CALL* *COVLOC

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix with amplified variances

!     Method.
!     -------
!        Hypothesis : the error propagation occurs at a finite group
!          velocity, i.e. gradient of a local prediction has a local
!          structure.
!        NGROUP adjoint integrations are performed at once for
!        sufficiently far apart points.

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-xx-xx Francois Bouttier
!     ------------------------------------------------------------------


      IMPLICIT LOGICAL(L)

!*    1. Computations.
!        -------------

      CALL ABOR1('SORRY. THE SUBROUTINE COVLOC REMAINS TO BE WRITTEN.')

      RETURN
      END SUBROUTINE COVLOC
