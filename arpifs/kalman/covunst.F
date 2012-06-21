      SUBROUTINE COVUNST

!**** *COVUNST*  - Approximate method to predict covariances

!     Purpose.
!     --------
!           Low-cost Kalman prediction step

!**   Interface.
!     ----------
!        *CALL* *COVUNST

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix

!     Method.
!     -------
!        Hypothesis : The NCARLO most unstable eigenvectors of the
!        resolvent (times the T.L), computed by NLANCZ iterations of
!        a Lanczos algorithm, are a good approximation of the dynamics.
!         (Joe Tribbia's hypothesis)
!        Thus, the matrix integration need only be computed on that
!        subspace : cost = 2 times NLANCZ integrations.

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

      CALL ABOR1('SORRY. THE SUBROUTINE COVUNST REMAINS TO BE WRITTEN.')

      RETURN
      END SUBROUTINE COVUNST
