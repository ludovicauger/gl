      SUBROUTINE COVMOCA

!**** *COVMOCA*  - Monte Carlo method to predict covariances

!     Purpose.
!     --------
!           Low-cost experimental Kalman prediction step

!**   Interface.
!     ----------
!        *CALL* *COVMOCA

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix

!     Method.
!     -------
!        Hypothesis : the covariances are correctly sampled by a few
!          vectors drawn according to the corresponding density law.
!          (Courtier's hypothesis, inspired by quasi-Newton minimization
!          algorithms with preconditioning)
!        NCARLO tangent linear integrations are performed on those vectors.
!        their forecast is presumably an approximation of the forecast pdf.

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

      CALL ABOR1('SORRY. THE SUBROUTINE COVMOCA REMAINS TO BE WRITTEN.')

      RETURN
      END SUBROUTINE COVMOCA
