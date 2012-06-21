      SUBROUTINE COVPARA

!**** *COVPARA*  - Improved economical method for first-guess error

!     Purpose.
!     --------
!           Poor man's Kalman filter

!**   Interface.
!     ----------
!        *CALL* *COVSTAT

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix with amplified variances

!     Method.
!     -------
!        Yet to be defined !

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

      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) 'The std errors grow according to what.....  '
      CALL ABOR1('SORRY. SUBROUTINE COVPARA REMAINS TO BE WRITTEN...')

      RETURN
      END SUBROUTINE COVPARA
