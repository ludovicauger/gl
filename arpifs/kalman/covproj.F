      SUBROUTINE COVPROJ

!**** *COVPROJ*  - Local projection

!     Purpose.
!     --------
!         Assess predictive value of the EKF

!**   Interface.
!     ----------
!        *CALL* *COVPROJ

!     Explicit arguments :
!     --------------------

!     Implicit arguments :
!     --------------------
!         None.

!     Method.
!     -------
!        (See documentation)

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        F. Bouttier 93-06-07 *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 93-06-07 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

!*    1. Initializations

      WRITE(NULOUT,*) '------------------------------------------'
      WRITE(NULOUT,*)'COVPROJ: matrix computation'

      RETURN
      END SUBROUTINE COVPROJ
