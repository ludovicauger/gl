      SUBROUTINE LOCADJ

!**** *LOCADJ*  - Local prediction

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LOCADJ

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

!*    1. Integration
!        -------------------

      WRITE(NULOUT,*) 'NOTHING TO DO.'

      RETURN
      END SUBROUTINE LOCADJ
