      SUBROUTINE LOC2

!**** *LOC2*  - Control of the local predictability model at level 2

!     Purpose.
!     --------
!           Controls the local predictability model at level 2

!**   Interface.
!     ----------
!        *CALL* *LOC2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Parameters in commons YOMKAL and YOMKAP

!     Method.
!     -------
!        (See documentation)

!     Externals.
!     ----------
!         None.

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        F. Bouttier and Y. Bouteloup *Meteo-France*

!     Modifications.
!     --------------
!        Original : 93-06-03 Francois Bouttier and Yves Bouteloup
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

!*    1. Initializations.
!        ----------------

      CALL SU2YOM
      CALL LOCMANU
      CALL LOCADJ
      CALL LOCPROJ
      CALL LOCPRT
      WRITE(NULOUT,*) 'SORRY, CONFIGURATION NOT YET IMPLEMENTED.'

      RETURN
      END SUBROUTINE LOC2
