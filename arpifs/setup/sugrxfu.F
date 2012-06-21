      SUBROUTINE SUGRXFU(KFILE)

!**** *SUGRXFU*  - Initialize the instantaneous fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the instantaneous fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRXFU(....*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SUGRXFUSM SUGRXFUDM

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!         R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 97-12-05
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMESSP

!     ------------------------------------------------------------------

      IF (LMESSP) THEN
        CALL SUGRXFUDM(KFILE)
      ELSE
        CALL SUGRXFUSM(KFILE)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRXFU
