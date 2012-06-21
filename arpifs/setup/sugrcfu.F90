SUBROUTINE SUGRCFU(KFILE)

!**** *SUGRCFU*  - Initialize the cumulative fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the cumulative fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRCFU(....*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SUGRCFUSM SUGRCFUDM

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

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP

!     ------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

IF (LMESSP) THEN
  CALL SUGRCFUDM(KFILE)
ELSE
  CALL SUGRCFUSM(KFILE)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGRCFU
