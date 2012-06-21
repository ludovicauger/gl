!OPTIONS XOPT(NOEVAL)
SUBROUTINE SUPHMF(KULOUT)

!**** *SUPHMF*   - Calls initialization of commons controlling physics
!                  in the Meteo-France version.

!     Purpose.
!     --------
!           Organise the setup of physical constants for Meteo-France
!           physics package.

!**   Interface.
!     ----------
!        *CALL* *SUPHMF(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        None.

!     Method.
!     -------
!        Irrelevant.

!     Externals.
!     ----------

!     SUPHY0
!     SUPHY1
!     SUPHY2
!     SUPHY3
!     SUTOPH

!     Reference.
!     ----------

!     Author.
!     -------
!        J.-F. Geleyn.

!     Modifications.
!     --------------
!        Original : 91-06-15
!        Modified 91-06-10 by A. Lasserre-Bigorry (call to SUTOPH)
!        Modified 99-03-01 by D. Giard (call to VAL923 for 923 and 927)
!        Modified 01-04-02 R. El Khatib setup for CAPE diagnostic
!     ------------------------------------------------------------------

!*       1.    Call routines for specific physics' commons setup.
!              --------------------------------------------------

#include "tsmbkind.h"

USE YOMPHY   , ONLY : LSOLV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT

CALL SUPHY0(KULOUT)
CALL SUPHY1(KULOUT)
CALL SUPHY2(KULOUT)
CALL SUPHY3(KULOUT)
CALL SUTOPH(KULOUT)

CALL VAL923(LSOLV)

CALL SUCAPE(KULOUT)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUPHMF
