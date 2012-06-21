SUBROUTINE LOCOBOP(KKK,LDC,KIN,LDP,PA,PB)

!**** *LOCOBOP*  - Local operator

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LOCOBOP

!        Explicit arguments :
!        --------------------

!     Implicit arguments :
!     --------------------
!         None.

!     Method.
!     -------
!        (See documentation)

!     Externals.
!     ----------
!      Called by COROBS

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

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KIN
INTEGER_M :: KKK

!     DUMMY LOGICAL SCALARS
LOGICAL LDC
LOGICAL LDP

!     DUMMY REAL SCALARS
REAL_B :: PA
REAL_B :: PB



!*    1. Local operator
!        --------------

WRITE(NULOUT,*) 'SORRY, CONFIGURATION NOT YET IMPLEMENTED.'

RETURN
END SUBROUTINE LOCOBOP
