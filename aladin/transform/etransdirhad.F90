SUBROUTINE ETRANSDIRHAD(CDCONF)

!**** *TRANSDIRHAD * - Direct transforms adjoint

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIRHAD(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPOAD


!     Externals.
!     ----------
!     TRANSDIR_MDLAD - transforms for the model   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25

!     ------------------------------------------------------------------

#include "tsmbkind.h"


IMPLICIT NONE
CHARACTER*9 CDCONF

!     ------------------------------------------------------------------


CALL ETRANSDIR_MDLAD(CDCONF(8:8))

!     ------------------------------------------------------------------


END SUBROUTINE ETRANSDIRHAD
