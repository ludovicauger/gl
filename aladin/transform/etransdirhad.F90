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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
CHARACTER(LEN=9)                 :: CDCONF ! UNDETERMINED INTENT

#include "etransdir_mdlad.intfb.h"
!     ------------------------------------------------------------------

CALL ETRANSDIR_MDLAD(CDCONF(8:8))

!     ------------------------------------------------------------------

END SUBROUTINE ETRANSDIRHAD
