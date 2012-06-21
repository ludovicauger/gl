SUBROUTINE CNMITL


#include "tsmbkind.h"

USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : LACUMTND ,LIFILT

#ifdef DOC

!**** *CNMITL*  - CONTROL NORMAL MODE INITIALIZATION- Tangent linear.

!     Purpose.
!     --------

!        To control the normal mode initialization- Tangent linear.

!**   Interface.
!     ----------
!        *CALL* *CNMITL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        *CMACTL*     -  NORMAL-MODE INITIALIZATION

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        F. Rabier    *Meteo France*

!     Modifications.
!     --------------
!        Original : 91-08-30
!        D. Giard : 99-07-19 LINITER moved from YOMNMIA to YOMINI

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!      -----------------------------------------------------------

!*       1.    SET SWITCHES FOR INITIALIZATION.
!              --------------------------------

LINITER = .TRUE.
LACUMTND = .FALSE.
LIFILT = .FALSE.

!      -----------------------------------------------------------

!*       2.    NORMAL-MODE INITIALIZATION.
!              ---------------------------

!     Project the contents of the SP3 arrays onto normal-modes,
!     initialize and project initialized fields back into spectral space.

CALL CMACTL

!      -----------------------------------------------------------

!*       3.    RESET MODEL SWITCHES TO ORIGINAL SETTINGS.
!              ------------------------------------------

LINITER = .FALSE.
!      -----------------------------------------------------------

RETURN
END SUBROUTINE CNMITL


