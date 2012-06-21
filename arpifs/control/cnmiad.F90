SUBROUTINE CNMIAD


#include "tsmbkind.h"

USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : LACUMTND ,LIFILT

#ifdef DOC

!**** *CNMIAD*  - CONTROL NORMAL MODE INITIALIZATION - ADJOINT

!     Purpose.
!     --------

!        To control the normal mode initialization.

!**   Interface.
!     ----------
!        *CALL* *CNMIAD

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
!        *CMACAD*     -  NORMAL-MODE INITIALIZATION

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Florence Rabier *METEO FRANCE*

!     Modifications.
!     --------------
!        Original : 91-09-09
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

CALL CMACAD

!      -----------------------------------------------------------

!*       3.    RESET MODEL SWITCHES TO ORIGINAL SETTINGS.
!              ------------------------------------------

LINITER = .FALSE.
!      -----------------------------------------------------------

RETURN
END SUBROUTINE CNMIAD


