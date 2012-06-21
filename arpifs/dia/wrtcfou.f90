SUBROUTINE WRTCFOU

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *WRTCFOU*   - WRITES FOURIER COEFFICIENTS OF TRANSMISSION COEFFICIENTS
!                   ON A LFI FILE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *WRTCFOU(.....)*

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls WRTCFOUSM and WRTCFOUDM. 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP). 

!     Modifications.
!     --------------
!        Original : FEB 1999

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! ------------------------------------------------------------------

IF (LMESSP) THEN
  CALL WRTCFOUDM
ELSE
  CALL WRTCFOUSM
ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE WRTCFOU
