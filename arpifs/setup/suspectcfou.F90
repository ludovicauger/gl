SUBROUTINE SUSPECTCFOU

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *SUSPECTCFOU*   - READS FOURIER COEFFICIENTS OF TRANSMISSION COEFFICIENTS
!                       ON A LFI FILE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUSPECTCFOU(.....)*

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls SUSPECTCFOUSM and SUSPECTCFOUDM. 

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
  CALL SUSPECTCFOUDM
ELSE
  CALL SUSPECTCFOUSM
ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPECTCFOU
