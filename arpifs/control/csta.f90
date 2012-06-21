SUBROUTINE CSTA

!**** *CSTA*  - START OF THE MODEL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CSTA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    SUINIF - initialize model fields
!     ----------    NOR    - change orography

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,LNOR


IMPLICIT NONE

!      -----------------------------------------------------------

!*       1.    Initialize Spectral array.
!              --------------------------

IF (.NOT.LFPART2) THEN
  IF(NCONF/100 == 0.OR.NCONF/100 == 2) THEN
    CALL SUINIF(0)
  ENDIF
ELSE
  CALL SUINIF(5)
ENDIF
!      -----------------------------------------------------------

!*       2.    Change of orography.
!              --------------------

IF(LNOR)THEN
  CALL NOR
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CSTA
