SUBROUTINE CDSTA

!**** *CDSTA*  - START THE ADJOINT INTEGRATION

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CDSTA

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

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified :  91-08-29 P.Courtier IO scheme
!        Modified :  95-07-25 A. Horanyi for ALADIN
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LELAM
USE YOMVRTL  , ONLY : L801TL
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMGT0B  , ONLY : GPDEPART


IMPLICIT NONE

!      -----------------------------------------------------------------

!*       1.    SET TO 0  Spectral array.
!              -------------------------

IF(NCONF/100 /= 3.AND.NCONF/100 /= 4.AND.NCONF/100 /= 6.AND..NOT.L801TL)THEN
  CALL SUSPE0
  IF (LELAM) CALL SUESPE0
ENDIF

IF (LIDMODEL) THEN
  GPDEPART(:,:,:) = _ZERO_
ENDIF

!      -----------------------------------------------------------------

RETURN
END SUBROUTINE CDSTA
