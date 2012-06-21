SUBROUTINE ESPTRLCZ(PVIN,KWTRMIN,KWTRMAX)

#include "tsmbkind.h"

USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

#ifdef DOC

!**** *ESPTRLCZ*


!     Purpose.
!     --------
!           Truncate a spectral state vector.
!       ESPTRLCZ replaces ESPTRLCZTL and ESPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...
!

!**   Interface.
!     ----------
!        *CALL* *ESPTRLCZ*

!        Explicit arguments :
!        --------------------
!        PVIN  : FULL INPUT SPECTRAL ARRAY - TRUNCATED OUTPUT
!        KWTRMIN:LOWER LIMIT OF BAND-PASS (ELLIPTIC TOTAL WN)
!        KWTRMAX:UPPER LIMIT

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Claude Fischer :                   *CNRM/GMAP*
!         after routine SPTRLCZ

!     Modifications.
!     --------------
!        Original : 03-03-26
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE
TYPE(control_vector) :: PVIN
INTEGER_M :: KWTRMIN, KWTRMAX
TYPE(spectral_field) :: zspec

!     ------------------------------------------------------------------

CALL get_cv_init(pvin, zspec)
CALL spec_trunc(zspec, KWTRMIN, KWTRMAX)
CALL set_cv_init(pvin, zspec)
CALL DEALLOCATE_SPEC(zspec)

RETURN
END SUBROUTINE ESPTRLCZ
