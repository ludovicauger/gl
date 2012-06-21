SUBROUTINE SPTRLCZ(PVIN,KWTRMIN,KWTRMAX)

#include "tsmbkind.h"

USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

!     Purpose.
!     --------
!       Truncate a spectral state vector.
!       SPTRLCZ replaces SPTRLCZTL and SPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...
!
!     Author.
!     -------
!       Y. Tremolet
!
!     Modifications.
!     --------------
!       Original : 02-08-02
!     ------------------------------------------------------------------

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
END SUBROUTINE SPTRLCZ
