SUBROUTINE ALLGATHER_CTLVEC_IFSAUX(cv, ksize, pcvg)

! Trying to get around the fact that some of the Lanczos routines
! are in ifs while others are in ifsaux.

#include "tsmbkind.h"

USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM
IMPLICIT NONE

TYPE(control_vector), INTENT(IN) :: cv
INTEGER_M, INTENT(IN) :: ksize
REAL_B, INTENT(OUT) :: pcvg(ksize)

IF (ksize<cv%nsizeg) CALL ABOR1('ALLGATHER_CTLVEC_IFSAUX: PCVG too small')

CALL ALLGATHER_CTLVEC(cv, pcvg)

RETURN
END SUBROUTINE ALLGATHER_CTLVEC_IFSAUX
