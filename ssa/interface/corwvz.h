SUBROUTINE CORWVZ(PMXHDF,PMODOR, PHT, PDEPAR,&
          &KDEP_OBS, KDEP_OBS_len,&
          &PWEIGHT)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B,    intent(in) :: PMODOR,PMXHDF, PHT(:), PDEPAR(:)
INTEGER_M, intent(in) :: KDEP_OBS(:), KDEP_OBS_len
REAL_B, intent(inout) :: PWEIGHT(:)
END SUBROUTINE corwvz
