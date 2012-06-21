SUBROUTINE shuffle_rest(kpoolno, kandat, kantim, &
                        kddr, pddr, LDtransform, knumtsl, knmxupd)
#include "tsmbkind.h"
IMPLICIT NONE

INTEGER_M, intent(in) :: kpoolno, kandat, kantim, kddr, knumtsl, knmxupd
REAL_B   , intent(in) :: pddr(kddr)
logical  , intent(in) :: LDtransform
END SUBROUTINE shuffle_rest
