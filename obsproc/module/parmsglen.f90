MODULE PARMSGLEN


#include "tsmbkind.h"

IMPLICIT NONE


#ifdef CRAY
INTEGER_M, PARAMETER :: jp_max_int_msglen=100000
#else
INTEGER_M, PARAMETER :: jp_max_int_msglen=200000
#endif
INTEGER_M, PARAMETER :: jp_max_real_msglen=100000

END MODULE PARMSGLEN
