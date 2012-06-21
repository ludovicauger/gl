SUBROUTINE uniquenumdb(p, kldim, kvals, klen, keff)

#include "tsmbkind.h"

implicit none
INTEGER_M, intent(in)  :: klen, kldim, kvals
REAL_B,    intent(in)  :: p(kldim, klen)
INTEGER_M, intent(out) :: keff
END SUBROUTINE uniquenumdb
