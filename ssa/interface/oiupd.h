SUBROUTINE OIUPD(PMSCAN,KVARNO,PMXHDF,KLEN, &
                 &kpdep, LD_ignore_lsmask)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B,    intent(in) :: PMSCAN,PMXHDF
INTEGER_M, intent(in) :: KVARNO, KLEN, kpdep
logical, intent(in) :: LD_ignore_lsmask
END SUBROUTINE oiupd
