SUBROUTINE SUCSNW(PMSCAN,KVARNO,PMXHDF,KLEN,&
                 &kpdep, LD_ignore_lsmask)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KVARNO, KLEN, kpdep
REAL_B,    intent(in) :: PMSCAN, PMXHDF
logical, intent(in) :: LD_ignore_lsmask
END SUBROUTINE sucsnw
