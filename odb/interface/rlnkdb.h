SUBROUTINE rlnkdb(parent, kpa, pchild, kch, klink, kret)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: kpa, kch
REAL_B,    intent(in)  :: parent(kpa), pchild(kch)
INTEGER_M, intent(out) :: klink(kpa+1), kret
END SUBROUTINE rlnkdb
