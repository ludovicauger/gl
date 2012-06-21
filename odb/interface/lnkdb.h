SUBROUTINE lnkdb(kparent, kpa, kchild, kch, klink, kret)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: kpa, kch
INTEGER_M, intent(in)  :: kparent(kpa), kchild(kch)
INTEGER_M, intent(out) :: klink(kpa+1), kret
END SUBROUTINE lnkdb
