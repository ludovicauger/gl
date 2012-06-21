SUBROUTINE rlnkdb(parent, kpa, pchild, kch, klink, kret)

#include "tsmbkind.h"

implicit none

INTEGER_M, intent(in)  :: kpa, kch
REAL_B,    intent(in)  :: parent(kpa), pchild(kch)
INTEGER_M, intent(out) :: klink(kpa+1), kret


!-- Correct code (even if some parents have no childs)
INTEGER_M actlen(kpa) ! automatic array
INTEGER_M jpa, icount, target
INTEGER_M jchstart, jchend, jch

kret = 0
if (kpa > 0) then
  jchend = 0
  do jpa=1,kpa
    target = parent(jpa)
    jchstart = jchend + 1
    icount = 0
    do jch=jchstart,kch
      if (pchild(jch) /= target) exit
      icount = icount + 1
    enddo
    actlen(jpa) = icount
    jchend = jchend + icount
  enddo
  klink(1) = 1
  do jpa=2,kpa+1
    klink(jpa) = klink(jpa-1) + actlen(jpa-1)
  enddo
  kret = kpa+1
endif

END SUBROUTINE rlnkdb
