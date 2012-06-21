SUBROUTINE rlnkdb(parent, kpa, pchild, kch, klink, kret)

#include "tsmbkind.h"

implicit none

INTEGER_M, intent(in)  :: kpa, kch
REAL_B,    intent(in)  :: parent(kpa), pchild(kch)
INTEGER_M, intent(out) :: klink(kpa+1), kret

#ifdef OBSOLETE_AND_SOMETIMES_WRONG
INTEGER :: ilast, i, j1, j2, itarget

kret = 0
if (kpa > 0) then
  klink(:) = 0
  ilast = 0
  OUTER: do j1=1,kpa
    itarget = parent(j1)
    i = ilast + 1
    do while (i <= kch)
      if (itarget == pchild(i)) exit
      i = i + 1
    enddo
    ilast = i - 1
    klink(j1) = i
    INNER: do j2=i,kch
      if (itarget /= pchild(j2)) exit INNER
      ilast = j2
    enddo INNER
  enddo OUTER
  klink(kpa+1) = kch + 1
  kret = kpa + 1
endif

#else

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
#endif

END SUBROUTINE rlnkdb
