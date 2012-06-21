SUBROUTINE TRUNCDIFF(KOUT, ptrunc, p1, p2, ptol)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT
REAL_B, intent(out)   :: ptrunc(:)
REAL_B, intent(in)    :: p1(:), p2(:)
REAL_B, intent(in)    :: ptol
! === END OF INTERFACE BLOCK ===
INTEGER_M :: j
REAL_B :: zdiff

write(KOUT,*)'TRUNCDIFF: Tolerance=',ptol

do j=1,size(ptrunc)
  zdiff = p1(j) - p2(j)
  if (abs(zdiff) < ptol) then
    ptrunc(j) = 0
  else
    ptrunc(j) = zdiff
  endif
enddo

END SUBROUTINE TRUNCDIFF



