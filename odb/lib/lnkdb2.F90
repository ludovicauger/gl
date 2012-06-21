SUBROUTINE lnkdb2(koffset, &
                  karr_in, klda, krows, kcol1, kcol2, &
                  ktarget, karr_out)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: koffset
INTEGER_M, intent(in)  :: klda, krows, kcol1, kcol2, ktarget
INTEGER_M, intent(in)  :: karr_in(klda, kcol1:kcol2)
INTEGER_M, intent(out) :: karr_out(krows + 1)
INTEGER_M j, imin, imax
if (krows > 0) then
  imin =  huge(krows)
  imax = -huge(krows)
  do j=1,krows
    imin = min(imin,karr_in(j,ktarget))
    imax = max(imax,karr_in(j,ktarget))
  enddo
  if (imax == imin) then
    do j=1,krows + 1
      karr_out(j) = koffset + (j-1) * imax
    enddo
  else
    karr_out(1) = koffset
    do j=2,krows + 1
      karr_out(j) = karr_out(j-1) + karr_in(j-1,ktarget)
    enddo
  endif
endif
END SUBROUTINE lnkdb2
