SUBROUTINE lnkdb2(koffset, &
                  karr_in, klda, krows, kcol1, kcol2, &
                  ktarget, karr_out)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: koffset
INTEGER_M, intent(in)  :: klda, krows, kcol1, kcol2, ktarget
INTEGER_M, intent(in)  :: karr_in(klda, kcol1:kcol2)
INTEGER_M, intent(out) :: karr_out(krows + 1)
END SUBROUTINE lnkdb2
