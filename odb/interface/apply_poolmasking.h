SUBROUTINE apply_poolmasking(khandle, kversion, &
                             cdlabel, kvlabel, &
                             ktslot, kobstype, kcodetype, ksensor, &
                             ksubtype, kbufrtype, ksatinst)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in) :: khandle, kversion, kvlabel
character(len=*), intent(in) :: cdlabel
INTEGER_M, intent(in) :: ktslot, kobstype, kcodetype, ksensor
INTEGER_M, intent(in) :: ksubtype, kbufrtype, ksatinst
END SUBROUTINE apply_poolmasking
