SUBROUTINE append_num(cdout, cdin, knum)
#include "tsmbkind.h"
implicit none
character(len=*), intent(out) :: cdout
character(len=*), intent(in) :: cdin
INTEGER_M, intent(in) :: knum
character(len=20) ch
write(ch,*) abs(knum)
if (knum >= 0) then
  cdout = trim(cdin)//trim(adjustl(ch))
else ! turn '-' sign into '_' (underscore)
  cdout = trim(cdin)//'_'//trim(adjustl(ch))
endif
END SUBROUTINE append_num
