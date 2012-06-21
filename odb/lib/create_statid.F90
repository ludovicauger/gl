SUBROUTINE CREATE_STATID(CDSTATID,kstatid)
#include "tsmbkind.h"
implicit none
character(len=*), intent(in) :: CDSTATID
INTEGER_M, intent(out) :: kstatid
kstatid = 0
read(CDSTATID,*,end=99,err=99) kstatid
99 continue
END SUBROUTINE CREATE_STATID
