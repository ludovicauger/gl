SUBROUTINE abortdb(cdroutine, cdmsg, kcode)
#include "tsmbkind.h"
implicit none
character(len=*), intent(in) :: cdroutine, cdmsg
INTEGER_M,        intent(in) :: kcode
END SUBROUTINE abortdb
