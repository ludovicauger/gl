SUBROUTINE helber(cdstr)
#include "tsmbkind.h"
use odbmp, only : ODBMP_helber
implicit none
character(len=*), intent(in) :: cdstr
CALL ODBMP_helber(cdstr)
END SUBROUTINE helber
