SUBROUTINE opendb(cdname, cdstat, kinfo, kinfolen)
#include "tsmbkind.h"
implicit none
INTEGER_M    , intent(in)    :: kinfolen
INTEGER_M    , intent(inout) :: kinfo(kinfolen)
character(len=*), intent(in) :: cdname
character(len=*), intent(in) :: cdstat
END SUBROUTINE opendb
