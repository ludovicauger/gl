SUBROUTINE getatdb(cdretr, kset, kinfo, kinfolen)
#include "tsmbkind.h"
implicit none
character(len=*), intent(in) :: cdretr
INTEGER_M         , intent(in) :: kset, kinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
END SUBROUTINE getatdb
