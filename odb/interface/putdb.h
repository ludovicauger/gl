SUBROUTINE putdb(cdretr, kversion, kret, &
                  kinfo, kinfolen, pinfo, kpinfolen)

#include "tsmbkind.h"

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER_M      ,    intent(in) :: kversion
INTEGER_M      , intent(inout) :: kret
INTEGER_M         , intent(in) :: kinfolen, kpinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
REAL_B         , intent(inout) :: pinfo(kpinfolen)
END SUBROUTINE putdb
