SUBROUTINE getdb(cdretr, kversion, kret, &
                 kinfo, kinfolen, pinfo, kpinfolen, &
                 kset, ktslot, kpoolno, kobstype, kcodetype, ksensor)

#include "tsmbkind.h"

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER_M      ,    intent(in) :: kversion
INTEGER_M      , intent(inout) :: kret
INTEGER_M         , intent(in) :: kinfolen, kpinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
REAL_B         , intent(inout) :: pinfo(kpinfolen)
INTEGER_M         , intent(in) :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
END SUBROUTINE getdb
