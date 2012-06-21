SUBROUTINE xchangedatadb(cdwhat, cdtable, cdview, &
                         cdname_in, cdname_out, &
                         khandle_in, khandle_out, &
                         kall, ktype, kpools, kpoolids)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in) :: khandle_in, khandle_out, kall, ktype, kpools
INTEGER_M, intent(in) :: kpoolids(kpools)
character(len=*), intent(in) :: cdwhat, cdtable, cdview, cdname_in, cdname_out
END SUBROUTINE xchangedatadb
