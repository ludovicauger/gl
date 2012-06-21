SUBROUTINE msgpass_obsdata(khandle, cdmode, kpoolno, cdtables, kret)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: khandle ! database handle
character(len=*), intent(in) :: cdmode  ! "r" or "read"  --> load database into incore
                                        ! "w" or "write" --> store database into diskmedia
                                        ! "a" or "append" --> same as "w"
                                        ! ; all case insensitive e.q. "R" == "r"
INTEGER_M, intent(in)  :: kpoolno ! -1 means all pools; particular pool = 1 .. npools
character(len=*), intent(in) :: cdtables ! tables in concern; '*' -> ALL; ' ' -> check environment
INTEGER_M, intent(out) :: kret    ! return code
END SUBROUTINE msgpass_obsdata
