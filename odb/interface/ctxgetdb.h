SUBROUTINE ctxgetdb(khandle, kctxid, &
                    LDexecv, kexecv, &
                    kset, ktslot, kpoolno, kobstype, kcodetype, ksensor, &
                    khdr_min, khdr_max, kall, &
                    kretcode)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: kexecv
logical  , intent(in)  :: LDexecv(kexecv)
INTEGER_M, intent(in)  :: khandle, kctxid
INTEGER_M, intent(in)  :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
INTEGER_M, intent(in)  :: khdr_min, khdr_max, kall
INTEGER_M, intent(out) :: kretcode
END SUBROUTINE ctxgetdb
