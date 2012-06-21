SUBROUTINE wtfunc(&
    &klog_io, &
    &CD_CWTLABEL, KWTMETHOD,&
    &KWTPARAM, KWT,&
    &PWTLIST, KWTLIST_LEN,&
    &PWTSCALING, &
    &kerror_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: klog_io
character*(*), intent(in)  :: CD_CWTLABEL
INTEGER_M, intent(in)  :: KWTMETHOD, KWTPARAM, KWT
INTEGER_M, intent(in)  :: KWTLIST_LEN
REAL_B,    intent(in)  :: PWTLIST(KWTLIST_LEN)
REAL_B,    intent(in)  :: PWTSCALING
INTEGER_M, intent(out) :: kerror_code
END SUBROUTINE wtfunc
