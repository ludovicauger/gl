SUBROUTINE fill_seqnolist(log_io, &
    &list_length, bufrnobs, bufrlength,&
    &obs_seqno_offset,&
    &bufr_in)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)       :: log_io
INTEGER_M, intent(in)       :: &
    &list_length, bufrnobs, bufrlength
INTEGER_M, intent(inout)    :: obs_seqno_offset
INTEGER_M, intent(in), OPTIONAL :: bufr_in(:)
END SUBROUTINE fill_seqnolist
