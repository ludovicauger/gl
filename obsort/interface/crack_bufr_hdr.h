SUBROUTINE crack_bufr_hdr(&
       &log_io, n, offset,&
       &BUFR_LEN, BUFR_PTR, BUFR_ARRAY,&
       &obs_type, obs_subtype, nbodies)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io, n, offset
INTEGER_M, intent(in)  :: BUFR_LEN(:), BUFR_PTR(:), BUFR_ARRAY(:)
INTEGER_M, intent(out) :: obs_type(:), obs_subtype(:), nbodies(:)
END SUBROUTINE crack_bufr_hdr
