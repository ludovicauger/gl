SUBROUTINE int_keysearch(log_io, what, key,&
    &v, dim1_v, len_v,&
    &location,&
    &index_vector)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io, what, key
INTEGER_M, intent(in)  :: dim1_v, len_v
INTEGER_M, intent(in)  :: v(:,:)
INTEGER_M, intent(out) :: location
INTEGER_M, intent(in), OPTIONAL :: index_vector(:)
END SUBROUTINE int_keysearch
