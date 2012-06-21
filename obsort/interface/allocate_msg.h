SUBROUTINE allocate_msg(&
    &log_io,&
    &array_name,its_bytelen,its_size,its_shape)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)       :: log_io
character*(*), intent(in) :: array_name
INTEGER_M      , intent(in) :: its_bytelen
INTEGER_M      , intent(in) :: its_size
INTEGER_M      , intent(in) :: its_shape(:)
END SUBROUTINE allocate_msg
