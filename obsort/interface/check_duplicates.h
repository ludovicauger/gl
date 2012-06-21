SUBROUTINE check_duplicates(log_io,&
    &name, key,&
    &obs, dim1_obs, max_number_of_obs,&
    &duplicates_exist)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
character*(*), intent(in) :: name
INTEGER_M, intent(in) :: key
INTEGER_M, intent(in) :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in) :: obs(dim1_obs, max_number_of_obs)
logical, intent(out):: duplicates_exist
END SUBROUTINE check_duplicates
