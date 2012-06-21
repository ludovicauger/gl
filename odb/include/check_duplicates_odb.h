SUBROUTINE check_duplicates_odb(log_io,&
     &name, key,&
     &obs, number_of_obs,&
     &duplicates_exist)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
character(len=*), intent(in) :: name
INTEGER_M, intent(in) :: key
INTEGER_M, intent(in) :: number_of_obs
INTEGER_M, intent(in) :: obs(:, 0:)
logical , intent(out) :: duplicates_exist
END SUBROUTINE check_duplicates_odb
