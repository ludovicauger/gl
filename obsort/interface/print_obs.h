SUBROUTINE print_obs(log_io,&
    &nfirst_to_print,&
    &message,&
    &obs, dim1_obs, number_of_obs,&
    &title, is_hollerith)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
INTEGER_M, intent(in) :: nfirst_to_print
character,intent(in):: message*(*)
INTEGER_M, intent(in) :: dim1_obs, number_of_obs
INTEGER_M, intent(in) :: obs(dim1_obs, number_of_obs)
character*(*), intent(in), optional :: title(:)
logical, intent(in), optional :: is_hollerith(:)
END SUBROUTINE print_obs
