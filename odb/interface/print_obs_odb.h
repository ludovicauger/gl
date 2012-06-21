SUBROUTINE print_obs_odb(log_io,&
     &nfirst_to_print,&
     &message,&
     &obs, number_of_obs,&
     &title, is_hollerith)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
INTEGER_M, intent(in) :: nfirst_to_print
character(len=*), intent(in) :: message
INTEGER_M, intent(in) :: number_of_obs
INTEGER_M, intent(in) :: obs(:,0:)
character(len=*), intent(in), optional :: title(:)
logical,          intent(in), optional :: is_hollerith(:)
END SUBROUTINE print_obs_odb
