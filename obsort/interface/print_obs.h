SUBROUTINE print_obs(log_io,&
    &nfirst_to_print,&
    &message,&
    &obs, dim1_obs, number_of_obs,&
    &title, is_hollerith)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: nfirst_to_print
character,intent(in):: message*(*)
INTEGER(KIND=JPIM), intent(in) :: dim1_obs, number_of_obs
INTEGER(KIND=JPIM), intent(in) :: obs(dim1_obs, number_of_obs)
character*(*), intent(in), optional :: title(:)
logical, intent(in), optional :: is_hollerith(:)
END SUBROUTINE print_obs
