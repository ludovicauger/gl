SUBROUTINE check_duplicates(log_io,&
    &name, key,&
    &obs, dim1_obs, max_number_of_obs,&
    &duplicates_exist)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
character*(*), intent(in) :: name
INTEGER(KIND=JPIM), intent(in) :: key
INTEGER(KIND=JPIM), intent(in) :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in) :: obs(dim1_obs, max_number_of_obs)
logical, intent(out):: duplicates_exist
END SUBROUTINE check_duplicates
