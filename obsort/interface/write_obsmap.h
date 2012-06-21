SUBROUTINE write_obsmap(&
    &log_io, &
    &obs, dim1_obs, max_number_of_obs,&
    &ddr)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)  :: obs(dim1_obs, max_number_of_obs)
REAL(KIND=JPRB), intent(in)     :: ddr(:)
END SUBROUTINE write_obsmap
