SUBROUTINE add_satellite(&
    &log_io,&
    &rname,&
    &num_sat,&
    &sat_id, nsat)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
REAL(KIND=JPRB), intent(in)       :: rname(:)
INTEGER(KIND=JPIM), intent(inout) :: num_sat
INTEGER(KIND=JPIM), intent(inout) :: sat_id(:)
INTEGER(KIND=JPIM), intent(inout) :: nsat(:)
END SUBROUTINE add_satellite
