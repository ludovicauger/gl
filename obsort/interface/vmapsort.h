SUBROUTINE vmapsort(log_io, info, retcode,&
    &obs, &
    &CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
    &split_box, number_of_obs_per_box, box_weight,&
    &CMA_DDRS,&
    &cmafile_out)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomvirt,  only : vnprocA,vnprocB
USE yomstdin, only : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
INTEGER(KIND=JPIM),       intent(inout)   :: obs(:,:)
REAL(KIND=JPRB),          intent(in)      :: CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM),       intent(in)      :: CMA_INPUT_PTR(:)
INTEGER(KIND=JPIM),       intent(in)      :: &
    &split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM),       intent(in)      ::  &
    &number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL(KIND=JPRB),          intent(in)      ::    &
    &box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL(KIND=JPRB),          intent(inout)   :: CMA_DDRS(:,0:)
character(len=*), intent(in), optional :: cmafile_out
END SUBROUTINE vmapsort
