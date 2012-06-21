SUBROUTINE cma_copy_buffer(log_io,&
    &mypair, myproc,&
    &obs, dim1_obs, k_obs, number_of_obs,&
    &cmalength,&
    &CMA_INPUT_ARRAY,&
    &send_buffer,&
    &actual_len, offset)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
INTEGER(KIND=JPIM), intent(in)    :: mypair, myproc
INTEGER(KIND=JPIM), intent(in)    :: dim1_obs, number_of_obs
INTEGER(KIND=JPIM), intent(in)    :: obs(:,:)
INTEGER(KIND=JPIM), intent(inout) :: k_obs
INTEGER(KIND=JPIM), intent(in)    :: cmalength
REAL(KIND=JPRB), intent(in)       :: CMA_INPUT_ARRAY(:)
REAL(KIND=JPRB), intent(out)      :: send_buffer(:)
INTEGER(KIND=JPIM), intent(out)   :: actual_len
INTEGER(KIND=JPIM), intent(inout) :: offset
END SUBROUTINE cma_copy_buffer
