SUBROUTINE bufr_copy_buffer(log_io,&
    &stage,&
    &mypair, myproc,&
    &obs, dim1_obs, k_obs, number_of_obs,&
    &length,&
    &BUFR_IN,&
    &send_buffer, &
    &actual_len, offset,&
    &num_items)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io, stage
INTEGER(KIND=JPIM), intent(in)    :: mypair, myproc
INTEGER(KIND=JPIM), intent(in)    :: dim1_obs, number_of_obs
INTEGER(KIND=JPIM), intent(in)    :: obs(:,:)
INTEGER(KIND=JPIM), intent(inout) :: k_obs
INTEGER(KIND=JPIM), intent(in)    :: length
INTEGER(KIND=JPIM), intent(in)    :: BUFR_IN(:)
INTEGER(KIND=JPIM), intent(out)   :: send_buffer(:)
INTEGER(KIND=JPIM), intent(out)   :: actual_len
INTEGER(KIND=JPIM), intent(inout) :: offset
INTEGER(KIND=JPIM), intent(in)    :: num_items
END SUBROUTINE bufr_copy_buffer
