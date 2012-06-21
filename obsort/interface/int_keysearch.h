SUBROUTINE int_keysearch(log_io, what, key,&
    &v, dim1_v, len_v,&
    &location,&
    &index_vector)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io, what, key
INTEGER(KIND=JPIM), intent(in)  :: dim1_v, len_v
INTEGER(KIND=JPIM), intent(in)  :: v(:,:)
INTEGER(KIND=JPIM), intent(out) :: location
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: index_vector(:)
END SUBROUTINE int_keysearch
