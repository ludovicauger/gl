SUBROUTINE fill_seqnolist(log_io, &
    &list_length, bufrnobs, bufrlength,&
    &obs_seqno_offset,&
    &bufr_in)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)       :: log_io
INTEGER(KIND=JPIM), intent(in)       :: &
    &list_length, bufrnobs, bufrlength
INTEGER(KIND=JPIM), intent(inout)    :: obs_seqno_offset
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: bufr_in(:)
END SUBROUTINE fill_seqnolist
