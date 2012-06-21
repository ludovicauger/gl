SUBROUTINE int_collect(ksendbuf, ksendbuf_len, &
                       krecvbuf, krecvbuf_len)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMPARALLEL, ONLY : MYPROC,NPROC
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: ksendbuf_len, krecvbuf_len
INTEGER(KIND=JPIM), intent(in)  :: ksendbuf(ksendbuf_len)
INTEGER(KIND=JPIM), intent(out) :: krecvbuf(krecvbuf_len)

INTEGER(KIND=JPIM) :: irecvcounts(NPROC)
INTEGER(KIND=JPIM) :: irecvbuf(size(krecvbuf))

irecvcounts(:) = 0
CALL MPL_ALLGATHERV(ksendbuf_len, irecvcounts)

CALL MPL_ALLGATHERV(ksendbuf(:), irecvbuf(:), irecvcounts, &
                   CDSTRING='int_collect(from OBSORT)')

krecvbuf(:) = irecvbuf(:)
END SUBROUTINE int_collect
