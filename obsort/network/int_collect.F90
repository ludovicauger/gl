SUBROUTINE int_collect(ksendbuf, ksendbuf_len, &
                       krecvbuf, krecvbuf_len)

#include "tsmbkind.h"

USE YOMPARALLEL, ONLY : MYPROC,NPROC
USE MPL_MODULE

IMPLICIT NONE

INTEGER_M, intent(in) :: ksendbuf_len, krecvbuf_len
INTEGER_M, intent(in)  :: ksendbuf(ksendbuf_len)
INTEGER_M, intent(out) :: krecvbuf(krecvbuf_len)

INTEGER_M :: irecvcounts(NPROC)
INTEGER_M :: irecvbuf(size(krecvbuf))

irecvcounts(:) = 0
CALL MPL_ALLGATHERV(ksendbuf_len, irecvcounts)

CALL MPL_ALLGATHERV(ksendbuf(:), irecvbuf(:), irecvcounts, &
                   CDSTRING='int_collect(from OBSORT)')

krecvbuf(:) = irecvbuf(:)
END SUBROUTINE int_collect
