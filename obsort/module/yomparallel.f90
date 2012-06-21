MODULE yomparallel


#include "tsmbkind.h"

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

logical :: init_parproc = .FALSE.

INTEGER_M :: myproc
INTEGER_M :: myprocA
INTEGER_M :: myprocB
INTEGER_M :: nproc
INTEGER_M :: communicator
INTEGER_M :: COLLECT_NODE
INTEGER_M :: NPROCA
INTEGER_M :: NPROCB
INTEGER_M :: MAX_MSGLEN
INTEGER_M :: MAX_MSGLAG
INTEGER_M :: ntree

logical lbarrier
logical lmerge

END MODULE yomparallel
