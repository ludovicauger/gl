MODULE yomparallel


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

logical :: init_parproc = .FALSE.

INTEGER(KIND=JPIM) :: myproc
INTEGER(KIND=JPIM) :: myprocA
INTEGER(KIND=JPIM) :: myprocB
INTEGER(KIND=JPIM) :: nproc
INTEGER(KIND=JPIM) :: communicator
INTEGER(KIND=JPIM) :: COLLECT_NODE
INTEGER(KIND=JPIM) :: NPROCA
INTEGER(KIND=JPIM) :: NPROCB
INTEGER(KIND=JPIM) :: MAX_MSGLEN
INTEGER(KIND=JPIM) :: MAX_MSGLAG
INTEGER(KIND=JPIM) :: ntree

logical lbarrier
logical lmerge

END MODULE yomparallel
