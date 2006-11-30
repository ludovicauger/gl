MODULE YOMMPP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!-- In the following default = 0 means : assume *PARALLEL* execution
INTEGER(KIND=JPIM), save :: nonparallel = 0

INTEGER(KIND=JPIM), save ::  myproc = 1
INTEGER(KIND=JPIM), save ::  nproc  = 1
INTEGER(KIND=JPIM), save ::  communicator = 0
INTEGER(KIND=JPIM), save ::  nprocA = 1
INTEGER(KIND=JPIM), save ::  nprocB = 1
logical, save ::  L_suiod_called = .FALSE.

END MODULE YOMMPP
