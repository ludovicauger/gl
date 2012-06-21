MODULE YOMMPP

#include "tsmbkind.h"

IMPLICIT NONE


!-- In the following default = 0 means : assume *PARALLEL* execution
INTEGER_M, save :: nonparallel = 0

INTEGER_M, save ::  myproc = 1
INTEGER_M, save ::  nproc  = 1
INTEGER_M, save ::  communicator = 0
INTEGER_M, save ::  nprocA = 1
INTEGER_M, save ::  nprocB = 1
logical, save ::  L_suiod_called = .FALSE.

END MODULE YOMMPP
