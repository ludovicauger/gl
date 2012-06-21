      MODULE YOMMPP
      IMPLICIT NONE

!-- In the following default = 0 means : assume *PARALLEL* execution
      integer, save :: nonparallel = 0

      integer, save ::  myproc = 1
      integer, save ::  nproc  = 1
      integer, save ::  communicator = 0
      integer, save ::  nprocA = 1
      integer, save ::  nprocB = 1
      logical, save ::  L_suiod_called = .FALSE.

      END MODULE YOMMPP
