MODULE yomvirt

!..   To hold data structures for virtual PE handling

!     Sami Saarinen, ECMWF, 20/1/1998



#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M :: vnproc
INTEGER_M :: vnprocA
INTEGER_M :: vnprocB

logical :: is_virtual
logical :: forced_virtual

INTEGER_M :: nrrpes         ! No. of "round-robin" virtual PEs

!--   My round robin (virtual) PEs
INTEGER_M, allocatable :: myrrpe(:)  ! Length = nrrpes

!--   Direct access to a myrrpe() element
INTEGER_M, allocatable :: nrridx(:)  ! Length = vnproc

!--   A truth table to tell whether particular virtual-PE# is mine
logical, allocatable :: is_myrrpe(:) ! Length = vnproc + 1

END MODULE yomvirt
