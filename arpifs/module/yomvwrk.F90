MODULE YOMVWRK


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    switch for using rwrk
! LURWRK  : .F. we do not use rwrk.

!*    work file names.
! CFVWRK  : path name where the trajectory is stored
! CFVCMA  : path name where the cma files are stored

!*   control of packing of trajectory

! NPCKFTR  : packing factor for trajectory ( <=4)
! NEXPBTR  : number of bits used for exponent
! NPCKGPTRAJ: packing factor for grid point trajectory ( <=2)
CHARACTER CFVWRK*128
CHARACTER CFVCMA*128
INTEGER_M :: NPCKFTR
INTEGER_M :: NEXPBTR
INTEGER_M :: NPCKGPTRAJ
LOGICAL LURWRK
!     ------------------------------------------------------------------
END MODULE YOMVWRK
