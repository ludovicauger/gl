MODULE PTRSLB15


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!     SEMI LAGRANGIAN BUFFER 15 (for adoint and tangent linear)
!     "O" stands for "origin point", "M" stands for medium point.
!     "NH" stands for "non hydrostatic", "SI" stands for "semi-implicit". 

!     * RPARSL15  : parities for extrapolar extensions for interpol. buffers.
!     * MSLBUF15  : start pointer for interpolation buffer 15.

!     * MSLB1UR05 : as MSLB1UR0 but for trajectory (used in TL/AD)
!     * MSLB1VR05 : as MSLB1VR0 but for trajectory (used in TL/AD)
!     * MSLB1WR05 : as MSLB1WR0 but for trajectory (used in TL/AD)
!     * MSLB1UR95 : as MSLB1UR9 but for trajectory (used in TL/AD)
!     * MSLB1VR95 : as MSLB1VR9 but for trajectory (used in TL/AD)
!     * MSLB1U05  : as MSLB1U0 but for trajectory (used in TL/AD)
!     * MSLB1V05  : as MSLB1V0 but for trajectory (used in TL/AD)
!     * MSLB1T05  : as MSLB1T0 but for trajectory (used in TL/AD)
!     * MSLB1C05  : as MSLB1C0 but for trajectory (used in TL/AD)
!     * MSLB1SP05 : as MSLB1SP0 but for trajectory (used in TL/AD)
!     * MSLB1U95  : as MSLB1U9 but for trajectory (used in TL/AD)
!     * MSLB1V95  : as MSLB1V9 but for trajectory (used in TL/AD)
!     * MSLB1T95  : as MSLB1T9 but for trajectory (used in TL/AD)
!     * MSLB1GFL95: as MSLB1GFL9 but for trajectory (used in TL/AD)
!     * MSLB1C95  : as MSLB1C9 but for trajectory (used in TL/AD)
!     * MSLB1SP95 : as MSLB1SP9 but for trajectory (used in TL/AD)

REAL_B,ALLOCATABLE:: RPARSL15(:)
INTEGER_M :: MSLBUF15
INTEGER_M :: MSLB1UR05
INTEGER_M :: MSLB1VR05
INTEGER_M :: MSLB1WR05
INTEGER_M :: MSLB1UR95
INTEGER_M :: MSLB1VR95
INTEGER_M :: MSLB1U05
INTEGER_M :: MSLB1V05
INTEGER_M :: MSLB1T05
INTEGER_M :: MSLB1C05
INTEGER_M :: MSLB1SP05
INTEGER_M :: MSLB1U95
INTEGER_M :: MSLB1V95
INTEGER_M :: MSLB1T95
INTEGER_M :: MSLB1GFL95
INTEGER_M :: MSLB1C95
INTEGER_M :: MSLB1SP95

END MODULE PTRSLB15
