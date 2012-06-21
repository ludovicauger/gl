
MODULE PARERR


#include "tsmbkind.h"

IMPLICIT NONE



!*    PARERR - OBS. ERRORS VARIOUS PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94


!     NAME                    MEANING
!     ----                    -------
!     JPMXESLV    MAX. NO. OF ERROR STANDARD LEVELS
!     JPMXESLY    MAX. NO. OF ERROR STANDARD LAYERS
!     JPMXEARE    MAX. NO. ERROR AREAS

INTEGER_M, PARAMETER :: JPMXESLV=15
INTEGER_M, PARAMETER :: JPMXESLY=14
INTEGER_M, PARAMETER :: JPMXEARE=3

!-----------------------------------------------------------------------

END MODULE PARERR
