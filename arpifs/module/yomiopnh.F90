MODULE YOMIOPNH


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! -------- TRAJECTORY FOR ADJOINT OF NONHYDROSTATIC DYN. --------

! NG3NH95   : NUMBER OF 3D FIELDS - (NFLEVG)
! LTRAJNH   : .T. IF NHS TRAJECTORY IS WRITTEN INTO BUFFER
!             NEEDED FOR TL AND AD MODELS (TRAJNH AND TRAJIT)

INTEGER_M :: NG3NH95

LOGICAL LTRAJNH

!     ------------------------------------------------------------------
END MODULE YOMIOPNH
