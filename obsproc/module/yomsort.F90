MODULE YOMSORT


#include "tsmbkind.h"

IMPLICIT NONE



!*     YOMSORT - SORTING PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NMODE       I     SORTING MODE
!     NWORKL      I     WORK ARRAY LEN.
!     NRECLN      I     RECORD LEN.
!     NKEYLN      I     KEY LEN.
!     NRADIX      I     RADIX
!     NMXSORTO    I     MAX. NO. FOR SORT

INTEGER_M :: NMODE
INTEGER_M :: NWORKL
INTEGER_M :: NRECLN
INTEGER_M :: NKEYLN
INTEGER_M :: NRADIX
INTEGER_M :: NMXSORTO

!-----------------------------------------------------------------------

END MODULE YOMSORT
