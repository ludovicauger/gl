MODULE YOMANA


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!*
!      YOMANA - ANALYSIS PARAMETERS

!        D. VASILJEVIC   ECMWF     30/5/90


!     NAME    TYPE     MEANING
!     ----    ----     -------

!     NANDAT   I   ANALYSIS DATE, IN FORM YYMMDD
!     NANTIM   I   ANALYSIS TIME, IN FORM HHMMSS
!     NANMIN   I   ANALYSIS TIME, IN MINUTES FROM 00Z
INTEGER_M :: NANDAT
INTEGER_M :: NANTIM
INTEGER_M :: NANMIN

!     ------------------------------------------------------------------

END MODULE YOMANA
