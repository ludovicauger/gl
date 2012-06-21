MODULE YOMINSTP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!*     YOMINSTP - INSTRUMENT TYPES

!        D. VASILJEVIC   ECMWF     15/9/94


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NSHPINTP    I    SYNOP (LAND STATION) INSTRUMENT TYPE
!     NSHPINTP    I    SHIP INSTRUMENT TYPE

!     NACFINTP    I    AIREP INSTRUMENT TYPE

!     NSTBITGO    I    GOES
!     NSTBITME    I    METEOSAT
!     NSTBITIN    I    INDIAN
!     NSTBITJA    I    JAPAN

INTEGER_M :: NSYNINTP
INTEGER_M :: NSHPINTP
INTEGER_M :: NACFINTP
INTEGER_M :: NSTBITGO
INTEGER_M :: NSTBITME
INTEGER_M :: NSTBITIN
INTEGER_M :: NSTBITJA



!-----------------------------------------------------------------------

END MODULE YOMINSTP
