MODULE YOMSTRE


#include "tsmbkind.h"

IMPLICIT NONE



!*     YOMSTID - SATELLITE ID's

!        D. VASILJEVIC   ECMWF     15/09/94


!     INPUT (BUFR) RETRIEVAL CODES

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     RCLEAR        R       CLEAR
!     RPCLOU        R       PARTLY CLOUDY
!     RCLOUD        R       CLOUDY

!     OUTPUT (CMA) RETRIEVAL CODES

!     NAME        TYPE                   MEANING
!     ----        ----                   -------
!     NCLEAR        I       CLEAR
!     NPCLOU        I       PARTLY CLOUDY
!     NCLOUD        I       CLOUDY

REAL_B :: RCLEAR
REAL_B :: RPCLOU
REAL_B :: RCLOUD

!-----------------------------------------------------------------------

INTEGER_M :: NCLEAR
INTEGER_M :: NPCLOU
INTEGER_M :: NCLOUD

!-----------------------------------------------------------------------

END MODULE YOMSTRE
