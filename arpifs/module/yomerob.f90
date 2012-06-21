MODULE YOMEROB

#include "tsmbkind.h"

USE PARDIMO

USE PAREROB


IMPLICIT NONE

SAVE

!*
!     /YOMEROB/  D. VASILJEVIC  91/03/05

!     VARIABLES AND ARRAYS FOR OBS. ERROR CORRELATION


!     VARIABLE     / TYPE /               MEANING
!     --------       ----                 ------
!     RCZR   ( 8)     R          COEFFICIENTS
!     RCXR   ( 8)     R          COEFFICIENTS
!     RCZRCOR( 2)     R
!     NRZPAR (10)     I
!     NRZVAR          I
!*

INTEGER_M :: NRZPAR(JPRZPAR)
REAL_B :: RCZR(JPCZR)
REAL_B :: RCXR(JPCZR)
REAL_B :: RCZRCOR(JPCZRCOR)
INTEGER_M :: NRZVAR
INTEGER_M :: NCZR
INTEGER_M :: NCXR
INTEGER_M :: NMXXENT
INTEGER_M :: NZA1
INTEGER_M :: NZA2


!     ------------------------------------------------------------------

END MODULE YOMEROB
