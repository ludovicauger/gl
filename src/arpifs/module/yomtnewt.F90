MODULE YOMTNEWT

!     ------------------------------------------------------------------

!*     Global arrays and variables for the truncated Newton algorithm

!         LIDMODEL = .true. => Replace tl-model by identity operator

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

LOGICAL :: LIDMODEL

END MODULE YOMTNEWT
