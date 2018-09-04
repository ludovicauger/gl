MODULE YOMFPOBJ

USE PARKIND1  ,ONLY : JPIM
USE PARFPOS  , ONLY : JPOSOBJ

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
! NFPOBJ   : number of fullpos objects
! NFPCONF  : configuration of each object
! CNAMELIST : namelist file for each object

INTEGER(KIND=JPIM) :: NFPOBJ=1
INTEGER(KIND=JPIM) :: NFPCONF(JPOSOBJ)
CHARACTER(LEN=256) :: CNAMELIST(JPOSOBJ)

!     ------------------------------------------------------------------
END MODULE YOMFPOBJ
