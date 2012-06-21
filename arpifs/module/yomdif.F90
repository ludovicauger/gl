MODULE YOMDIF

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! CFIELD : name of field
! CXREF  : prefixe of field
! NNIVO  : level of field
! NRETGP : 1 if return in grid point space

INTEGER(KIND=JPIM), PARAMETER :: JPMAXFI=300
CHARACTER (LEN = 16) ::  CFIELD(JPMAXFI)
CHARACTER (LEN = 8) ::  CXREF(JPMAXFI)
INTEGER(KIND=JPIM) :: NNIVO(JPMAXFI)
INTEGER(KIND=JPIM) :: NRETGP

!     ------------------------------------------------------------------
END MODULE YOMDIF
