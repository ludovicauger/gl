MODULE YOMFPIOS

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     NFPXFLD : max. number of fields to be extracted at once
!     NFPWRITE : 0 = do not write output files 
!                1 = write output files (normal behaviour)

INTEGER(KIND=JPIM) :: NFPXFLD
INTEGER(KIND=JPIM) :: NFPWRITE

!     ------------------------------------------------------------------
END MODULE YOMFPIOS
