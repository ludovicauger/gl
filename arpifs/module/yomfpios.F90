MODULE YOMFPIOS

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     NFPXFLD : max. number of fields to be extracted at once
!     NFPWRITE : 0 = do not write output files 
!                 1 = write output files (normal behaviour)
!     NFPADDING : 0 = no padding of "missing" data by a given value
!                 1 = padding of "missing" data by a given value
!                     (incl : filtering of these values in the computation of norms)

INTEGER(KIND=JPIM) :: NFPXFLD
INTEGER(KIND=JPIM) :: NFPWRITE
INTEGER(KIND=JPIM) :: NFPADDING

!     ------------------------------------------------------------------
END MODULE YOMFPIOS
