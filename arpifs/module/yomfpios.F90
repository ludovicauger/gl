MODULE YOMFPIOS

USE PARKIND1  ,ONLY : JPIM
USE PARFPOS  , ONLY : JPOSDOM

IMPLICIT NONE

SAVE

!     CFPFN : partial output filenames (filenames without extensions)
!     NFPDIGITS : number of digits for time stamp extension
!                 If negative the NFPDIGITS is used as abs(NFPDIGITS) without
!                 the character "+" preceeding it. This facility enables to
!                 make file names like boundary files in some sense.
!     NFPXFLD : max. number of fields to be extracted at once
!     NFPWRITE : 0 = do not write output files 
!                1 = write output files (normal behaviour)
!     CFPCLIFNAME filename of climatology file on target geometry
!     CFPSFXFNAME filename of surfex climatology file on target geometries
!     LPGDFWR : write Surfex PGD file or not
!     LHISFWR : write SURFEX historic data or not

CHARACTER(LEN=180) :: CFPFN(JPOSDOM)
CHARACTER(LEN=180) :: CFPCLIFNAME(JPOSDOM)
CHARACTER(LEN=180) :: CFPSFXFNAME(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPDIGITS
INTEGER(KIND=JPIM) :: NFPXFLD
INTEGER(KIND=JPIM) :: NFPWRITE
LOGICAL            :: LFPPGDFWR
LOGICAL            :: LFPHISFWR

!     ------------------------------------------------------------------
END MODULE YOMFPIOS
