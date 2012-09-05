MODULE YOESRTM

USE PARKIND1  ,ONLY : JPIM
USE PARSRTM   ,ONLY : JPGMAX

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!     Parameters relevant to AER's RRTM-SW radiation scheme: Part 2

!     20110610 JJMorcrette

!     Modified to allow possibilities of different g-point numbers.  
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JPGPT
INTEGER(KIND=JPIM) :: JPGSW

INTEGER(KIND=JPIM) :: NG16
INTEGER(KIND=JPIM) :: NG17
INTEGER(KIND=JPIM) :: NG18
INTEGER(KIND=JPIM) :: NG19
INTEGER(KIND=JPIM) :: NG20
INTEGER(KIND=JPIM) :: NG21
INTEGER(KIND=JPIM) :: NG22
INTEGER(KIND=JPIM) :: NG23
INTEGER(KIND=JPIM) :: NG24
INTEGER(KIND=JPIM) :: NG25
INTEGER(KIND=JPIM) :: NG26
INTEGER(KIND=JPIM) :: NG27
INTEGER(KIND=JPIM) :: NG28
INTEGER(KIND=JPIM) :: NG29

INTEGER(KIND=JPIM) :: NGN(JPGMAX), NGBSW(JPGMAX)

!     ------------------------------------------------------------------
END MODULE YOESRTM

