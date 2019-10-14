MODULE yomsizeof


USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

INTEGER(KIND=JPIM) :: sizeof_int4
INTEGER(KIND=JPIM) :: sizeof_int
INTEGER(KIND=JPIM) :: sizeof_real
INTEGER(KIND=JPIM) :: sizeof_dp
INTEGER(KIND=JPIM) :: sizeof_logical

INTEGER(KIND=JPIM) :: some_int4
INTEGER(KIND=JPIM) :: some_int
REAL(KIND=JPRD) ::    some_real
REAL(KIND=JPRH) :: some_dp
logical some_logical

END MODULE yomsizeof
