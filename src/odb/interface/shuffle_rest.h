SUBROUTINE shuffle_rest(kpoolno, kandat, kantim, &
                        kddr, pddr, LDtransform, knumtsl, knmxupd)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: kpoolno, kandat, kantim, kddr, knumtsl, knmxupd
REAL(KIND=JPRB)   , intent(in) :: pddr(kddr)
logical  , intent(in) :: LDtransform
END SUBROUTINE shuffle_rest
