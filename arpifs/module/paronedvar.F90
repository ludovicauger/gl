MODULE PARONEDVAR

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

INTEGER (KIND=JPIM), PARAMETER :: NMAX_CHANNELS = 30  ! max. number of channels

INTEGER (KIND=JPIM), PARAMETER :: N_MAX      = 20    ! max. number of 1d-var iterations
INTEGER (KIND=JPIM), PARAMETER :: NPRED_BIAS =  3    ! polyn. degree for bias correction
INTEGER (KIND=JPIM), PARAMETER :: N_MODE     =  0

INTEGER (KIND=JPIM), PARAMETER :: NMAX_SATSENS = 10   ! max. number of satellites*sensors

REAL (KIND=JPRB) :: RT_MIN = 100.0_JPRB             ! minimum allowed T, see satrad/module/rttov_const
REAL (KIND=JPRB) :: RT_MAX = 350.0_JPRB             ! maximum allowed T
REAL (KIND=JPRB) :: RQ_MIN = 1.0E-10_JPRB           ! minimum allowed q
REAL (KIND=JPRB) :: RQ_MAX = 0.373_JPRB             ! maximum allowed q

REAL (KIND=JPRB), PARAMETER :: RMISSING_ANGLE= -999.0_JPRB

END MODULE PARONEDVAR
