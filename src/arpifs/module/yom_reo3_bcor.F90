MODULE YOM_REO3_BCOR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!  Module containing structures and parameters used for bias correction
!  of ozone data (reo3)

!  April 2003       Antje Dethof
!======================================================================

INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_NAM_LEN=12     ! Length of predictor/inst names
INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_REGFILE_LEN=128! Length of correction file names
INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_NPREDS=1       ! Maximum number of predictors

TYPE REO3_BC_INFO                 ! Structure for o3 bias correction info
INTEGER(KIND=JPIM)                              :: SAT_ID    ! Satellite ID
INTEGER(KIND=JPIM)                              :: SENSOR    ! Sensor ID
INTEGER(KIND=JPIM)                              :: VARNO     ! Variable Number
INTEGER(KIND=JPIM)                              :: NPREDS    ! Number of predictors
CHARACTER(LEN=JPMAX_NAM_LEN), DIMENSION(JPMAX_NPREDS) :: PRED_NAME
REAL(KIND=JPRB), DIMENSION(JPMAX_NPREDS)        :: PRED_MIN(JPMAX_NPREDS)
!                                       ! min pred value to use
REAL(KIND=JPRB), DIMENSION(JPMAX_NPREDS)        :: PRED_MAX(JPMAX_NPREDS)
!                                       ! max pred value to use
CHARACTER(LEN=JPMAX_NAM_LEN)         :: BCOR_INST ! Name of instrument 
!                                                     used for bcor
REAL(KIND=JPRB), DIMENSION(0:JPMAX_NPREDS)      :: COEF      ! Coefficients
END TYPE REO3_BC_INFO

TYPE(REO3_BC_INFO), ALLOCATABLE, DIMENSION(:)            :: O3BC_INFO
TYPE(REO3_BC_INFO), ALLOCATABLE, DIMENSION(:)            :: CH4BC_INFO
  ! Array containing the bcor info to be used

INTEGER(KIND=JPIM)                :: NBC_INFO  ! Number of reassignment infos to be used
INTEGER(KIND=JPIM)                :: NCH4BC_INFO  ! Number of reassignment infos to be used

END MODULE YOM_REO3_BCOR
