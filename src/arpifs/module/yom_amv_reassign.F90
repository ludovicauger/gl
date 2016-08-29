MODULE YOM_AMV_REASSIGN

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!  Module containing structures and parameters used for the pressure
!  reassignment scheme for AMVs/SATOBs

!  November 2000    Niels Bormann
!======================================================================

INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_NAM_LEN=10     ! Length of predictor names
INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_REGFILE_LEN=128! Length of correction file names
INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_NPREDS=4       ! Maximum number of predictors
INTEGER(KIND=JPIM), PARAMETER     :: JPMAX_REGFILES=60    ! Maximum number of correction files

TYPE AMV_PC_INFO                 ! Structure for the pressure reassignment info
INTEGER(KIND=JPIM)                              :: SAT_ID   ! Satellite ID
REAL(KIND=JPRB)                                 :: SAT_LON  ! Satellite longitude
INTEGER(KIND=JPIM)                              :: COMP_METHOD ! AMV comp. method
INTEGER(KIND=JPIM)                              :: NPREDS   ! Number of predictors
CHARACTER(LEN=JPMAX_NAM_LEN), DIMENSION(JPMAX_NPREDS) :: PRED_NAME
REAL(KIND=JPRB), DIMENSION(0:JPMAX_NPREDS)      :: COEF     ! Coefficients
END TYPE AMV_PC_INFO

TYPE(AMV_PC_INFO), ALLOCATABLE, DIMENSION(:)            :: TPC_INFO
  ! Array containing the reassignment info to be used

INTEGER(KIND=JPIM)                :: NPC_INFO  ! Number of reassignment infos to be used

END MODULE YOM_AMV_REASSIGN
