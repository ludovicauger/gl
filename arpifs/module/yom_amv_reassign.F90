MODULE YOM_AMV_REASSIGN

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!  Module containing structures and parameters used for the pressure
!  reassignment scheme for AMVs/SATOBs
!
!  November 2000    Niels Bormann
!======================================================================

INTEGER_M, PARAMETER     :: jpmax_nam_len=10     ! Length of predictor names
INTEGER_M, PARAMETER     :: jpmax_regfile_len=128! Length of correction file names
INTEGER_M, PARAMETER     :: jpmax_npreds=4       ! Maximum number of predictors
INTEGER_M, PARAMETER     :: jpmax_regfiles=20    ! Maximum number of correction files

TYPE amv_pc_info                 ! Structure for the pressure reassignment info
  INTEGER_M                              :: sat_id   ! Satellite ID
  REAL_B                                 :: sat_lon  ! Satellite longitude
  INTEGER_M                              :: comp_method ! AMV comp. method
  INTEGER_M                              :: npreds   ! Number of predictors
  CHARACTER(LEN=jpmax_nam_len), DIMENSION(jpmax_npreds) :: pred_name
  REAL_B, DIMENSION(0:jpmax_npreds)      :: coef     ! Coefficients
END TYPE amv_pc_info

TYPE(amv_pc_info), ALLOCATABLE, DIMENSION(:)            :: tpc_info
  ! Array containing the reassignment info to be used

INTEGER_M                :: npc_info  ! Number of reassignment infos to be used

END MODULE YOM_AMV_REASSIGN
