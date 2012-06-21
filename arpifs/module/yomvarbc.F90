MODULE yomvarbc
!-----------------------------------------------------------------------
!   YOMVARBC - Module for variational bias correction
!
!   Purpose. 
!   --------
!   Define data structures and parameters to support
!   variational bias correction
!
!   Author.
!   -------
!   Dick Dee (ECMWF)
!
!   Modifications.
!   --------------
!   Original    2004/03/19
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB

USE parcma  , ONLY : JPMXTOCH 
USE yomtvrad, ONLY : MXSENSOR

IMPLICIT NONE

SAVE

! Table for administration of bias parameters
! -------------------------------------------
TYPE type_varbc
INTEGER(KIND=JPIM)          :: nparam      ! number of bias parameters
INTEGER(KIND=JPIM)          :: bufrid      ! buffer code for this satellite
INTEGER(KIND=JPIM)          :: sensor      ! sensor id
INTEGER(KIND=JPIM)          :: channl      ! channel number
INTEGER(KIND=JPIM)          :: ncount      ! active data count
REAL(KIND=JPRB)             :: obserr      ! rms obs error std dev
INTEGER(KIND=JPIM), POINTER :: predcs(:)   ! list of predictors
REAL(KIND=JPRB), POINTER    :: params(:)   ! bias parameters
REAL(KIND=JPRB), POINTER    :: param0(:)   ! background parameters
REAL(KIND=JPRB), POINTER    :: param5(:)   ! trajectory parameters
REAL(KIND=JPRB), POINTER    :: bkgerr(:)   ! background error std dev
REAL(KIND=JPRB), POINTER    :: chgvar(:,:) ! change-of-variable operator
REAL(KIND=JPRB), POINTER    :: cvarin(:,:) ! inverse change-of-variable
END TYPE type_varbc

TYPE(type_varbc), ALLOCATABLE :: yvarbc(:)

INTEGER(KIND=JPIM), PARAMETER :: mxngroup = 1000 ! maximum number of bias groups

INTEGER(KIND=JPIM) :: nobgroup  ! total number of bias parameter groups
INTEGER(KIND=JPIM) :: nobparam  ! total number of bias parameters

REAL(KIND=JPRB)    :: fjpcost = 0.0_JPRB  ! background contribution to cost function

! Predictor information:
! ---------------------
!   mxnpred    predictors are indexed from 0 to mxnpred
!   mxnparam   maximum number of bias parameters per group
!   preddesc   predictor descriptions (for printing)
!   prednorm   predictor normalization: global mean, stdv

INTEGER(KIND=JPIM), PARAMETER :: mxnpred = 7
INTEGER(KIND=JPIM), PARAMETER :: mxnparam = mxnpred + 1
CHARACTER(LEN=21),  PARAMETER :: preddesc(0:mxnpred) = &
                               & (/ '1 (constant)         ', &
                               &    '1000-300hPa thickness', &
                               &    '200-50hPa thickness  ', &
                               &    'T_skin               ', &
                               &    'total column water   ', &
                               &    '10-1hPa thickness    ', &
                               &    '50-5hPa thickness    ', &
                               &    'surface wind speed   ' /)
REAL(KIND=JPRB),    PARAMETER :: prednorm(2,0:mxnpred) = &
                               & RESHAPE(                        &
                               & (/     1.0_JPRB,   0.0_JPRB,    &
                               &     8750.0_JPRB, 446.0_JPRB,    &
                               &     8950.0_JPRB, 358.0_JPRB,    & 
                               &      285.0_JPRB,  20.5_JPRB,    &
                               &       23.0_JPRB,  17.8_JPRB,    &
                               &    14000.0_JPRB, 518.0_JPRB,    &
                               &    12100.0_JPRB, 278.0_JPRB,    &
                               &        6.0_JPRB,   3.6_JPRB /), &
                               & (/ 2, mxnparam /) )

!   arrays for computing predictor statistics

INTEGER(KIND=JPIM) :: predxcnt(0:mxnpred,0:mxnpred)
REAL(KIND=JPRB)    :: predmean(0:mxnpred)
REAL(KIND=JPRB)    :: predxcov(0:mxnpred,0:mxnpred)

! Group definitions
! -----------------
LOGICAL :: lbc_HIRS, lbc_MSU, lbc_SSU, lbc_AMSUA, lbc_AMSUB
LOGICAL :: lbc_SSMI, lbc_METEOSAT, lbc_GOESIMG, lbc_AIRS
LOGICAL :: lbc_rad1c(0:MXSENSOR,JPMXTOCH)          
LOGICAL :: lbc_pred_rad1c(0:MXSENSOR,JPMXTOCH,0:MXNPRED)

! Initialisation options
! ----------------------
LOGICAL            :: lcoldstart  ! force a cold start on all parameters
                                  ! cold start configuration options:
INTEGER(KIND=JPIM) :: ncs_config  !   0: set cold-start parameters to zero
                                  !   1: use predictor coefficients
                                  !      from file when available
! Background constraints
! ----------------------
LOGICAL            :: lbgconstr
INTEGER(KIND=JPIM) :: nbg_HIRS, nbg_MSU, nbg_SSU
INTEGER(KIND=JPIM) :: nbg_AMSUA, nbg_AMSUB, nbg_SSMI
INTEGER(KIND=JPIM) :: nbg_METEOSAT, nbg_GOESIMG, nbg_AIRS
INTEGER(KIND=JPIM) :: nbg_rad1c(0:MXSENSOR,JPMXTOCH,0:MXNPRED)

END MODULE yomvarbc
