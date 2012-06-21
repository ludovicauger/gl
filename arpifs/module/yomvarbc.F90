MODULE YOMVARBC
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
!   Paul Burton 2004/09/09 : Added parcom to type_varbc
!   Matt Szyndel2005/03/23 : Added MSG, MTSAT, FY-2
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB

USE PARCMA  , ONLY : JPMXTOCH 
USE YOMTVRAD, ONLY : MXSENSOR

IMPLICIT NONE

SAVE

! Table for administration of bias parameters
! -------------------------------------------
TYPE type_varbc
INTEGER(KIND=JPIM)          :: NPARAM       ! number of bias parameters
INTEGER(KIND=JPIM)          :: NBUFRID      ! buffer code for this satellite
INTEGER(KIND=JPIM)          :: NSENSOR      ! sensor id
INTEGER(KIND=JPIM)          :: NCHANNL      ! channel number
INTEGER(KIND=JPIM)          :: NCOUNT       ! active data count
REAL(KIND=JPRB)             :: OBSERR       ! rms obs error std dev
INTEGER(KIND=JPIM), POINTER :: NPREDCS(:)   ! list of predictors
REAL(KIND=JPRB), POINTER    :: APARAMS(:)   ! bias parameters
REAL(KIND=JPRB), POINTER    :: APARCOM(:,:) ! component of bias parameters
REAL(KIND=JPRB), POINTER    :: APARAM0(:)   ! background parameters
REAL(KIND=JPRB), POINTER    :: APARAM5(:)   ! trajectory parameters
REAL(KIND=JPRB), POINTER    :: BKGERR(:)    ! background error std dev
REAL(KIND=JPRB), POINTER    :: ACHGVAR(:,:) ! change-of-variable operator
REAL(KIND=JPRB), POINTER    :: ACVARIN(:,:) ! inverse change-of-variable
END TYPE type_varbc

TYPE(type_varbc), ALLOCATABLE :: YVARBC(:)

INTEGER(KIND=JPIM), PARAMETER :: JPMXNGROUP = 1000 ! maximum number of bias groups

INTEGER(KIND=JPIM) :: NOBGROUP  ! total number of bias parameter groups
INTEGER(KIND=JPIM) :: NOBPARAM  ! total number of bias parameters

REAL(KIND=JPRB)    :: AFJPCOST = 0.0_JPRB  ! background contribution to cost function

! Predictor information:
! ---------------------
!   JPMXNPRED     predictors are indexed from 0 to mxnpred
!   JPMXNPARAM    maximum number of bias parameters per group
!   CPREDDESC   predictor descriptions (for printing)
!   PPREDNORM   predictor normalization: global mean, stdv

INTEGER(KIND=JPIM), PARAMETER :: JPMXNPRED = 7
INTEGER(KIND=JPIM), PARAMETER :: JPMXNPARAM = JPMXNPRED + 1
CHARACTER(LEN=21),  PARAMETER :: CPREDDESC(0:JPMXNPRED) = &
                               & (/ '1 (constant)         ', &
                               &    '1000-300hPa thickness', &
                               &    '200-50hPa thickness  ', &
                               &    'T_skin               ', &
                               &    'total column water   ', &
                               &    '10-1hPa thickness    ', &
                               &    '50-5hPa thickness    ', &
                               &    'surface wind speed   ' /)
REAL(KIND=JPRB),    PARAMETER :: PPREDNORM(2,0:JPMXNPRED) = &
                               & RESHAPE(                        &
                               & (/     1.0_JPRB,   0.0_JPRB,    &
                               &     8750.0_JPRB, 446.0_JPRB,    &
                               &     8950.0_JPRB, 358.0_JPRB,    & 
                               &      285.0_JPRB,  20.5_JPRB,    &
                               &       23.0_JPRB,  17.8_JPRB,    &
                               &    14000.0_JPRB, 518.0_JPRB,    &
                               &    12100.0_JPRB, 278.0_JPRB,    &
                               &        6.0_JPRB,   3.6_JPRB /), &
                               & (/ 2, JPMXNPARAM /) )

!   arrays for computing predictor statistics

INTEGER(KIND=JPIM) :: MPREDXCNT(0:JPMXNPRED,0:JPMXNPRED)
INTEGER(KIND=JPIM), ALLOCATABLE :: MPREDXCNT_COMP(:,:,:) ! MPREDXCNT partial sum
REAL(KIND=JPRB)    :: APREDMEAN(0:JPMXNPRED)
REAL(KIND=JPRB)    :: APREDXCOV(0:JPMXNPRED,0:JPMXNPRED)
REAL(KIND=JPRB), ALLOCATABLE :: APREDMEAN_COMP(:,:) ! APREDMEAN partial sum
REAL(KIND=JPRB), ALLOCATABLE :: APREDXCOV_COMP(:,:,:) ! APREDXCOV ""    ""

! Group definitions
! -----------------
LOGICAL :: LBC_HIRS, LBC_MSU, LBC_SSU, LBC_AMSUA, LBC_AMSUB
LOGICAL :: LBC_SSMI, LBC_METEOSAT, LBC_GOESIMG, LBC_AIRS
LOGICAL :: LBC_FY2 , LBC_MTSATIMG, LBC_MSG
LOGICAL :: LBC_RAD1C(0:MXSENSOR,JPMXTOCH)          
LOGICAL :: LBC_PRED_RAD1C(0:MXSENSOR,JPMXTOCH,0:JPMXNPRED)

! Initialisation options
! ----------------------
LOGICAL            :: LCOLDSTART  ! force a cold start on all parameters
                                  ! cold start configuration options:
INTEGER(KIND=JPIM) :: NCS_CONFIG  !   0: set cold-start parameters to zero
                                  !   1: use predictor coefficients
                                  !      from file when available
! Background constraints
! ----------------------
LOGICAL            :: LBGCONSTR
INTEGER(KIND=JPIM) :: NBG_HIRS, NBG_MSU, NBG_SSU
INTEGER(KIND=JPIM) :: NBG_AMSUA, NBG_AMSUB, NBG_SSMI
INTEGER(KIND=JPIM) :: NBG_METEOSAT, NBG_GOESIMG, NBG_AIRS
INTEGER(KIND=JPIM) :: NBG_MSG     , NBG_MTSATIMG, NBG_FY2
INTEGER(KIND=JPIM) :: NBG_RAD1C(0:MXSENSOR,JPMXTOCH,0:JPMXNPRED)

! Cloud cover switch & maximum percentage 
! ------------------------------
LOGICAL            :: LCLDCOVER_AIRS ! AIRS VISNIR cloud cover masking
INTEGER(KIND=JPIM) :: NCLDCOVER_AIRS ! AIRS VISNIR cloud cover maximum percentage

! Constant VARBC switch 
! --------------------
LOGICAL            :: LCONSTANT_VARBC ! VARBC constant over time

END MODULE YOMVARBC
