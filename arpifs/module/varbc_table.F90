MODULE VARBC_TABLE
!-----------------------------------------------------------------------
!   VARBC_table - Module for variational bias correction
!   Purpose. 
!   --------
!   Set up some basic parameters for variational bias correction
!   Author.
!   -------
!   Alan Geer 11-Jun-2009 - Needed to avoid circular dependencies between 
!                           varbc_pred and varbc_setup
!   Modifications.
!   --------------
!   Paul Poli 03-Mar-2011 - Added jpmxnqcparms max number of VARBC QC params.
!
!------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC NOBGROUP, JPMXNGROUP, JPMXNQCPARMS,TYPE_VARBC,YVARBC,&
   &   CSTART_ZERO, CSTART_PRESCRIBED, CSTART_MODE

INTEGER(KIND=JPIM), PARAMETER :: JPMXNGROUP = 100000 ! max number of bias groups
INTEGER(KIND=JPIM) :: NOBGROUP   ! total number of bias groups
INTEGER(KIND=JPIM), PARAMETER :: JPMXNQCPARMS = 2 ! max number of VARBC QC params

! Cold start behaviour
INTEGER(KIND=JPIM), PARAMETER :: CSTART_ZERO=0, CSTART_PRESCRIBED=1, CSTART_MODE=2

! Table for administration of bias groups
! ---------------------------------------
TYPE TYPE_VARBC
  INTEGER(KIND=JPIM)          :: PREVDATE     ! previous date when group was encountered
  INTEGER(KIND=JPIM)          :: NPARAM       ! number of bias parameters
  INTEGER(KIND=JPIM)          :: NCOUNT       ! data count
  CHARACTER(LEN=8)            :: OBSCLASS     ! observation class
  CHARACTER(LEN=80)           :: GROUPKEY     ! class-dependent group description
  INTEGER(KIND=JPIM), POINTER :: NPREDCS(:)   ! list of predictors
  REAL(KIND=JPRB), POINTER    :: APARAMS(:)   ! bias parameters - latest estimate
  REAL(KIND=JPRB), POINTER    :: ZPARAMS(:)   ! bias parameters - prescribed values
  INTEGER(KIND=JPIM)          :: NCSTART      ! coldstart option
  LOGICAL                     :: LLBKGCON     ! flag for background constraint
  LOGICAL                     :: LLMASKRS     ! flag for radiosonde masking
  LOGICAL                     :: LLMASKCLD    ! flag for cloud-cover masking
  LOGICAL                     :: LLMODE       ! flag for mode correction
  LOGICAL                     :: LLINCR       ! flag for incremental solution
  LOGICAL, POINTER            :: LLCONST(:)   ! flag for constant parameters
  REAL(KIND=JPRB)             :: OBSERR       ! rms obs error
  REAL(KIND=JPRB), POINTER    :: BKGERR(:)    ! background error std dev
  REAL(KIND=JPRB), POINTER    :: APARAM0(:)   ! background parameter values
  REAL(KIND=JPRB), POINTER    :: APARAM5(:)   ! trajectory parameter valuess
  REAL(KIND=JPRB), POINTER    :: ACHGVAR(:,:) ! change-of-variable operator
  REAL(KIND=JPRB), POINTER    :: ACVARIN(:,:) ! inverse change-of-variable
  REAL(KIND=JPRB), POINTER    :: AGRAD(:)     ! gradient w/r to bias parameters
  REAL(KIND=JPRB), POINTER    :: AGRAD0(:)    ! initial gradient w/r to bias parameters
  INTEGER(KIND=JPIM), POINTER :: NHSTFGDEP(:) ! histogram of background departures
  REAL(KIND=JPRB)             :: DFGDEP       ! histogram range
  REAL(KIND=JPRB)             :: QCPARMS(JPMXNQCPARMS)   ! QC parameters
  INTEGER(KIND=JPIM), POINTER :: MPREDXCNT(:,:) ! number of observations per predictor covariance
  REAL   (KIND=JPRB), POINTER :: APREDMEAN(:)   ! mean predictor
  REAL   (KIND=JPRB), POINTER :: APREDXCOV(:,:) ! predictor covariance
END TYPE TYPE_VARBC

TYPE(TYPE_VARBC), ALLOCATABLE :: YVARBC(:)

END MODULE VARBC_TABLE
