!     ##########################
      MODULE MODD_DATA_SEAFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
!
!!****  *MODD_DATA_SEAFLUX - declaration of SEAFLUX surface parameters for SEAFLUX scheme
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	P. Le Moigne  *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       09/2007
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
USE MODD_TYPE_DATE_SURF
!      
IMPLICIT NONE

TYPE DATA_SEAFLUX_t
!-------------------------------------------------------------------------------
!
TYPE (DATE_TIME), POINTER, DIMENSION(:)  :: TDATA_SST  ! date of sst field 
!
!-------------------------------------------------------------------------------
!
  REAL, POINTER, DIMENSION(:,:)  :: XDATA_SST       ! sea surface temperature for
!                                                   ! each grid mesh                   (-)
!
!-------------------------------------------------------------------------------
!
  INTEGER                        :: NTIME           ! number of time data
!                                                   ! for SST
!
!-------------------------------------------------------------------------------
!
  LOGICAL                        :: LSST_DATA       ! flag to use SST data
!
!-------------------------------------------------------------------------------
END TYPE DATA_SEAFLUX_t

TYPE(DATA_SEAFLUX_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DATA_SEAFLUX_MODEL

INTEGER, POINTER :: NTIME=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XDATA_SST=>NULL()
TYPE (DATE_TIME), POINTER, DIMENSION(:)  :: TDATA_SST=>NULL()
LOGICAL, POINTER :: LSST_DATA=>NULL()

CONTAINS

SUBROUTINE DATA_SEAFLUX_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DATA_SEAFLUX_N:DATA_SEAFLUX_GOTO_MODEL',0,ZHOOK_HANDLE)
DATA_SEAFLUX_MODEL(KFROM)%XDATA_SST=>XDATA_SST
DATA_SEAFLUX_MODEL(KFROM)%TDATA_SST=>TDATA_SST
!
! Current model is set to model KTO
NTIME=>DATA_SEAFLUX_MODEL(KTO)%NTIME
XDATA_SST=>DATA_SEAFLUX_MODEL(KTO)%XDATA_SST
TDATA_SST=>DATA_SEAFLUX_MODEL(KTO)%TDATA_SST
LSST_DATA=>DATA_SEAFLUX_MODEL(KTO)%LSST_DATA

IF (LHOOK) CALL DR_HOOK('MODD_DATA_SEAFLUX_N:DATA_SEAFLUX_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DATA_SEAFLUX_GOTO_MODEL

END MODULE MODD_DATA_SEAFLUX_n
