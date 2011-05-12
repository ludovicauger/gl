!     #########################
      MODULE MODI_INIT_FROM_DATA_SEAFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
!
      SUBROUTINE INIT_FROM_DATA_SEAFLUX_n(PSST)
!
REAL, DIMENSION(:),   OPTIONAL, INTENT(OUT)   :: PSST
!
END SUBROUTINE INIT_FROM_DATA_SEAFLUX_n
!
END INTERFACE
!
END MODULE MODI_INIT_FROM_DATA_SEAFLUX_n
!
!-------------------------------------------------------------------------------
!
!     ##############################################################
      SUBROUTINE INIT_FROM_DATA_SEAFLUX_n(PSST)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################################
!
!!**** *CONVERT_COVER* convert surface cover classes into secondary 
!!                     physiographic variables for SEAFLUX
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    P. Le Moigne        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original   09/2007
!     
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_TYPE_DATE_SURF
USE MODD_DATA_SEAFLUX_n,    ONLY : NTIME, XDATA_SST, TDATA_SST

!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
REAL, DIMENSION(:),   OPTIONAL, INTENT(OUT)   :: PSST
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER :: ITIME
INTEGER :: ILUOUT
!-------------------------------------------------------------------------------
!
!*    1.      TIME INITIALIZATION
!             -------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_FROM_DATA_SEAFLUX_N',0,ZHOOK_HANDLE)
ITIME = NTIME
ITIME = 1
!
!*    2.       VARIABLES
!              ---------
!
! sea surface temperature
! -----------------------
!
IF (PRESENT(PSST)) PSST(:) =  XDATA_SST (:,ITIME)
IF (PRESENT(PSST)) PSST(:) =  XDATA_SST (:,1)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_FROM_DATA_SEAFLUX_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_FROM_DATA_SEAFLUX_n
