!     ######################
      MODULE MODD_PACK_CH_ISBA
!     ######################
!
!!****  *MODD_PACK_CH_ISBA - declaration of packed surface parameters for chemistry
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
!!	A. Boone   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       20/09/02
!
!*       0.   DECLARATIONS
!             ------------
!
!
IMPLICIT NONE
!-------------------------------------------------------------------------------
!
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_SOILRC_SO2 ! for SO2 deposition
REAL, ALLOCATABLE, DIMENSION(:)    :: XP_SOILRC_O3  ! for SO2 deposition
REAL, ALLOCATABLE, DIMENSION(:,:)  :: XP_DEP        ! deposition velocity
!
!-------------------------------------------------------------------------------
!
END MODULE MODD_PACK_CH_ISBA

