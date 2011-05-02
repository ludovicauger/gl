!     #####################
      MODULE MODD_TYPE_SNOW
!     #####################
!
!!****  *MODD_TYPE_SNOW* - declaration of surface snow types
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to define
!      the surface snow types. 
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      NONE 
!!
!!    REFERENCE
!!    --------- 
!!       
!!    AUTHOR
!!    ------
!!	P. Jabouille   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    20/01/99                      
!!      F. solmon   01/06/00 adaptation for patch approach  (+1D)
!!      V. Masson   01/2004  surface externalization
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
!
IMPLICIT NONE
!
TYPE SURF_SNOW
CHARACTER(LEN=3)                :: SCHEME    ! snow scheme used
INTEGER                         :: NLAYER    ! number of layers
REAL, DIMENSION(:,:,:), POINTER :: WSNOW     ! snow (& liq. water) content (kg/m2)
REAL, DIMENSION(:,:,:), POINTER :: HEAT      ! heat content                (J/m2)
REAL, DIMENSION(:,:,:), POINTER :: T         ! temperature
REAL, DIMENSION(:,:,:), POINTER :: RHO       ! density
REAL, DIMENSION(:,:),   POINTER :: ALB       ! snow surface albedo
REAL, DIMENSION(:,:),   POINTER :: EMIS      ! snow surface emissivity
REAL, DIMENSION(:,:),   POINTER :: TS        ! snow surface temperature
END TYPE SURF_SNOW
!
END MODULE MODD_TYPE_SNOW


