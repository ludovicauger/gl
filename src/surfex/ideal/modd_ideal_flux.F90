!     ######################
      MODULE MODD_IDEAL_FLUX
!     ######################
!
!!****  *MODD_IDEAL_FLUX * - Defines the quantities for ideal surface fluxes.
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!	    V. Masson   * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
!
REAL                              :: XFREQ      ! frequency of surface forcing
INTEGER                           :: NFORC      ! number of surface forcing instants
!
REAL, DIMENSION(:),   ALLOCATABLE :: XSFTH      ! hourly data of heat surface flux        (W/m2)
REAL, DIMENSION(:),   ALLOCATABLE :: XSFTQ      ! hourly data of water vapor surface flux (kg/m2/s)
REAL, DIMENSION(:,:), ALLOCATABLE :: XSFTS      ! hourly data of scalar surface flux      (kg/m2/s)
REAL, DIMENSION(:),   ALLOCATABLE :: XSFCO2     ! hourly data of CO2 surface flux         (kg/m2/s)
REAL, DIMENSION(:),   ALLOCATABLE :: XTSRAD     ! radiative temperature (K)
CHARACTER(LEN=5)                  :: CUSTARTYPE ! type of computation for friction
                                                ! 'USTAR'
                                                ! 'Z0   '
REAL, DIMENSION(:),   ALLOCATABLE :: XUSTAR     ! hourly data of friction                 (m2/s2)
REAL                              :: XZ0M       ! roughness length for momentum           (m)
REAL                              :: XALB       ! albedo (-)
REAL                              :: XEMIS      ! emissivity (-)
!
!-------------------------------------------------------------------------------
!
END MODULE MODD_IDEAL_FLUX
