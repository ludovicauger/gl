!     ###########################
      MODULE MODI_FLOOD_INTERCEPT
!     ###########################
!
!
INTERFACE
!
!
      SUBROUTINE FLOOD_INTERCEPT(PFF,PRR,PSR,PPFLOOD,PRRNOF,PSRNOF)
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)   :: PFF     !Floodplain fraction at the surface [-]
!
REAL, DIMENSION(:), INTENT(IN)   :: PRR     !Rainfall rate [kg/m²/s]
REAL, DIMENSION(:), INTENT(IN)   :: PSR     !Snowfall rate [kg/m²/s]
!
REAL, DIMENSION(:), INTENT(OUT)  :: PRRNOF  !Rainfall rate not intercepted by the Floodplains [kg/m²/s]
REAL, DIMENSION(:), INTENT(OUT)  :: PSRNOF  !Snowfall rate not intercepted by the Floodplains [kg/m²/s]
REAL, DIMENSION(:), INTENT(OUT)  :: PPFLOOD ! Intercepted precipitation [kg/m²/s]
!
END SUBROUTINE FLOOD_INTERCEPT
!
!
END INTERFACE
!
!
END MODULE MODI_FLOOD_INTERCEPT
!     ##########################################################################

      SUBROUTINE FLOOD_INTERCEPT(PFF,PRR,PSR,PPFLOOD,PRRNOF,PSRNOF)
!     ##########################################################################
!
!!****  *FLOOD_INTERCEPT*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the new rainfall and snowfall rate after floodplains
!     interception. Also, give the precipitation rate intercepted.
!         
!     
!!**  METHOD
!!    ------
!
!     Direct calculation
!
!!    EXTERNAL
!!    --------
!
!     None
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!    Decharme et al. (2008)
!!      
!!    AUTHOR
!!    ------
!!	B. Decharme           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    25/05/08 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)   :: PFF     !Floodplain fraction at the surface [-]
!
REAL, DIMENSION(:), INTENT(IN)   :: PRR     !Rainfall rate [kg/m²/s]
REAL, DIMENSION(:), INTENT(IN)   :: PSR     !Snowfall rate [kg/m²/s]
!
REAL, DIMENSION(:), INTENT(OUT)  :: PRRNOF  !Rainfall rate not intercepted by the Floodplains [kg/m²/s]
REAL, DIMENSION(:), INTENT(OUT)  :: PSRNOF  !Snowfall rate not intercepted by the Floodplains [kg/m²/s]
REAL, DIMENSION(:), INTENT(OUT)  :: PPFLOOD ! Intercepted precipitation [kg/m²/s]
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------
PPFLOOD(:) = 0.0
!-------------------------------------------------------------------------------
!
PSRNOF(:) = PSR(:) * (1.-PFF(:))
PRRNOF(:) = PRR(:) * (1.-PFF(:))
!
! We make the hypothesis that the snowfall melts instantaneously 
! when it reaches the floodplains
!
PPFLOOD(:) = (PSR(:) + PRR(:)) * PFF(:)
!-------------------------------------------------------------------------------
!
END SUBROUTINE FLOOD_INTERCEPT





