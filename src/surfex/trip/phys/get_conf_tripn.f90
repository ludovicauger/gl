!######spl
MODULE MODI_GET_CONF_TRIP_n
!################
!
!
INTERFACE
!
      SUBROUTINE GET_CONF_TRIP_n (OFLOOD_TRIP, PTSTEP_COUPLING)
!
!
!*      0.1    declarations of arguments
!
LOGICAL,INTENT(OUT), OPTIONAL :: OFLOOD_TRIP
REAL,   INTENT(OUT), OPTIONAL :: PTSTEP_COUPLING
!
END SUBROUTINE GET_CONF_TRIP_n
!
!
END INTERFACE
!
!
END MODULE MODI_GET_CONF_TRIP_n
!
!######spl
SUBROUTINE GET_CONF_TRIP_n(OFLOOD_TRIP, PTSTEP_COUPLING)
!#######################################################
!
!!**** *GET_CONF_TRIP_n* get the configuration of TRIP
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    B. Decharme         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    05/2008
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_TRIP_n,           ONLY : LFLOODT, XTSTEP_COUPLING
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
LOGICAL,INTENT(OUT), OPTIONAL :: OFLOOD_TRIP
REAL,   INTENT(OUT), OPTIONAL :: PTSTEP_COUPLING
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
!----------------------------------------------------------------------------
!
IF(PRESENT(OFLOOD_TRIP)) OFLOOD_TRIP = LFLOODT
!
IF(PRESENT(PTSTEP_COUPLING))PTSTEP_COUPLING = XTSTEP_COUPLING
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE GET_CONF_TRIP_n
