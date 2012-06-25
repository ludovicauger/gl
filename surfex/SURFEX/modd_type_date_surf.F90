!     #################
      MODULE MODD_TYPE_DATE_SURF
!     #################
!
!!****  *MODD_TYPE_DATE* - declaration of temporal types
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to define
!      the time types. 
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      NONE 
!!
!!    REFERENCE
!!    --------- 
!!      Book2 of documentation of Meso-NH (module MODD_TYPE_DATE)
!!       
!!    AUTHOR
!!    ------
!!	P. Jabouille   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    11/08/97                      
!!      17/10/2011 : P.Marguinaud : Initialize date structures
!!                   to avoid endless loop in add_forecast_to_date_surf.F90
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
!
IMPLICIT NONE
!
TYPE DATE
INTEGER :: YEAR   = 0
INTEGER :: MONTH  = 0
INTEGER :: DAY    = 0
END TYPE DATE
!
TYPE DATE_TIME
TYPE (DATE) :: TDATE 
REAL :: TIME = 0.
END TYPE DATE_TIME 
!
END MODULE MODD_TYPE_DATE_SURF
