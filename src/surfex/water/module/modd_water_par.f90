!     ######################
      MODULE MODD_WATER_PAR
!     ######################
!
!!****  *MODD_WATER_PAR* - declaration of parameters related
!!                          to the water parameterization
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to specify  the 
!     parameters related to the surface parameterization of sea or
!     water.
!
!!
!!      
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2004                     
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE
!
REAL, PARAMETER       :: XALBWAT =  0.135
!                        water global albedo (option "UNIF")
REAL, PARAMETER       :: XALBSCA_WAT =  0.06
!                        water diffuse albedo
!
REAL, PARAMETER       :: XEMISWAT =  0.98
!                        water emissivity
!
!-------------------------------------------------------------------------------
!
END MODULE MODD_WATER_PAR












