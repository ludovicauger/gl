!     ######################
      MODULE MODD_SNOW_PAR
!     ######################
!
!!****  *MODD_SNOW_PAR* - declaration of parameters related
!!                          to the snow parameterization
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to specify  the 
!     parameters related to the surface parameterization of snow.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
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
!--------------------------------------------------------------------------------
! Snow on the ground:
!--------------------------------------------------------------------------------
!
! Snow emissivity:
!
REAL, PARAMETER       :: XEMISSN = 1.0  ! (-)
!
! Critical value of the equivalent water content
! of the snow reservoir for snow fractional coverage and albedo computations
!
REAL, PARAMETER       :: XWCRN = 10.0   ! (kg m-2)
!
! Critical value of snow emissivity
!
REAL, PARAMETER       :: XEMCRIN = 0.98
!
! Roughness length of pure snow surface 
!
REAL, PARAMETER       :: XZ0SN = 0.001  ! (m)
!
! Roughness length for heat of pure snow surface 
!
REAL, PARAMETER       :: XZ0HSN = 0.0001! (m)
!
! Minimum and maximum values of the albedo of snow:
!
REAL, PARAMETER       :: XANSMIN = 0.50 ! (-)
REAL, PARAMETER       :: XANSMAX = 0.85 ! (-)
!
! Minimum and maximum values of the albedo of permanet snow/ice:
!
REAL, PARAMETER       :: XAGLAMIN = 0.8 ! (-)
!
! Snow aging coefficients (albedo and Force-Restore density):
!
REAL, PARAMETER       :: XANS_TODRY    = 0.008     ! (-) 
REAL, PARAMETER       :: XANS_T        = 0.240     ! (-)
!
! Minimum and maximum values of the density of snow 
! for Force-Restore snow option
!
REAL, PARAMETER       :: XRHOSMIN = 100.  ! (kg m-3)
REAL, PARAMETER       :: XRHOSMAX = 300.  ! (kg m-3)
!
! Minimum and maximum values of the density of snow 
! for ISBA-ES snow option
!
REAL, PARAMETER       :: XRHOSMIN_ES =  50.  ! (kg m-3)
REAL, PARAMETER       :: XRHOSMAX_ES = 750.  ! (kg m-3)
!
! ISBA-ES Critical snow depth at which snow grid thicknesses constant
!
REAL, PARAMETER                      :: XSNOWCRITD = 0.03  ! (m)
!                                       
! ISBA-ES Minimum total snow depth for model 
!
REAL, PARAMETER                      :: XSNOWDMIN = 0.000001  ! (m)
!                                       
! Maximum Richardson number limit for very stable conditions using the ISBA-ES 'RIL' option
!
REAL, PARAMETER                      :: X_RI_MAX = 0.20
!                                       
! ISBA-ES Maximum snow liquid water holding capacity (fraction by mass) parameters:
!
REAL, PARAMETER                      :: XWSNOWHOLDMAX2   = 0.10  ! (-) 
REAL, PARAMETER                      :: XWSNOWHOLDMAX1   = 0.03  ! (-)
REAL, PARAMETER                      :: XSNOWRHOHOLD     = 200.0 ! (kg/m3)
!
END MODULE MODD_SNOW_PAR












