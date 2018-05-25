!------------------------------------------------------------------------------

MODULE modd_flake_albedo_ref
!
! a supprimer
!
! Modules used:

!USE modd_data_parameters, ONLY :      &
!    ireals                       ,  &! KIND-type parameter for real variables 
!    iintegers                        ! KIND-type parameter for "normal" integer variables  

!==============================================================================

IMPLICIT NONE

!==============================================================================
!
! Declarations
 
!  Albedo for water, ice and snow.
REAL , PARAMETER ::        &
    albedo_water_ref       = 0.07  ,  &! Water
!    albedo_whiteice_ref    = 0.60  ,  &! White ice
!    albedo_blueice_ref     = 0.10  ,  &! Blue ice
!    albedo_drysnow_ref     = 0.60  ,  &! Dry snow 
!    albedo_meltingsnow_ref = 0.10      ! Melting snow 
! After Tido Semmler  
   albedo_whiteice_ref    = 0.50  , & ! White ice
   albedo_blueice_ref     = 0.30  , & ! Blue ice
   albedo_drysnow_ref     = 0.87  , & ! Dry snow 
   albedo_meltingsnow_ref = 0.77      ! Melting snow 

!  Empirical parameters.
REAL , PARAMETER :: &
    c_albice_MR = 95.6          ! Constant in the interpolation formula for   
                                     ! the ice albedo (Mironov and Ritter 2004)

!==============================================================================

END MODULE modd_flake_albedo_ref
