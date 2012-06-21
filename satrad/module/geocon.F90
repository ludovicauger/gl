!+  Satellite geometry constants
!
MODULE GEOCON
#include "tsmbkind.h" 
  
  ! Description:
  ! Set up Satellite geometry constants.
  !
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            01/05/2000  Original code.
  !
  ! Code description:
  ! Language:              Fortran 90.
  ! Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".
  
  ! Module used
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jpnsat        ! Total max sats to be used

  IMPLICIT NONE
  

  ! Module arguments:

  !Global arrays:
  REAL_B :: htsat(jpnsat)  ! Satellite altitude in km
  REAL_B :: ratoe(jpnsat)  ! Ratio satellite-orbit/earth radii

  ! End of module arguments


!-----End of header-----------------------------------------------------


END MODULE GEOCON
