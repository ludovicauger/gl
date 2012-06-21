!+ Transmittance coefficients
!
MODULE TAUCFN
#include "tsmbkind.h" 

  ! Description:
  ! Stores transmittance coefficients 
  ! each array as the shape:
  !   no. of coeffs * no. of press levels* no. of chans * no. of sats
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
  !   Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".
  
  ! Module used
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jplev  ,&     ! No. of pressure levels
  jpch   ,&     ! Max. no. of tovs channels
  jpnsat ,&     ! Total max sats to be used
  jpcofm ,&     ! Mixed gas coeffs (max)
  jpcofw ,&     ! Water vapour coeffs (max)
  jpcofo        ! Ozone coeffs (max)

  IMPLICIT NONE

  ! Module arguments:

  ! Global arrays:
  REAL_B :: cfm(jplev,jpch,jpnsat,jpcofm)  ! Mixed gas coeffs
  REAL_B :: cfw(jplev,jpch,jpnsat,jpcofw)  ! Water vapour coeffs 
  REAL_B :: cfo(jplev,jpch,jpnsat,jpcofo)  ! Ozone coeffs

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE TAUCFN


