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
  
  IMPLICIT NONE

  SAVE

  ! Module arguments:

  ! Global arrays:
  REAL_B, ALLOCATABLE :: cfm(:,:,:,:)  ! Mixed gas coeffs
  REAL_B, ALLOCATABLE :: cfw(:,:,:,:)  ! Water vapour coeffs 
  REAL_B, ALLOCATABLE :: cfo(:,:,:,:)  ! Ozone coeffs

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE TAUCFN


