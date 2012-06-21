!+ GRODY microwave surface emissivity coefficients
!
MODULE GRODYTL
#include "tsmbkind.h" 
  !
  ! Description:
  ! TL of 6 coefficients for computing microwave
  ! surface emissivity using coherent surface scattering model.
  ! See Bauer and Grody.
  ! S. English Aug 2000
  !
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            16/08/2000  Original code.
  !
  ! Code description:
  ! Language:              Fortran 90.
  ! Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".

  ! Module used
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jppf          ! Max no. profiles

  IMPLICIT NONE

  ! Module arguments:
  
  ! Global arrays:

  REAL_B ::  plandfastem(6,jppf) ! TL of GRODY microwave surface emissivity coefficients

! End of module arguments


!-----End of header-----------------------------------------------------
!
END MODULE GRODYTL
