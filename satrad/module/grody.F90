!+ GRODY microwave surface emissivity coefficients
!
MODULE GRODY
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  !
  ! Description:
  ! GRODY contains 6 grody coefficients for computing microwave
  ! surface emissivity. 
  ! R.Saunders Apr 98
  !
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            01/05/2000  Original code.
  ! 2            21/08/2000  plandfastem added for land mw emissivity model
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

  REAL(KIND=JPRB) ::  plandfastem(6,jppf) ! GRODY microwave surface emissivity coefficients
  REAL(KIND=JPRB) ::  rgrody(6,jppf) ! GRODY microwave surface emissivity coefficients

! End of module arguments


!-----End of header-----------------------------------------------------
!
END MODULE GRODY
