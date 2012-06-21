!+ GRODY microwave surface emissivity coefficients
!
MODULE GRODYK
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  !
  ! Description:
  ! K of 6 coefficients for computing microwave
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
  jpchpf          ! Max no. profiles * chans

  IMPLICIT NONE

  ! Module arguments:
  
  ! Global arrays:

  REAL(KIND=JPRB) ::  plandfastem(6,jpchpf) ! TL of GRODY microwave surface emissivity coefficients

! End of module arguments


!-----End of header-----------------------------------------------------
!
END MODULE GRODYK
