!+ TL of IR cloud variables
!
MODULE IRCLDTL
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! TL of IR cloud variables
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
  jppf          ! Max no. profiles

  IMPLICIT NONE

  ! Global arrays:
! INTEGER_M :: nlevcd(jppf)   ! Index of nearest std press level at/below 
                            ! cloud top.
! REAL_B    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.

  ! End of module arguments


!-----End of header-----------------------------------------------------


END MODULE IRCLDTL


