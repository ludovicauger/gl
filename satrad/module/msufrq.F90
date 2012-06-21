!+ Micro-wave channel frequencies
!
MODULE MSUFRQ
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! Micro-wave channel frequencies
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
  jpch   ,&     ! Max. no. of tovs channels
  jpnsat        ! Total max sats to be used

  IMPLICIT NONE

  ! Global arrays:
  REAL(KIND=JPRB) :: freq(jpch,jpnsat) ! Channel frequencies in ghz

  ! End of module arguments


!-----End of header-----------------------------------------------------


END MODULE MSUFRQ


