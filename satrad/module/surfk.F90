!+ K of surface variables
!
MODULE SURFK
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! K of surface variables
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
  jpchpf        ! Max no. of profs * chans used

  IMPLICIT NONE

  ! Module arguments:

  ! Global arrays:
! INTEGER_M :: nlevsf(jpchpf)   ! Index of nearest std press level at/below 
!                             ! surface.
! INTEGER_M :: nstype(jpchpf)   ! Surface type index; 1=sea, 2=land.
! REAL_B    :: fracps(jpchpf)   ! Fraction of std press level interval by which 
!                             ! surface is above level NLEVSF.
! REAL_B    :: surfw(jpchpf)    ! Surface windspeed m/s
! REAL_B    :: surfd(jpchpf)    ! Surface winddirection deg

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE SURFK

