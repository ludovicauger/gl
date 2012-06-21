!+ Constants for tovs channels
!
MODULE TOVCHN
#include "tsmbkind.h" 

  ! Description:
  ! Constants for tovs channels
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
  !    Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".

  ! Module used
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jpch   ,&     ! Max. no. of tovs channels
  jpnsat        ! Total max sats to be used

  IMPLICIT NONE


  ! Module arguments:

  ! Global arrays:
  REAL_B :: wvnum(jpch,jpnsat)  ! Wavenumber in cm**-1
  REAL_B :: bcon1(jpch,jpnsat)  ! 1st PLANCK function constant in mW/m**2/sr/cm**-4
  REAL_B :: bcon2(jpch,jpnsat)  ! 2nd PLANCK function constant in K/cm**-1
  REAL_B :: tc1(jpch,jpnsat)    ! Band correction coefficient: offset in K
  REAL_B :: tc2(jpch,jpnsat)    ! Band correction coefficient: slope in K/K
  REAL_B :: gamma(jpch,jpnsat)  ! "gamma factor" transmittance corrections

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE TOVCHN
