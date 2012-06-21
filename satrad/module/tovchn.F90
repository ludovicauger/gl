!+ Constants for tovs channels
!
MODULE TOVCHN
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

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
  REAL(KIND=JPRB) :: wvnum(jpch,jpnsat)  ! Wavenumber in cm**-1
  REAL(KIND=JPRB) :: bcon1(jpch,jpnsat)  ! 1st PLANCK function constant in mW/m**2/sr/cm**-4
  REAL(KIND=JPRB) :: bcon2(jpch,jpnsat)  ! 2nd PLANCK function constant in K/cm**-1
  REAL(KIND=JPRB) :: tc1(jpch,jpnsat)    ! Band correction coefficient: offset in K
  REAL(KIND=JPRB) :: tc2(jpch,jpnsat)    ! Band correction coefficient: slope in K/K
  REAL(KIND=JPRB) :: gamma(jpch,jpnsat)  ! "gamma factor" transmittance corrections

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE TOVCHN
