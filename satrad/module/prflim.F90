!+ Atmospheric profile limits
!
MODULE PRFLIM
#include "tsmbkind.h" 

  ! Description:
  ! Atmospheric profile limits in T Q and O3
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
  jpnsat ,&     ! Total max sats to be used
  jplev         ! No. of pressure levels

  IMPLICIT NONE

  ! Global arrays:
  REAL_B :: tmax(jplev,jpnsat)   ! Maximum temperature limit  (K)
  REAL_B :: tmin(jplev,jpnsat)   ! Minimum temperature limit  (K)
  REAL_B :: qmax(jplev,jpnsat)   ! Maximum specific humidity limit  (g/kg)
  REAL_B :: qmin(jplev,jpnsat)   ! Minimum specific humidity limit (g/kg)
  REAL_B :: ozmax(jplev,jpnsat)  ! Maximum ozone limit (ppmv)
  REAL_B :: ozmin(jplev,jpnsat)  ! Minimum ozone limit (ppmv)
  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE PRFLIM
