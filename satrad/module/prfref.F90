!+ Reference profile in transmittance calculation
!
MODULE PRFREF
#include "tsmbkind.h" 
  ! Description:
  ! Reference profile in transmittance calculation for each stored instrument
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
  REAL_B :: pref(jplev,jpnsat)   ! Reference pressure profile in hPa
  REAL_B :: tref(jplev,jpnsat)   ! Ref. temperature profile for humidity in K
  REAL_B :: wref(jplev,jpnsat)   ! Ref. specific humidity profile in kg/kg
  REAL_B :: tozref(jplev,jpnsat) ! Ref. temperature profile for ozone in K
  REAL_B :: ozref(jplev,jpnsat)  ! Reference ozone profile in ppmv

! End of module arguments

!-----End of header-----------------------------------------------------

END MODULE PRFREF



