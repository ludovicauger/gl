!+ Reference profile in transmittance calculation
!
MODULE PRFREF
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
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
  REAL(KIND=JPRB) :: pref(jplev,jpnsat)   ! Reference pressure profile in hPa
  REAL(KIND=JPRB) :: tref(jplev,jpnsat)   ! Ref. temperature profile for humidity in K
  REAL(KIND=JPRB) :: wref(jplev,jpnsat)   ! Ref. specific humidity profile in kg/kg
  REAL(KIND=JPRB) :: tozref(jplev,jpnsat) ! Ref. temperature profile for ozone in K
  REAL(KIND=JPRB) :: ozref(jplev,jpnsat)  ! Reference ozone profile in ppmv

! End of module arguments

!-----End of header-----------------------------------------------------

END MODULE PRFREF



