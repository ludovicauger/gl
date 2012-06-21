!+ Atmospheric profile constants
!
MODULE PRFCON
#include "tsmbkind.h" 

  ! Description:
  ! Atmospheric profile constants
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
  jplev         ! No. of pressure levels

  IMPLICIT NONE

  ! Global scalars:
  INTEGER_M :: nrttov     ! RTTOV version number
  INTEGER_M :: nlevw1     ! Upper level for water vapour extrapolation
  INTEGER_M :: nlevw2     ! Lower level for water vapour extrapolation
  INTEGER_M :: nlevw      ! Upper level for water vapour transmittance 
                        ! calculation (assumed transmittance=1. above this).
  LOGICAL :: advsnd     ! Advanced sounders flag

  REAL_B :: wmin          ! Min water vapour specific humidity; in g/kg
  REAL_B :: ozmin1        ! Minimum ozone value in ppmv set in rttvi

  ! Global arrays:
  REAL_B :: xpres(jplev)  ! Standard pressure levels for transmittance
                        ! (and, currently, radiative transfer)
                        ! calculation; from top down; in mb=hpa.
  REAL_B :: xpres2(jplev) ! XPRES**2; in mb^2.
  REAL_B :: dpres(jplev)  ! Intervals between standard pressure levels in mb. 
  REAL_B :: wpres3(jplev) ! (XPRES/REF.PRESS)**3,
                        ! where REF.PRESS = XPRES(NLEVW2+1)

  ! End of module arguments


!-----End of header-----------------------------------------------------


END MODULE PRFCON


