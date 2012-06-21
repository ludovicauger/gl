!+ Atmospheric profile constants
!
MODULE PRFCON
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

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
  INTEGER(KIND=JPIM) :: nrttov     ! RTTOV version number
  INTEGER(KIND=JPIM) :: nlevw1     ! Upper level for water vapour extrapolation
  INTEGER(KIND=JPIM) :: nlevw2     ! Lower level for water vapour extrapolation
  INTEGER(KIND=JPIM) :: nlevw      ! Upper level for water vapour transmittance 
                        ! calculation (assumed transmittance=1. above this).
  LOGICAL :: advsnd     ! Advanced sounders flag

  REAL(KIND=JPRB) :: wmin          ! Min water vapour specific humidity; in g/kg
  REAL(KIND=JPRB) :: ozmin1        ! Minimum ozone value in ppmv set in rttvi

  ! Global arrays:
  REAL(KIND=JPRB) :: xpres(jplev)  ! Standard pressure levels for transmittance
                        ! (and, currently, radiative transfer)
                        ! calculation; from top down; in mb=hpa.
  REAL(KIND=JPRB) :: xpres2(jplev) ! XPRES**2; in mb^2.
  REAL(KIND=JPRB) :: dpres(jplev)  ! Intervals between standard pressure levels in mb. 
  REAL(KIND=JPRB) :: wpres3(jplev) ! (XPRES/REF.PRESS)**3,
                        ! where REF.PRESS = XPRES(NLEVW2+1)

  ! End of module arguments


!-----End of header-----------------------------------------------------


END MODULE PRFCON


