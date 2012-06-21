!+	microwave ocean surface emissivity model fastem
!
MODULE EMISMW
#include "tsmbkind.h" 
  !
  ! Description:
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            01/05/2000  Original code.
  ! 2            21/08/2000  Number of mw emissivity coeffs increased 59 to 140 Stephen English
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

  !
  IMPLICIT NONE


  ! Module arguments:

  ! Global scalars:
  REAL_B :: freqghz	! Observation frequency in ghz
  REAL_B :: pcc		! Cosine of zenith angle
  REAL_B :: pc2		! Square cosine of zenith angle
  REAL_B :: ps2		! Square sine of zenith angle

  ! Global arrays:
  REAL_B :: emc(140)		! Emissivity model data
  !		 permittivity model data (lamkaouchi model)
!    [1-3]: Temperature polynomial coefficients for Tau1 - Lamkaouchi (1997)
!    [4-7]: Temperature polynomial coefficients for Tau2 - Lamkaouchi (1997)
!   [8-11]: Temperature polynomial coefficients for Del1 - Lamkaouchi (1997)
!  [12-15]: Temperature polynomial coefficients for Del2 - Lamkaouchi (1997)
!  [16-17]: Temperature polynomial coefficients for static permittivity - Lamkaouchi (1997)
!  [18-19]: Temperature polynomial coefficients for infinite freq. permittivity - Lamkaouchi (1997)
!     [20]: Stored value of Pi  - temporary, use RTTOV pi when available.
!     [21]: Scaling factor for small scale correction - see English (2000)
!     [22]: First coefficient in Monahan foam model (neutral stability)  - see English (2000)
!     [23]: Power coefficient in Monahan foam model (neutral stability)  - see English (2000)
!  [24-41]: Horizontal polarisation coefficients Fastem version 1
!  [42-59]: Vertical polarisation coefficients Fastem version 1
!  [60-77]: Horizontal polarisation coefficients Fastem version 1
!  [78-95]: Vertical polarisation coefficients Fastem version 1
! Remainder only when angle parameterisation used
! [96-116]: Horizontal polarisation effective angle correction
![117-137]: Vertical polarisation effective angle correction
!    [138]: Scaling factor for Cox and Munk total roughness
!    [139]: Gradient of slope variance with frequency
!    [140]: Slope variance at Frequency=zero

  INTEGER_M :: mpol(jpch,jpnsat) ! Polarisation of each channel
  ! 		MPOL=0:  0.5*(V+H)
  ! 		MPOL=1: polarisation angle=90-incidence angle
  ! 		MPOL=2: polarisation angle=incidence angle
  !		MPOL=3: vertical polarisation
  ! 		MPOL=4: horizontal polarisation

  !     End of module arguments

!-----End of header-----------------------------------------------------


END MODULE EMISMW
