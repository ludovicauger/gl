module yhlrad

use parkind1  ,only : jpim, jprb 

implicit none

save 

!     Purpose:
!     --------

!     VARIABLES FOR THE HIRLAM RADIATION SCHEME.
!     THIS MODULE REPLACES HIRLAM'S COMRAD.inc.

!     IT CONTAINS THE FORMER COMMON BLOCKS
!        - COMRAD
!        - COMRAD2
!        - COMREFF
!
!
!     Modifications:
!     --------------
!     02-Jun-2005 S.Niemela       Original version for ARPEGE/IFS/ALADIN.      
!                              a) mtabm moved to SUHLRAD
!                              b) csur2  not used --> removed.
!                                 cetyp  not used --> removed.
!                                 chybcr not used --> removed.
!                                 remx   not used --> removed. 
!                                 cemc1  not used --> removed.
!                                 cemc2  not used --> removed.
!
!     03-Oct-2005 S.Niemela    a) ceqt not needed in YHLRAD
!                                 ---> removed.
!                              b) Some parameters not used by HLRADIA.
!                                 List of removed:
!                                 c10e,cem1,cem2,cem3,cem4,ctrmin
!     End modifications
!     ------------------------------------------------------
! ntabm         :
! cqpmin        :  Minimum water path length.
! cpat          :  Scaling factor involved in calculating water
!                  path in cm of precipitable water.
! ckilgr        :  Conversion factor from kilo to gram.
! csur1,csur3   :  Emission constants for surface flux calculations. 
! cosmin        :
! cdegr         :
! cosd          :  Cosine of the sun's declination.
! sind          :  Sine of the sun's declination.
! cpatsh        :
! caadry        :
! caahum        :
! cbbdry        :
! cbbhum        :
! sa            :  Solar radiative flux on top of the atmosphere
!                  as a funtion of day of the year.
! csac          :
! cfrac1        :
! cfrac2        :
! caak          :
! cask          :
! cpf           :
! cpc           :  Coefficient associated with cooling rate below clouds.
! cpsref        :  Reference pressure (Pa).
! cdpsur        :
! crefrad       :
! shtab(1:nlev) :  Table applied in humid clear air absorbtion.

! cqco2         :  Carbon dioxide mass mixing ratio
! ceml[1-4]     :  Water vapor line (&p-type continuum) 
!                  emissivity parameters.
! cpate and,
! ceme[1-5][a-b]:  Water vapor e-type continuum emissivity parameters
! cpatc and,
! cemc[1-4][a-b]:  Carbon dioxide emissivity parameters
! ca[1-5]       :  Coefficients for water vapour line and 
!                  continuum absorption overlap factor.
! cb[1-5]       :  Coefficients for water vapour and carbon dioxide 
!                  overlap factor.
! cemadd        :  Contribution of other factors than H2O line absorption
!                  to single-layer clear-sky emissivity.
!
!
! Following parameters are needed in definition of 
! the effective radius parameterization.
!
! cmmy, remn, creland, cresea, b10a, b10b, b11, b12, b13a, b13b,
! b14, a1, a2, a3

! ---------------
! HIRLAM'S COMRAD
! ---------------
integer(kind=jpim) :: ntabm
!
real(kind=jprb) :: cqpmin
real(kind=jprb) :: cpat
real(kind=jprb) :: ckilgr
real(KIND=JPRB) :: csur1
real(kind=jprb) :: csur3
real(kind=jprb) :: cosmin
real(kind=jprb) :: cdegr
real(kind=jprb) :: cosd
real(kind=jprb) :: sind
real(kind=jprb) :: cpatsh
real(kind=jprb) :: caadry
real(kind=jprb) :: caahum
real(kind=jprb) :: cbbdry
real(kind=jprb) :: cbbhum
real(kind=jprb) :: sa
real(kind=jprb) :: csac
real(kind=jprb) :: cfrac1
real(kind=jprb) :: cfrac2
real(kind=jprb) :: caak
real(kind=jprb) :: cask
real(kind=jprb) :: cpf
real(kind=jprb) :: cpc
real(kind=jprb) :: cpsref
real(kind=jprb) :: cdpsur
real(kind=jprb) :: crefrad
real(kind=jprb), allocatable :: shtab(:)

! ----------------
! HIRLAM'S COMRAD2
! ----------------
real(kind=jprb) :: cqco2
real(kind=jprb) :: ceml1
real(kind=jprb) :: ceml2
real(kind=jprb) :: ceml3
real(kind=jprb) :: ceml4
real(kind=jprb) :: cpate
real(kind=jprb) :: ceme1a
real(kind=jprb) :: ceme2a
real(kind=jprb) :: ceme1b
real(kind=jprb) :: ceme2b
real(kind=jprb) :: ceme3b
real(kind=jprb) :: ceme4b
real(kind=jprb) :: ceme5b
real(kind=jprb) :: cpatc
real(kind=jprb) :: cemc1a
real(kind=jprb) :: cemc2a
real(kind=jprb) :: cemc3a
real(kind=jprb) :: cemc1b
real(kind=jprb) :: cemc2b
real(kind=jprb) :: cemc3b
real(kind=jprb) :: cemc4b
real(kind=jprb) :: ca1
real(kind=jprb) :: ca2
real(kind=jprb) :: ca3
real(kind=jprb) :: ca4
real(kind=jprb) :: ca5
real(kind=jprb) :: cb1
real(kind=jprb) :: cb2
real(kind=jprb) :: cb3
real(kind=jprb) :: cb4
real(kind=jprb) :: cb5
real(kind=jprb) :: cemadd

! ----------------
! HIRLAM'S COMREFF
! ----------------
real(kind=jprb) :: cmmy
real(kind=jprb) :: remn
real(kind=jprb) :: creland
real(kind=jprb) :: cresea
real(kind=jprb) :: b10a
real(kind=jprb) :: b10b
real(kind=jprb) :: b11
real(kind=jprb) :: b12
real(kind=jprb) :: b13a
real(kind=jprb) :: b13b
real(kind=jprb) :: b14
real(kind=jprb) :: a1
real(kind=jprb) :: a2
real(kind=jprb) :: a3

end module yhlrad
