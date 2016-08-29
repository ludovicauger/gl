module rttov_ec_settings

! Settings for RTTOV. Initially for complex cloudy IR, but it may be
! appropriate for clear-sky options to go here too.

! History:
! Version   Date        Comment
! -------   ----        -------
!           25/06/2013   First version (Alan Geer)
!           17/06/2014   added min_cfrac (S. Migliorini)

use parkind1,  only: jprb, jpim

implicit none

! Settings for complex cloudy IR
integer(kind=jpim) :: ice_optical_properties_scheme = 3_jpim ! 1=Hex, 2=Aggregates, 3=Baran scheme
integer(kind=jpim) :: ice_diameter_scheme           = 2_jpim ! N/A to Baran scheme; 2=Wyser
real(kind=jprb)    :: min_liquid_cloud              = 1.0E-10_JPRB ! [g/m^3]
real(kind=jprb)    :: min_ice_cloud                 = 1.0E-3_JPRB  ! [g/m^3]
real(kind=jprb)    :: min_cfrac                     = 1.0E-3_JPRB  
real(kind=jprb)    :: min_cape_convection           = 250._JPRB ! [J/kg]

end module rttov_ec_settings
