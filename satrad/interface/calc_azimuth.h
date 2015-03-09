INTERFACE

function calc_azimuth(lat,lon,latS,lonS) result(azm)

  use parkind1  ,only : JPIM     ,JPRB
  implicit none

  real(JPRB),intent(in)  :: lat
  real(JPRB),intent(in)  :: lon
  real(JPRB),intent(in)  :: latS
  real(JPRB),intent(in)  :: lonS
  real(JPRB) :: azm

end function calc_azimuth
END INTERFACE