!**************************************************************
Function rtlimb_g_lat(lat_in_deg)

  ! Description:
  ! calculate the value of gravity as a function of latitude
  !

  Use rtlimb_const, Only :    &
        grave,               &
        flatt,               &
        rearth,              &
        pi,                  &
        omega

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

  Real(Kind=jprb) :: rtlimb_g_lat

  ! input
  Real(Kind=jprb), Intent(in) :: lat_in_deg   

  ! local
  Real(Kind=jprb) :: lat_in_rad
  Real(Kind=jprb) :: fac
  Real(Kind=jprb) :: beta
  Real(Kind=jprb) :: eta

  Real(Kind=jprb) :: zhook_handle

  !====================================================== 

  If (lhook) Call dr_hook('RTLIMB_G_LAT',0,zhook_handle)

  !
  ! calculate the lat in radians
  !      

  lat_in_rad= lat_in_deg*pi/180.0_jprb

  ! Latitude dependence of earth's gravity at surface
  !  international gravity formula
  fac    = (omega**2*(rearth*1000._jprb))/grave
  beta   = 5*fac/2 - flatt - 17*fac*flatt/14
  eta    = flatt * (5*fac - flatt)/8
  rtlimb_g_lat  = grave * (1 + beta * Sin(lat_in_rad)**2 + eta * Sin(2.0_jprb*lat_in_rad)**2)

  If (lhook) Call dr_hook('RTLIMB_G_LAT',1,zhook_handle)

  Return

End Function rtlimb_g_lat
