!**********************************************************
Function rtlimb_e_rad(lat_in_deg)

  ! Description:
  ! calculate the effective radius used to map from geopotential to 
  ! geometric heights (List,1968),Smithsonian Met Tables.
  !

  Use rtlimb_const, Only :    &
        pi

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_g_lat.h"

  Real(kind=jprb) :: rtlimb_e_rad

  ! input

  Real(Kind=jprb), Intent(in) :: lat_in_deg

  ! Local

  Real(Kind=jprb) :: gval,lat_in_rad,dg_dz

  Real(Kind=jprb) :: zhook_handle

!======================================

  If (lhook) Call dr_hook('RTLIMB_E_RAD',0,zhook_handle)

  ! function
      
  ! surface gravity at location

  gval=rtlimb_g_lat(lat_in_deg)

  ! lat in radians

  lat_in_rad = lat_in_deg*pi/180.0_jprb

  dg_dz= &
    3.085462E-6_jprb+ &
    2.27E-9_jprb*COS(2.0_jprb*lat_in_rad)- &
    2.0E-12_jprb*COS(4.0_jprb*lat_in_rad)

  rtlimb_e_rad=2.0_jprb*gval/dg_dz

  If (lhook) Call dr_hook('RTLIMB_E_RAD',1,zhook_handle)

  Return

End Function rtlimb_e_rad
