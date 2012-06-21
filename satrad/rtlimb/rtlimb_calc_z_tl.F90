!********************************************************
Subroutine rtlimb_calc_z_tl(profile, profile_tl)
	   
  ! Description:
  ! TL of calculate geometric heights from geopotential
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      Jan 2004  Original - Niels Bormann (based on Sean Healy's routine)
  !--------------------------------------------------------------

  Use rtlimb_const, Only :    &
        gravity

  Use rtlimb_types, Only :    &
        profile_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_e_rad.h"
#include "rtlimb_g_lat.h"

  ! subroutine args. 
  Type(profile_Type), Intent(in)     :: profile
  Type(profile_Type), Intent(inout)  :: profile_tl
		       
  ! local variables
  Integer(Kind=jpim) :: i
  Real(Kind=jprb)    :: grat
  Real(Kind=jprb)    :: gradius

  Real(Kind=jprb)    :: zhook_handle

  !================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_Z_TL',0,zhook_handle)

  grat   = rtlimb_g_lat(profile%lat) / gravity   
  gradius = rtlimb_e_rad(profile%lat)
  profile_tl%z(:) = 0.0_jprb

  !
  ! calculate the geometric heights 
  !

  Do i = 1, profile%nlevels

     If (profile%zg(i) > 0.0_jprb  ) Then
     
       profile_tl%z(i) = grat/(grat - profile%zg(i)/gradius)**2*profile_tl%zg(i)

     Endif


  End Do

  If (lhook) Call dr_hook('RTLIMB_CALC_Z_TL',1,zhook_handle)

  Return
    
     
End Subroutine rtlimb_calc_z_tl
