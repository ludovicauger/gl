!********************************************************
Subroutine rtlimb_calc_z_ad(profile, profile_ad)
	   
  ! Description:
  ! AD of calculate geometric heights from geopotential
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
  Type(profile_Type), Intent(inout)  :: profile_ad
		       
  ! local variables

  Integer(Kind=jpim) :: i
  Real(Kind=jprb)    :: grat
  Real(Kind=jprb)    :: gradius

  Real(Kind=jprb)    :: zhook_handle

  !================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_Z_AD',0,zhook_handle)

  grat   = rtlimb_g_lat(profile%lat) / gravity    
  gradius = rtlimb_e_rad(profile%lat)

  !
  ! calculate the geometric heights
  !

  Do i = profile%nlevels, 1, -1

     If (profile%zg(i) > 0.0_jprb  ) Then

        profile_ad%zg(i) = profile_ad%zg(i)                         &
          &   + grat/(grat - profile%zg(i)/gradius)**2 * profile_ad%z(i)
        profile_ad%z(i) = 0.0_jprb

     Endif

  Enddo

  If (lhook) Call dr_hook('RTLIMB_CALC_Z_AD',1,zhook_handle)

  Return
       
End Subroutine rtlimb_calc_z_ad
