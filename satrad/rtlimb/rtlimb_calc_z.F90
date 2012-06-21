!********************************************************
Subroutine rtlimb_calc_z(profile)
	   
  ! Description:
  ! calculate geometric heights from geopotential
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

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

#include "rtlimb_e_rad.h"
#include "rtlimb_g_lat.h"

  ! subroutine args. 
  Type(profile_Type), Intent(inout)  :: profile
		       
  ! local variables

  Integer(Kind=jpim) :: i
  Real(Kind=jprb)    :: grat
  Real(Kind=jprb)    :: gradius

  Real(Kind=jprb)    :: zhook_handle

  !================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_Z',0,zhook_handle)

  grat   = rtlimb_g_lat(profile%lat) / gravity        
  gradius = rtlimb_e_rad(profile%lat)
  profile%z = badval

  !
  ! calculate the geometric heights 
  !

  Do i = 1, profile%nlevels
 
     If (profile%zg(i) > 0.0_jprb  ) Then

       profile%z(i) = profile%zg(i)/(grat - profile%zg(i)/gradius)

     Endif

  End Do

  If (lhook) Call dr_hook('RTLIMB_CALC_Z',1,zhook_handle)

  Return
         
End Subroutine rtlimb_calc_z
