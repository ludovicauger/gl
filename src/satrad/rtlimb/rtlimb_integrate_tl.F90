!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_integrate_tl( &
     nchannels,       & ! in
     nprofiles,       & ! in
     nlevels,         & ! in
     channels,        & ! in
     lprofiles,       & ! in
     profiles,        & ! in
     profiles_tl,     & ! in
     coef,            & ! in
     auxrad ,         & ! in
     tau_layer_tl,    & ! in
     rad ,            & ! in
     rad_tl           ) ! inout

  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       profile_Type       ,&
       radiance_Type      ,&
       radiance_aux

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

#include "rtlimb_calcbt_tl.h"
#include "rtlimb_calcrad_tl.h"

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Integer(Kind=jpim),  Intent(in)    :: nlevels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Type(rtlimb_coef),   Intent(in)    :: coef
  Type(profile_Type),  Intent(in), Target :: profiles(nprofiles)
  Type(radiance_Type), Intent(in)    :: rad
  Type(radiance_aux),  Intent(in)    :: auxrad
  Type(profile_Type),  Intent(in), Target :: profiles_tl(nprofiles)
  Real(Kind=jprb),     Intent(in)    :: tau_layer_tl(nlevels,nchannels)
  Type(radiance_Type), Intent(inout) :: rad_tl ! in because of mem allocation

  !local variables:
  Real(Kind=jprb)    :: meanrad_up

  Real(Kind=jprb)    :: meanrad_up_tl

  Real(Kind=jprb)    :: rad_layer_tl(nlevels, nchannels)
  Real(Kind=jprb)    :: rad_up_tl(nlevels, nchannels)

  Integer(Kind=jpim) :: i,lev

  Real(Kind=jprb)    :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTEGRATE_TL',0,zhook_handle)

  !----------------------------
  !1. calculate layer radiances
  !----------------------------

  Call rtlimb_calcrad_tl( &
       nchannels,   & ! in
       nprofiles,   & ! in
       nlevels,     & ! in
       channels,    & ! in
       lprofiles,   & ! in
       profiles,    & ! in
       profiles_tl, & ! in
       coef,        & ! in
       auxrad%layer,& ! in
       rad_layer_tl    ) ! out


  !2.1 layer above top pressure level
  !----------------------------------
  !

  Where ( channels(:) /= 0 )
    rad_up_tl(1,:)   = rad_layer_tl(1,:) * ( 1.0_jprb-auxrad % tau(1,1:nchannels))-&
                        & auxrad%layer(1,1:nchannels) * tau_layer_tl(1,:) 
  End Where

  !-------------------------------------
  !2. calculate atmospheric contribution
  !-------------------------------------
  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     !2.2 layers between standard pressure levels
     !-------------------------------------------

     Do lev = 2, nlevels

        ! Note: In contrast to RTTOV radiances are layer quantities, 
        ! so no averaging required

        meanrad_up_tl = auxrad%layer(lev,i) * &
             &  ( tau_layer_tl(lev-1,i) - tau_layer_tl(lev,i) ) + &
             &  rad_layer_tl(lev,i) * &
             &  ( auxrad%tau(lev-1,i)    - auxrad%tau(lev,i)    ) 
        rad_up_tl(lev,i) = rad_up_tl(lev-1,i) + meanrad_up_tl

     End Do

     rad_tl % clear(i) = rad_up_tl(nlevels,i) 

  End Do

  !-----------------------------------------------
  !6. convert radiances to brightness temperatures
  !-----------------------------------------------

  Call rtlimb_calcbt_tl( &
       nchannels, & ! in
       channels,  & ! in
       coef,      & ! in
       rad,       & ! in
       rad_tl     ) ! inout
  
  If (lhook) Call dr_hook('RTLIMB_INTEGRATE_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_integrate_tl
