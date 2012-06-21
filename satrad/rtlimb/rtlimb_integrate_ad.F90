!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_integrate_ad( &
     switchrad,       & ! in 
     nchannels,       & ! in
     nprofiles,       & ! in
     nlevels,         & ! in
     channels,        & ! in
     lprofiles,       & ! in
     profiles,        & ! in
     profiles_ad,     & ! inout
     coef,            & ! in
     auxrad ,         & ! in
     tau_layer_ad,    & ! out
     rad ,            & ! in
     rad_ad           ) ! inout


! Adjoint Variables 
! tau_layer_ad       | initialised inside this routine
!
! profiles_ad        | initialised before calling

  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       profile_Type       ,&
       radiance_Type      ,&
       radiance_aux 

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

#include "rtlimb_calcbt_ad.h"
#include "rtlimb_calcrad_ad.h"

  !subroutine arguments:
  Logical,             Intent(in)    :: switchrad  ! true if input is BT
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Integer(Kind=jpim),  Intent(in)    :: nlevels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Type(rtlimb_coef),   Intent(in)    :: coef
  Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles)
  Type(radiance_Type), Intent(in)    :: rad
  Type(radiance_aux),  Intent(in)    :: auxrad
  Type(profile_Type),  Intent(inout) ,Target   :: profiles_ad(nprofiles)
  Real(Kind=jprb),     Intent(inout) :: tau_layer_ad(nlevels,nchannels)
  Type(radiance_Type), Intent(inout) :: rad_ad ! in because of mem allocation


  !local variables:
  Real(Kind=jprb)    :: meanrad_up_ad

  Real(Kind=jprb)    :: rad_layer_ad(nlevels, nchannels)
  Real(Kind=jprb)    :: rad_up_ad(nlevels, nchannels)

  Integer(Kind=jpim) :: i, lev

  Real(Kind=jprb)    :: zhook_handle

  !-------------------------------------------------------------------------------
  ! Initialise

  If (lhook) Call dr_hook('RTLIMB_INTEGRATE_AD',0,zhook_handle)

  rad_layer_ad(:,:) = 0.0_jprb
  rad_up_ad(:,:) = 0.0_jprb
  meanrad_up_ad = 0.0_jprb
  tau_layer_ad(:,:)  = 0.0_jprb

  !-----------------------------------------------
  !7. convert radiances to brightness temperatures
  !-----------------------------------------------


! if input AD unit is temperature, convert it in radiance
  if ( switchrad )  then
    Call rtlimb_calcbt_ad( &
       nchannels, & ! in
       channels,  & ! in
       coef,      & ! in
       rad,       & ! in
       rad_ad     ) ! inout
  endif

  !-------------------------------------
  !2. calculate atmospheric contribution
  !-------------------------------------
  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     rad_up_ad(nlevels,i) = rad_up_ad(nlevels,i) + rad_ad % clear(i)

     !2.2 layers between standard pressure levels
     !-------------------------------------------
     
     Do lev = nlevels, 2, -1
        ! Note: In contrast to RTTOV radiances are layer quantities, 
        ! so no averaging required

        rad_up_ad(lev-1,i) = rad_up_ad(lev-1,i) + rad_up_ad(lev,i)
        meanrad_up_ad = meanrad_up_ad           + rad_up_ad(lev,i)

        rad_layer_ad(lev,i)   = rad_layer_ad(lev,i) +             &
             &  ( auxrad%tau(lev-1,i)    - auxrad%tau(lev,i) ) * meanrad_up_ad 
        tau_layer_ad(lev-1,i) = tau_layer_ad(lev-1,i) +           &
             &  auxrad%layer(lev,i)                          * meanrad_up_ad 
        tau_layer_ad(lev,i)   = tau_layer_ad(lev,i) -           &
             &  auxrad%layer(lev,i)                          * meanrad_up_ad 
        meanrad_up_ad = 0.0_jprb
     End Do

  End Do

  !2.1 layer above top pressure level
  !----------------------------------
  Where ( channels(:) /= 0 )
    rad_layer_ad(1,:) = rad_layer_ad(1,:)     &
      + ( 1.0_jprb-auxrad%tau(1,1:nchannels) )*rad_up_ad(1,:)
    tau_layer_ad(1,:) = tau_layer_ad(1,:)-auxrad%layer(1,:) *    rad_up_ad(1,:)
    rad_up_ad(1,:)    = 0._jprb
  End Where

  !----------------------------
  !1. calculate layer radiances
  !----------------------------

  Call rtlimb_calcrad_ad( &
       nchannels,   & ! in
       nprofiles,   & ! in
       nlevels,     & ! in
       channels,    & ! in
       lprofiles,   & ! in
       profiles,    & ! in
       profiles_ad, & ! inout
       coef,        & ! in
       auxrad%layer,& ! in
       rad_layer_ad    ) ! in

  If (lhook) Call dr_hook('RTLIMB_INTEGRATE_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_integrate_ad
