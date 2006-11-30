!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_calcrad( &
     nchannels,   & ! in
     nprofiles,   & ! in
     nlevels,     & ! in
     channels,    & ! in
     lprofiles,   & ! in
     profiles,    & ! in
     coeffs,      & ! in
     rad_layer    ) ! out
  ! Description:
  ! To convert an array of atmospheric temperatures
  !   to planck radiances in many channels
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !
  ! Method: Uses band correction factors to convert T to radiance
  !         which have been precomputed for each channel and are read from
  !         the RT coefficient file.
  !
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! 1.0    04/11/2003  Original, adapted from rttov_calcrad for limb requirements (N Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       profile_Type 

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim), Intent(in)  :: nprofiles	 ! number of profiles
  Type(profile_Type), Intent(in), Target :: profiles(nprofiles)! profiles
  Type(rtlimb_coef),  Intent(in)  :: coeffs	 ! coefficients (Planck)
  Integer(Kind=jpim), Intent(in)  :: nchannels  ! Number of processed radiances
  Integer(Kind=jpim), Intent(in)  :: nlevels    ! Number of levels
  Integer(Kind=jpim), Intent(in)  :: channels(nchannels)  ! Array of channel indices.
  Integer(Kind=jpim), Intent(in)  :: lprofiles(nchannels) ! Array of profile indices.
  Real(Kind=jprb),    Intent(out) :: rad_layer(nlevels, nchannels) ! layer radiances
  ! radiances are expressed in mw/cm-1/ster/sq.m
  ! and temperatures in Kelvin

  !local variables:
  Real(Kind=jprb)    :: t_effective    ! effective temperature
  Integer(Kind=jpim) :: chan,i,lev  ! loop indices
  Integer(Kind=jpim) :: iprof

  Real(Kind=jprb)    :: zhook_handle

  !- End of header ------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_CALCRAD',0,zhook_handle)

  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     chan = channels(i)

     iprof = lprofiles(i)

     Do lev = 1, nlevels
        t_effective = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan)     &
           &             * profiles( iprof )%cgt(lev)
        rad_layer(lev,i) = coeffs%planck1(chan) / &
           &  ( Exp( coeffs%planck2(chan)/t_effective ) - 1.0_jprb )
     End Do

  End Do

  If (lhook) Call dr_hook('RTLIMB_CALCRAD',1,zhook_handle)

  Return

End Subroutine rtlimb_calcrad
