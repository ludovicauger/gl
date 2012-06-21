!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_calcrad_tl( &
     nchannels,   & ! in
     nprofiles,   & ! in
     nlevels,     & ! in
     channels,    & ! in
     lprofiles,   & ! in
     profiles,    & ! in
     profiles_tl, & ! in
     coeffs,      & ! in
     rad_layer,   & ! in
     rad_layer_tl    ) ! out

  ! No TL on Rad Cosmic, tl = 0.
  !
  ! derivative of Planck function with respect to temperature is
  !
  !                                     C2 * Nu 
  !              C1 * C2 * Nu**4 * Exp( ------- )
  !                                        T    
  ! B'(T,Nu) = ------------------------------------- dT
  !                     (      C2 * Nu       )**2
  !               T**2 *( Exp( ------- ) - 1 )
  !                     (         T          )
  !
  !
  ! which can be reduced to the following, with
  !  C1 = C1 * Nu**3
  !  C2 = C2 * Nu
  !
  !              C2 * B(T,Nu) * (C1 + B(T,Nu))
  !  B'(T,Nu) =  ----------------------------- dT
  !                        C1 * T**2
  !
  !
  Use rtlimb_types, only : &
    rtlimb_coef     ,&
    profile_type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim), Intent(in)  :: nprofiles
  Type(profile_Type), Intent(in), Target :: profiles(nprofiles)
  Type(profile_Type), Intent(in), Target :: profiles_tl(nprofiles)
  Type(rtlimb_coef),  Intent(in)  :: coeffs
  Integer(Kind=jpim), Intent(in)  :: nchannels
  Integer(Kind=jpim), Intent(in)  :: nlevels    ! Number of levels
  Integer(Kind=jpim), Intent(in)  :: channels(nchannels)
  Integer(Kind=jpim), Intent(in)  :: lprofiles(nchannels)
  Real(Kind=jprb),    Intent(in)  :: rad_layer( nlevels , nchannels )

  Real(Kind=jprb),    Intent(out) :: rad_layer_tl( nlevels , nchannels )

  !local variables:
  Real(Kind=jprb)    :: t_effective
  Real(Kind=jprb)    :: t_effective_tl
  Integer(Kind=jpim) :: chan,i,lev
  Integer(Kind=jpim) :: iprof

  Real(Kind=jprb)    :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_CALCRAD_TL',0,zhook_handle)

  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     chan = channels(i)

     iprof = lprofiles(i)

     Do lev = 1, nlevels
        t_effective    = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan)          &
             &            * profiles( iprof )%cgt(lev)
        t_effective_tl = coeffs%ff_bcs(chan)                                &
             &            *  profiles_tl( iprof )%cgt(lev)
        rad_layer_tl(lev,i) =( coeffs%planck2(chan) * rad_layer(lev,i)    * &
             &                  ( coeffs%planck1(chan) + rad_layer(lev,i) ) / &
             &                  ( coeffs%planck1(chan) * t_effective**2 ) ) * &
             &                t_effective_tl
     End Do

  End Do

  If (lhook) Call dr_hook('RTLIMB_CALCRAD_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_calcrad_tl
