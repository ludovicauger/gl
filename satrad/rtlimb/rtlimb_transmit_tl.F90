!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_transmit_tl( &
     nchannels,      & ! in
     nprofiles,      & ! in
     nlevels,        & ! in
     channels,       & ! in
     lprofiles,      & ! in
     levels,         & ! in
     predictors,     & ! in
     predictors_tl,  & ! in
     coef,           & ! in
     tau_layer,      & ! in
     opdp_ref,       & ! in
     tau_layer_tl    ) ! out

  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       predictors_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)  :: nchannels
  Integer(Kind=jpim),    Intent(in)  :: nprofiles
  Integer(Kind=jpim),    Intent(in)  :: nlevels
  Integer(Kind=jpim),    Intent(in)  :: channels(nchannels)
  Integer(Kind=jpim),    Intent(in)  :: lprofiles(nchannels)
  Integer(Kind=jpim),    Intent(in)  :: levels(nlevels)         ! Level indices
  Type(predictors_Type), Intent(in)  :: predictors( nprofiles )
  Type(predictors_Type), Intent(in)  :: predictors_tl( nprofiles )
  Type(rtlimb_coef)    , Intent(in)  :: coef
  Real(Kind=jprb),       Intent(in)  :: tau_layer(nlevels,nchannels)
  Real(Kind=jprb),       Intent(in)  :: opdp_ref(nlevels,nchannels)
  Real(Kind=jprb),       Intent(out) :: tau_layer_tl(nlevels,nchannels)

  !local variables:
  Real(Kind=jprb)    :: od_layer_tl(nlevels,nchannels)
  Real(Kind=jprb)    :: opticaldepth_tl(nlevels,nchannels)

  Integer(Kind=jpim) :: lev,chan,j,k
  Integer(Kind=jpim) :: prof

  Real(Kind=jprb)    :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_TRANSMIT_TL',0,zhook_handle)

  !-----------------------------------------
  !1. calculate layer gaseous optical depths
  !-----------------------------------------

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle

     chan = channels(j)
     prof = lprofiles(j)
     Do lev=1,nlevels
        opticaldepth_tl(lev,j) = coef%mixedgas(levels(lev),chan,1)      &
                                 * predictors_tl( prof ) %mixedgas(1,lev)
        Do k = 2, coef%nmixed  ! This is faster than Dot_Product on IBMs !
           opticaldepth_tl(lev,j) = opticaldepth_tl(lev,j)   &
            +   coef%mixedgas(levels(lev),chan,k)      &
              * predictors_tl( prof ) %mixedgas(k,lev)
        End Do
     End Do
  End Do

  !--------------------
  !1.2 add water vapour
  !--------------------

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle

     chan = channels(j)
     prof = lprofiles(j)
     Do lev=1,nlevels
        Do k = 1, coef%nwater
           opticaldepth_tl(lev,j) = opticaldepth_tl(lev,j)      &
            +   coef%watervapour(levels(lev),chan,k)      &
              * predictors_tl( prof ) %watervapour(k,lev)
        End Do
     End Do
  End Do

  !-------------
  !1.3 add ozone
  !-------------

  If ( coef%nozone > 0 ) Then
     Do j = 1, nchannels

       If ( channels(j) == 0 ) Cycle

        chan = channels(j)
        prof = lprofiles(j)
        Do lev=1,nlevels
           Do k = 1, coef%nozone
              opticaldepth_tl(lev,j) = opticaldepth_tl(lev,j) &
               +   coef%ozone(levels(lev),chan,k)       &
                 * predictors_tl( prof ) %ozone(k,lev)
           End Do
        End Do
     End Do
  End If

  !------------------------------
  !1.4 add Water Vapour Continuum
  !------------------------------

  If ( coef%nwvcont > 0 ) Then
     Do j = 1, nchannels

       If ( channels(j) == 0 ) Cycle

        chan = channels(j)
        prof = lprofiles(j)
        Do lev=1,nlevels
           Do k = 1, coef%nwvcont
              opticaldepth_tl(lev,j) = opticaldepth_tl(lev,j) &
               +   coef%wvcont(levels(lev),chan,k)      &
                 * predictors_tl( prof ) %wvcont(k,lev)
           End Do
        End Do
     End Do
  End If

  !----------------------------------------
  !2. Compute layer to space optical depths
  !----------------------------------------
  ! notes: apply gamma correction; check value is sensible and constrain
  ! if necessary.

  ! note that optical depth in the calculations is negative
  Where( opdp_ref(:,:) > 0.0_jprb )
     opticaldepth_tl = 0.0_jprb
  End Where

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle
     chan = channels(j)

     od_layer_tl(1,j) = opticaldepth_tl(1,j) * coef%ff_gam(chan)

     Do lev = 2, nlevels
        od_layer_tl(lev,j) = od_layer_tl(lev-1,j) &
          + opticaldepth_tl(lev,j) * coef%ff_gam(chan)
     End Do
  End Do

  !-------------------------------------------
  !3. Convert optical depths to transmittances
  !-------------------------------------------

  Do j = 1, nchannels
     If ( channels(j) == 0 ) Cycle
     Do lev = 1, nlevels
        tau_layer_tl(lev,j) = od_layer_tl(lev,j) * tau_layer(lev,j)
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_TRANSMIT_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_transmit_tl
