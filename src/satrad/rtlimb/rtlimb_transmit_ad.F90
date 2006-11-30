!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_transmit_ad( &
     nchannels,      & ! in
     nprofiles,      & ! in
     nlevels,        & ! in
     channels,       & ! in
     lprofiles,      & ! in
     levels,         & ! in
     predictors,     & ! in
     predictors_ad,  & ! out
     coef,           & ! in
     tau_layer,      & ! in
     opdp_ref,       & ! in
     tau_layer_ad    ) ! in

! Adjoint variables
! input tau_layer_ad set inside integrate_ad
!
!
! output predictors_ad initialised inside rtlimb_calcpencilbeam_ad (need input
!    intent for memory allocation in calling routine)
!

  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       predictors_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)    :: nchannels
  Integer(Kind=jpim),    Intent(in)    :: nprofiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels
  Integer(Kind=jpim),    Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)
  Integer(Kind=jpim),    Intent(in)    :: levels(nlevels)       ! Level indices
  Type(predictors_Type), Intent(in)    :: predictors( nprofiles )
  Type(predictors_Type), Intent(inout) :: predictors_ad( nprofiles )
  Type(rtlimb_coef)    , Intent(in)    :: coef
  Real(Kind=jprb),       Intent(in)    :: tau_layer(nlevels,nchannels)
  Real(Kind=jprb),       Intent(in)    :: opdp_ref(nlevels,nchannels)
  Real(Kind=jprb),       Intent(in)    :: tau_layer_ad(nlevels,nchannels)

  !local variables:
  Real(Kind=jprb)    :: od_layer_ad(nlevels,nchannels)
  Real(Kind=jprb)    :: opticaldepth_ad(nlevels,nchannels)

  Integer(Kind=jpim) :: lev,chan,j
  Integer(Kind=jpim) :: prof

  Real(Kind=jprb)    :: zhook_handle

  !-------------------------------------------------------------------------------

  ! Initialise

  If (lhook) Call dr_hook('RTLIMB_TRANSMIT_AD',0,zhook_handle)
  opticaldepth_ad(:,:) = 0.0_jprb

  !-------------------------------------------
  !3. Convert optical depths to transmittances
  !-------------------------------------------
  
  Do j = 1, nchannels
     If ( channels(j) == 0 ) Cycle
     Do lev = nlevels, 1, -1
        od_layer_ad(lev,j) = tau_layer_ad(lev,j) * tau_layer(lev,j)
     End Do
  End Do

  !----------------------------------------
  !2. Compute layer to space optical depths
  !----------------------------------------
  ! notes: apply gamma correction; check value is sensible and constrain
  ! if necessary.

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle
     chan = channels(j)

     Do lev = nlevels, 2, -1
        od_layer_ad(lev-1,j)   = od_layer_ad(lev-1,j)   + od_layer_ad(lev,j)
        opticaldepth_ad(lev,j) = opticaldepth_ad(lev,j) &
                                 + coef%ff_gam(chan)    * od_layer_ad(lev,j)
     End Do

     opticaldepth_ad(1,j)      = opticaldepth_ad(1,j) &
                                 + coef%ff_gam(chan)    * od_layer_ad(1,j)

  End Do

  ! note that optical depth in the calculations is negative
  Where( opdp_ref(:,:) > 0.0_jprb )
     opticaldepth_ad = 0.0_jprb
  End Where

  !-----------------------------------------
  !1. calculate layer gaseous optical depths
  !-----------------------------------------

  !------------------------------
  !1.4 add Water Vapour Continuum
  !------------------------------

  If ( coef%nwvcont > 0 ) Then
     Do j = 1, nchannels

        If ( channels(j) == 0 ) Cycle

        chan = channels(j)
        prof = lprofiles(j)
        Do lev=nlevels, 1, -1
           predictors_ad( prof )%wvcont(:,lev) =                      &
     &        predictors_ad( prof )%wvcont(:,lev)                     &
     &        + opticaldepth_ad(lev,j)*coef%wvcont(levels(lev),chan,:)
        End Do
     End Do
  End If

  !-------------
  !1.3 add ozone
  !-------------

  If ( coef%nozone > 0 ) Then
     Do j = 1, nchannels

        If ( channels(j) == 0 ) Cycle

        chan = channels(j)
        prof = lprofiles(j)
        Do lev=nlevels,1, -1
           predictors_ad( prof )%ozone(:,lev) =                      &
     &        predictors_ad( prof )%ozone(:,lev)                     &
     &        + opticaldepth_ad(lev,j)*coef%ozone(levels(lev),chan,:)
        End Do
     End Do
  End If

  !--------------------
  !1.2 add water vapour
  !--------------------

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle

     chan = channels(j)
     prof = lprofiles(j)
     Do lev=nlevels,1, -1
        predictors_ad( prof )%watervapour(:,lev) =                      &
     &     predictors_ad( prof )%watervapour(:,lev)                     &
     &     + opticaldepth_ad(lev,j)*coef%watervapour(levels(lev),chan,:)
     End Do
  End Do

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle

     chan = channels(j)
     prof = lprofiles(j)
     Do lev=nlevels, 1, -1
        predictors_ad( prof )%mixedgas(:,lev) =                      &
     &     predictors_ad( prof )%mixedgas(:,lev)                     &
     &     + opticaldepth_ad(lev,j)*coef%mixedgas(levels(lev),chan,:)
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_TRANSMIT_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_transmit_ad

