!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_transmit( &
     nchannels,   & ! in
     nprofiles,   & ! in
     nlevels,     & ! in
     channels,    & ! in
     lprofiles,   & ! in
     levels,      & ! in
     predictors,  & ! in
     coef,        & ! in
     tau_layer,   & ! out
     opdp_ref)      ! out
  ! Description:
  !  To calculate optical depths for a number of channels
  !  and profiles from every pressure level to space.
  ! To interpolate optical depths on to levels of radiative transfer model
  !  and to convert optical depths to transmittances.
  ! The optical depths are calculated through regressions. The "predictors"
  !  argument holds the predictors along a ray path. The argument
  !  "levels" determines which regression coefficients will be used. This is
  !  crucial for the limb view where the path geometry determines which
  !  layers are actually crossed. For nadir, "levels" would be just 1,2,3,4..
  !
  ! Code based on OPDEP and RTTAU from previous versions of RTTOV
  ! Only one ray per call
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
  ! Method:
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    04/11/2003  Original, adjusted from rttov_transmit for 
  !                     limb capability; exclude surface and cloud (N Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:
  Use rtlimb_const, Only: &
       max_optical_depth

  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       predictors_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)  :: nchannels          ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)  :: nprofiles          ! Number of profiles
  Integer(Kind=jpim),    Intent(in)  :: nlevels            ! Number of pressure levels
  Integer(Kind=jpim),    Intent(in)  :: channels(nchannels)! Channel indices
  Integer(Kind=jpim),    Intent(in)  :: lprofiles(nchannels)! Profiles indices
  Integer(Kind=jpim),    Intent(in)  :: levels(nlevels)     ! Layer indices for coefficients
  Type(predictors_Type), Intent(in)  :: predictors( nprofiles )! Predictors
  Type(rtlimb_coef),     Intent(in)  :: coef                   ! Coefficients
  Real(Kind=jprb),       Intent(out) :: tau_layer(nlevels,nchannels) ! transmittance 
                                          !   from each standard pressure level
  Real(Kind=jprb),      Intent(out) :: opdp_ref(nlevels,nchannels)  ! layer optical depth 
                                                           !   before threshold

  !local variables:
  Real(Kind=jprb)    :: opticaldepth(nlevels,nchannels)! raw layer optical depth 
  Real(Kind=jprb)    :: od_layer(nlevels,nchannels)! sat to layer optical depth
  Real(Kind=jprb)    :: exp_max_optical_depth
  Integer(Kind=jpim) :: lev, chan, j, prof         ! loop variables
  Integer(Kind=jpim) :: k

  Real(Kind=jprb)    :: zhook_handle

  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_TRANSMIT',0,zhook_handle)

  !-----------------------------------------
  !1. calculate layer gaseous optical depths
  !-----------------------------------------

  opticaldepth(:,:) = 0.0_jprb

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle

     chan = channels(j)
     prof = lprofiles(j)
     Do lev = 1,nlevels
        opticaldepth(lev,j) = coef%mixedgas(levels(lev),chan,1)      &
                              * predictors( prof ) %mixedgas(1,lev)
        Do k = 2, coef%nmixed  ! This is faster than Dot_Product on IBMs !
           opticaldepth(lev,j) = opticaldepth(lev,j)   &
            +   coef%mixedgas(levels(lev),chan,k)      &
              * predictors( prof ) %mixedgas(k,lev)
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
     Do lev = 1,nlevels
        Do k = 1, coef%nwater
           opticaldepth(lev,j) = opticaldepth(lev,j)      &
            +   coef%watervapour(levels(lev),chan,k)      &
              * predictors( prof ) %watervapour(k,lev)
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
        Do lev = 1,nlevels
           Do k = 1, coef%nozone
              opticaldepth(lev,j) = opticaldepth(lev,j) &
               +   coef%ozone(levels(lev),chan,k)       &
                 * predictors( prof ) %ozone(k,lev)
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
        Do lev = 1,nlevels
           Do k = 1, coef%nwvcont
              opticaldepth(lev,j) = opticaldepth(lev,j) &
               +   coef%wvcont(levels(lev),chan,k)      &
                 * predictors( prof ) %wvcont(k,lev)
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
  ! store optical depth in reference array for TL, AD and K calculations
  opdp_ref(:,:) = opticaldepth(:,:) 
  Where( opticaldepth(:,:) > 0.0_jprb )
     opticaldepth = 0.0_jprb
  End Where

  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle
     chan = channels(j)

     od_layer(1,j) = opticaldepth(1,j) * coef%ff_gam(chan)

     Do lev = 2, nlevels
        od_layer(lev,j) = od_layer(lev-1,j) &
          + opticaldepth(lev,j) * coef%ff_gam(chan)
     End Do
  End Do


  !-------------------------------------------
  !3. Convert optical depths to transmittances
  !-------------------------------------------

  ! On some computers when optical depth is too thick
  ! there is an underflow during the conversion in
  ! transmittances. In that case uncomment following line
  ! and the declaration statement of max_optical_depth
  exp_max_optical_depth = Exp(-max_optical_depth)
  Do j = 1, nchannels

     If ( channels(j) == 0 ) Cycle

     Do lev = 1, nlevels
        If ( od_layer(lev,j) >= -max_optical_depth ) Then
           tau_layer(lev,j) = Exp(od_layer(lev,j))
        Else
           tau_layer(lev,j) = exp_max_optical_depth 
        End If
     End Do

  End Do

  If (lhook) Call dr_hook('RTLIMB_TRANSMIT',1,zhook_handle)

  Return

End Subroutine rtlimb_transmit
