!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_setpredictors(  & 
     levels,    & ! in
     prof,      & ! in
     geom,      & ! in
     coef,      & ! in
     predictors)  ! in

  ! Description
  ! RTMIPAS Model
  ! To calculate and store the profile variables (predictors) required
  ! in subsequent transmittance calculations. Note that the levels
  ! argument is again used to pick the correct levels from the
  ! reference profiles, as for the coefficients in rtlimb_transmit.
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
  !  1.0   04/11/2003  Original - based on routine rttov_setpredictors_8 
  !                    (N Bormann)
  !        19/12/2005  Modifications for MLS    (N. Bormann)
  !

  Use rtlimb_types, Only :    &
        profile_Type,         &
        rtlimb_coef,          &
        geometry_Type,        &
        predictors_Type

  Use rtlimb_const, Only :    &
       & gas_id_mixed        

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

  !subroutine arguments:
  Type(profile_Type),    Intent(in)    :: prof       ! profile
  Type(rtlimb_coef),     Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom       ! geometry
  Type(predictors_Type), Intent(inout) :: predictors ! predictors
  Integer(Kind=jpim),    Intent(in)    :: levels(:)  ! level indices

  !local variables:
  Integer(Kind=jpim) :: level, j

  ! user profile
  Real(Kind=jprb) :: t(prof % nlevels)
  Real(Kind=jprb) :: w(prof % nlevels)
  Real(Kind=jprb) :: o(prof % nlevels)

  ! scaled by reference profile
  Real(Kind=jprb) :: tr(prof % nlevels)
  Real(Kind=jprb) :: ta(prof % nlevels)
  Real(Kind=jprb) :: wr(prof % nlevels)
  Real(Kind=jprb) :: or(prof % nlevels)
  Real(Kind=jprb) :: tr_cg(prof % nlevels)
  Real(Kind=jprb) :: wr_cg(prof % nlevels)
  Real(Kind=jprb) :: spth(prof % nlevels)

  ! pressure weighted
  Real(Kind=jprb) :: tw(prof % nlevels)
  Real(Kind=jprb) :: ww(prof % nlevels)
  Real(Kind=jprb) :: wtw(prof % nlevels)
  Real(Kind=jprb) :: ow(prof % nlevels)
  Real(Kind=jprb) :: otw(prof % nlevels)

  ! intermediate variables
  Real(Kind=jprb) :: sum1,sum2
  Real(Kind=jprb) :: sec_or(prof %nlevels)
  Real(Kind=jprb) :: sec_wr(prof %nlevels)

  Real(Kind=jprb) :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_SETPREDICTORS',0,zhook_handle)

  ! 1 profile layer quantities
  t(1) = prof % t(1)
  t(2 : prof % nlevels ) = ( prof % t(1 : prof % nlevels-1) + &
                             prof % t(2 : prof % nlevels  ) ) / 2

  w(1) = prof % q(1)
  w(2 : prof % nlevels ) = ( prof % q(1 : prof % nlevels-1) + &
                             prof % q(2 : prof % nlevels  ) ) / 2

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     o(1) = prof % o3(1)
     o(2 : prof % nlevels ) = ( prof % o3(1 : prof % nlevels-1) + &
                                prof % o3(2 : prof % nlevels  ) ) / 2
  Endif

  spth(:) = geom % pth(:)/20000._jprb

  ! 2 calculate (profile / reference profile) ratios; tr wr or
  Do level=1, prof % nlevels
    tr(level) = t( level ) / coef % tstar(levels ( level) )
    wr(level) = w( level ) / coef % wstar(levels ( level) )
    j = coef % fmv_gas_pos(gas_id_mixed)
    ta(level) = prof % t( level ) / coef % ref_prfl_t( levels ( level), j )
  End Do
  ! if no input O3 profile, set to reference value (or =1)
  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     Do level=1, prof % nlevels
       or(level) = o( level ) / coef % ostar( levels ( level) )
     End Do
  Else
     or(:) = 1._jprb
  Endif
  If ( coef % nwvcont > 0 ) Then    
    Do level=1, prof % nlevels
      tr_cg(level) = prof % cgt( level ) / coef % tstar(levels ( level) )
      wr_cg(level) = prof % cgw( level ) / coef % wstar(levels ( level) )
    End Do    
  Endif

  ! 3 calculate profile / reference profile sums: tw ww ow
  sum1 = 0._jprb
  sum2 = 0._jprb
  tw(1) = 1._jprb
  Do level = 2 , prof % nlevels
     sum1 = sum1 &
       + prof % p(level-1) * spth( level ) * t( level )
     sum2 = sum2 &
       + prof % p(level-1) * coef % dzstar( levels ( level ) ) &
                           * coef % tstar( levels ( level ) )
     tw( level ) = sum1 / sum2
  End Do

  sum1 = 0._jprb
  sum2 = 0._jprb
  ww(1) = 1.0_jprb
  Do level = 2, prof % nlevels
    sum1 = sum1 &
     + prof % p(level - 1)    * spth( level ) * w       ( level )
    Do j = levels ( level - 1 ) + 1, levels( level )
      sum2 = sum2 &
       + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % wstar( j )
    End Do
    ww ( level ) = sum1 / sum2
  End Do

  sum1 = 0._jprb
  sum2 = 0._jprb
  wtw(1) = 1.0_jprb
  Do level = 2, prof % nlevels
    sum1 = sum1 &
     + prof % p(level - 1)  * spth( level ) * w( level ) * t( level )
    Do j = levels ( level - 1 ) + 1, levels( level )
      sum2 = sum2 &
       + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % wstar( j ) &
         * coef % tstar( j )
    End Do
    wtw ( level ) = sum1 / sum2
  End Do

  ! if no input O3 profile, set to reference value 
  If ( coef % nozone > 0 ) Then
     If ( prof % ozone_Data ) Then 
       sum1 = 0._jprb
       sum2 = 0._jprb
       ow(1) = 1.0_jprb
       Do level = 2, prof % nlevels
          sum1 = sum1 &
             + prof % p(level - 1)    * spth( level ) * o   ( level )
          Do j = levels ( level - 1 ) + 1, levels( level )
            sum2 = sum2 &
             + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )
          End Do
          ow ( level ) = sum1 / sum2
       End Do

       sum1 = 0._jprb
       sum2 = 0._jprb
       otw(1) = 1.0_jprb
       Do level = 2, prof % nlevels
         sum1 = sum1 &
          + prof % p(level - 1) * spth( level ) * o( level ) * t( level )
         Do j = levels ( level - 1 ) + 1, levels( level )
           sum2 = sum2 &
            + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )&
              * coef % tstar( j )
         End Do
         otw ( level ) = sum1 / sum2
       End Do

     Else
       sum1 = 0._jprb
       sum2 = 0._jprb
       ow(1) = 1.0_jprb
       Do level = 2, prof % nlevels
          sum1 = sum1 &
              + coef%ref_prfl_p( levels( level ) ) * spth( level ) * coef % ostar( levels(level) )
          Do j = levels ( level - 1 ) + 1, levels( level )
            sum2 = sum2 &
              + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )
          End Do
          ow ( level ) = sum1 / sum2
       End Do

       sum1 = 0._jprb
       sum2 = 0._jprb
       otw(1) = 1.0_jprb
       Do level = 2, prof % nlevels
         sum1 = sum1 &
          + coef%ref_prfl_p( levels( level ) ) * spth( level ) &
           * coef % ostar( levels(level) ) * coef % tstar( levels(level) ) 
         Do j = levels ( level - 1 ) + 1, levels( level )
           sum2 = sum2 &
            + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )&
              * coef % tstar( j )
         End Do
         otw ( level ) = sum1 / sum2
       End Do

     Endif
  Endif

  !4) set predictors
  !--

  !4.1 mixed gases
  !---

  predictors % mixedgas(1,:)  = spth(:)
  predictors % mixedgas(2,:)  = spth(:) * spth(:)
  predictors % mixedgas(3,:)  = spth(:) * tr(:)
  predictors % mixedgas(4,:)  = predictors % mixedgas(3,:) * tr(:)
  predictors % mixedgas(5,:)  = predictors % mixedgas(4,:) * tr(:)
  predictors % mixedgas(6,:)  = predictors % mixedgas(5,:) * tr(:)
  predictors % mixedgas(7,:)  = spth(:)**1.5_jprb * Sqrt(tr(:))
  predictors % mixedgas(8,:)  = tr(:)
  predictors % mixedgas(9,:)  = tr(:) * tr(:)
  predictors % mixedgas(10,:) = tw(:)
  predictors % mixedgas(11,:) = tw(:) * tw(:)

  If( predictors % nmixed > 11 )Then
    predictors % mixedgas(12,:) = spth(:) * ta(:)
    predictors % mixedgas(13,:) = Sqrt(spth(:) * tr(:))
    predictors % mixedgas(14,:) = 1.0_jprb/tr(:)
  End If


  !4.2 water vapour 
  !----------------

  sec_wr(:) = spth(:) * wr(:)
  predictors % watervapour(1,:)  = sec_wr(:)
  predictors % watervapour(2,:)  = sec_wr(:) * tr(:)
  predictors % watervapour(3,:)  = predictors % watervapour(2,:) * tr(:)
  predictors % watervapour(11,:) = SQRT(ww(:))
  predictors % watervapour(4,:)  = sec_wr(:) / predictors % watervapour(11,:)
  predictors % watervapour(5,:)  = sec_wr(:) * predictors % watervapour(11,:)
  predictors % watervapour(6,:)  = SQRT(sec_wr(:))
  predictors % watervapour(7,:)  = predictors % watervapour(6,:) * tr(:)
  predictors % watervapour(8,:)  = predictors % watervapour(6,:) &
    &                                / predictors % watervapour(11,:)
  predictors % watervapour(9,:)  = predictors % watervapour(6,:) * SQRT(wtw(:))
  predictors % watervapour(10,:) = sec_wr(:) * sec_wr(:)
  predictors % watervapour(12,:) = ww(:) * ww(:)

  !4.3 ozone
  !---------

  ! if no input O3 profile, variables or, ow have been set
  ! to the reference profile values 
  If ( coef % nozone > 0 ) Then
     sec_or(:) = spth(:) * or(:)
     predictors % ozone(1,:)  = sec_or(:)	
     predictors % ozone(2,:)  = sec_or(:) * tr(:)
     predictors % ozone(3,:)  = predictors % ozone(2,:) * tr(:)
     predictors % ozone(10,:) = Sqrt(ow(:))
     predictors % ozone(4,:)  = sec_or(:) / predictors % ozone(10,:)
     predictors % ozone(5,:)  = sec_or(:) * predictors % ozone(10,:)
     predictors % ozone(6,:)  = Sqrt(sec_or(:))
     predictors % ozone(7,:)  = predictors % ozone(6,:) * tr(:)
     predictors % ozone(8,:)  = predictors % ozone(6,:) * sec_or(:) / ow(:)
     predictors % ozone(9,:)  = spth(:) * tr(:)**3
     predictors % ozone(11,:) = ow(:) * ow(:)
     predictors % ozone(12,:) = SQRT(otw(:))
     predictors % ozone(13,:) = otw(:) * otw(:)

     If ( predictors % nozone > 13 ) Then
       predictors % ozone(14,:) = spth(:) * or(:)**0.25_jprb
     End If

  Endif

  !4.4 WV continuum
  !----------------
  If ( coef % nwvcont > 0 ) Then
    sec_wr(:) = spth(:) * wr_cg(:)
    predictors % wvcont(1,:)  = sec_wr(:) / tr_cg(:)
    predictors % wvcont(2,:)  = predictors % wvcont(1,:) / tr_cg(:)
    predictors % wvcont(3,:)  = predictors % wvcont(1,:) * wr_cg(:)
    predictors % wvcont(4,:)  = predictors % wvcont(3,:) / tr_cg(:)**3
  Endif

  If (lhook) Call dr_hook('RTLIMB_SETPREDICTORS',1,zhook_handle)

  Return

End Subroutine rtlimb_setpredictors
