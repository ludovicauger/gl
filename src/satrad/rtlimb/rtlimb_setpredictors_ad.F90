!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_setpredictors_ad( &
     levels,    & ! in
     prof,      & ! in
     prof_ad,   & ! inout
     geom,      & ! in
     geom_ad,   & ! inout
     coef,      & ! in
     predictors,& ! out
     predictors_ad ) ! inout

  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0   04/11/2003  Original (N Bormann)
  !        19/12/2005  Modifications for MLS   (N. Bormann)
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
  Integer(Kind=jpim),    Intent(in)    :: levels(:)  ! level indices
  Type(profile_Type),    Intent(in)    :: prof       ! profile
  Type(profile_Type),    Intent(inout) :: prof_ad    
  Type(rtlimb_coef),     Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom       ! geometry
  Type(geometry_Type),   Intent(inout) :: geom_ad    
  Type(predictors_Type), Intent(in)    :: predictors ! predictors
  Type(predictors_Type), Intent(inout) :: predictors_ad 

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
  Real(Kind=jprb) :: deltac(prof %nlevels)
  Real(Kind=jprb) :: sec_or(prof %nlevels)
  Real(Kind=jprb) :: sec_wr(prof %nlevels)
  Real(Kind=jprb) :: sum2_tw(prof %nlevels)
  Real(Kind=jprb) :: sum2_ww(prof %nlevels)
  Real(Kind=jprb) :: sum2_wtw(prof %nlevels)
  Real(Kind=jprb) :: sum2_ow(prof %nlevels)
  Real(Kind=jprb) :: sum2_otw(prof %nlevels)

  ! AD variables
  Real(Kind=jprb) :: t_ad(prof % nlevels)
  Real(Kind=jprb) :: w_ad(prof % nlevels)
  Real(Kind=jprb) :: o_ad(prof % nlevels)

  Real(Kind=jprb) :: tr_ad(prof % nlevels)
  Real(Kind=jprb) :: ta_ad(prof % nlevels)
  Real(Kind=jprb) :: wr_ad(prof % nlevels)
  Real(Kind=jprb) :: or_ad(prof % nlevels)
  Real(Kind=jprb) :: tr_cg_ad(prof % nlevels)
  Real(Kind=jprb) :: wr_cg_ad(prof % nlevels)
  Real(Kind=jprb) :: spth_ad(prof % nlevels)

  Real(Kind=jprb) :: tw_ad(prof % nlevels)
  Real(Kind=jprb) :: ww_ad(prof % nlevels)
  Real(Kind=jprb) :: wtw_ad(prof % nlevels)
  Real(Kind=jprb) :: ow_ad(prof % nlevels)
  Real(Kind=jprb) :: otw_ad(prof % nlevels)

  Real(Kind=jprb) :: sec_or_ad(prof %nlevels)
  Real(Kind=jprb) :: sec_wr_ad(prof %nlevels)

  Real(Kind=jprb) :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_SETPREDICTORS_AD',0,zhook_handle)

  ! Trajectory auxiliary variables:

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
    ta(level) = prof % t( level ) / coef % ref_prfl_t (levels ( level), j )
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
     sum2_tw( level ) = sum2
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
     sum2_ww ( level ) = sum2
     ww ( level ) = sum1 / sum2
  End Do

  sum1 = 0._jprb
  sum2 = 0._jprb
  wtw(1) = 1.0_jprb
  Do level = 2, prof % nlevels
    sum1 = sum1 &
     + prof % p(level - 1) * spth( level ) * w( level ) * t( level )
    Do j = levels ( level - 1 ) + 1, levels( level )
      sum2 = sum2 &
       + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % wstar( j )&
         * coef % tstar( j )
    End Do
    sum2_wtw ( level ) = sum2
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
              + prof % p(level - 1)    * spth( level ) * o       ( level )
          Do j = levels ( level - 1 ) + 1, levels( level )
            sum2 = sum2 &
              + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )
          End Do
          sum2_ow ( level ) = sum2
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
         sum2_otw ( level ) = sum2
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
          sum2_ow ( level ) = sum2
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
         sum2_otw ( level ) = sum2
         otw ( level ) = sum1 / sum2
       End Do

     Endif
  Endif

  !=====================================
  ! Adjoint part
  !=====================================

  ! Initialise local variables

  t_ad(:)      = 0.0_jprb
  w_ad(:)      = 0.0_jprb
  o_ad(:)      = 0.0_jprb
  tr_ad(:)     = 0.0_jprb
  ta_ad(:)     = 0.0_jprb
  wr_ad(:)     = 0.0_jprb
  or_ad(:)     = 0.0_jprb
  tr_cg_ad(:)  = 0.0_jprb
  wr_cg_ad(:)  = 0.0_jprb
  spth_ad(:)   = 0.0_jprb
  tw_ad(:)     = 0.0_jprb
  ww_ad(:)     = 0.0_jprb
  wtw_ad(:)    = 0.0_jprb
  ow_ad(:)     = 0.0_jprb
  otw_ad(:)    = 0.0_jprb
  sec_or_ad(:) = 0.0_jprb
  sec_wr_ad(:) = 0.0_jprb

  !4) set predictors
  !--

  !4.4 WV continuum
  !----------------
  If ( coef % nwvcont > 0 ) Then
    sec_wr(:) = spth(:) * wr_cg(:)

    tr_cg_ad(:) = tr_cg_ad(:) - 3._jprb * predictors % wvcont(3,:) / tr_cg(:)**4 &
                                          * predictors_ad % wvcont(4,:)
    predictors_ad % wvcont(3,:) = predictors_ad % wvcont(3,:)  &
                                + predictors_ad % wvcont(4,:) / tr_cg(:)**3 

    wr_cg_ad(:) = wr_cg_ad(:) + predictors % wvcont(1,:) &
        &                                 * predictors_ad%wvcont(3,:)
    predictors_ad % wvcont(1,:) = predictors_ad % wvcont(1,:) +  wr_cg(:)&
        &                                 * predictors_ad%wvcont(3,:)

    tr_cg_ad(:) = tr_cg_ad(:) - predictors % wvcont(1,:) / tr_cg(:)**2 &
        &                                 * predictors_ad % wvcont(2,:)
    predictors_ad % wvcont(1,:) = predictors_ad % wvcont(1,:) &
        &                       +  predictors_ad % wvcont(2,:)/ tr_cg(:) 

    tr_cg_ad(:) = tr_cg_ad(:) - sec_wr(:) / (tr_cg(:) * tr_cg(:)) &
        &                                 * predictors_ad % wvcont(1,:)
    sec_wr_ad(:) = sec_wr_ad(:) &
        &                       +  predictors_ad % wvcont(1,:)/ tr_cg(:)

    wr_cg_ad(:) = wr_cg_ad(:)   + spth(:) * sec_wr_ad(:)
    spth_ad(:) = spth_ad(:)    + wr_cg(:) * sec_wr_ad(:)

    sec_wr_ad(:) = 0.0_jprb
  Else
  Endif

  !4.3 ozone
  !---------
  ! if no input O3 profile, variables or, ow  have been set
  ! to the reference profile values 
  If ( coef % nozone > 0 ) Then
     sec_or(:)    = spth(:) * or(:)

     If ( predictors % nozone > 13 ) Then
       spth_ad(:) = spth_ad(:) + or(:)**0.25_jprb * predictors_ad % ozone(14,:)
       or_ad(:)   = or_ad(:)   + spth(:) * 0.25_jprb * or(:)**(-0.75_jprb) &
                    * predictors_ad % ozone(14,:)
     Endif

     otw_ad(:) = otw_ad(:) + 2._jprb* otw(:)          * predictors_ad % ozone(13,:)

     otw_ad(:) = otw_ad(:) + 0.5_jprb  / SQRT(otw(:)) * predictors_ad % ozone(12,:)

     ow_ad(:)  = ow_ad(:) + 2._jprb* ow(:)            * predictors_ad % ozone(11,:) 

     
     tr_ad(:) = tr_ad(:) + spth(:) * 3._jprb * tr(:) * tr(:)            &
         &                                       * predictors_ad % ozone(9,:)
     spth_ad(:) = spth_ad(:) + tr(:)**3          * predictors_ad % ozone(9,:)
     
     ow_ad(:) = ow_ad(:) - sec_or(:)**1.5_jprb  / ( ow(:)*ow(:) )           &
         &                                       * predictors_ad % ozone(8,:)
     sec_or_ad(:) = sec_or_ad(:) + 1.5_jprb*SQRT(sec_or(:)) / ow(:)         &
         &                                       * predictors_ad % ozone(8,:)

     tr_ad(:) = tr_ad(:) + predictors%ozone(6,:) * predictors_ad % ozone(7,:)
     predictors_ad % ozone(6,:) = predictors_ad % ozone(6,:) + tr(:)   &
         &                                       * predictors_ad % ozone(7,:)

     sec_or_ad(:) = sec_or_ad(:) + 0.5_jprb / SQRT(sec_or(:))               &
         &                                       * predictors_ad % ozone(6,:)

     sec_or_ad(:) = sec_or_ad(:) + predictors % ozone(10,:)            &
         &                                       * predictors_ad % ozone(5,:)
     predictors_ad % ozone(10,:) = predictors_ad % ozone(10,:) + sec_or(:) &
         &                                       * predictors_ad % ozone(5,:)

     sec_or_ad(:) = sec_or_ad(:) + 1._jprb / predictors % ozone(10,:)       &
         &                                       * predictors_ad % ozone(4,:)
     predictors_ad % ozone(10,:) = predictors_ad % ozone(10,:)         &
         & - sec_or(:)/predictors%ozone(10,:)**2 * predictors_ad % ozone(4,:)
     
     ow_ad(:) = ow_ad(:) + 0.5_jprb / SQRT(ow(:))     * predictors_ad % ozone(10,:)

     tr_ad(:) = tr_ad(:) + predictors % ozone(2,:)                     &
         &                                       * predictors_ad % ozone(3,:)
     predictors_ad % ozone(2,:) = predictors_ad % ozone(2,:) + tr(:)   &
         &                                       * predictors_ad % ozone(3,:)
 
     tr_ad(:) = tr_ad(:) + sec_or(:)             * predictors_ad % ozone(2,:)
     sec_or_ad(:) = sec_or_ad(:) + tr(:)         * predictors_ad % ozone(2,:)

     sec_or_ad(:) = sec_or_ad(:) +                 predictors_ad % ozone(1,:)

     or_ad(:) = or_ad(:) + spth(:)               * sec_or_ad(:)
     spth_ad(:) = spth_ad(:) + or(:)             * sec_or_ad(:)

  Endif

  !4.2 water vapour 
  !----------------

  sec_wr(:) = spth(:) * wr(:)

  ww_ad(:) = ww_ad(:) + 2._jprb * ww(:)        * predictors_ad % watervapour(12,:)

  sec_wr_ad(:) = sec_wr_ad(:) + 2._jprb * sec_wr(:)                &
                                          * predictors_ad % watervapour(10,:)

  wtw_ad(:) = wtw_ad(:) + predictors % watervapour(6,:) * 0.5_jprb / SQRT(wtw(:))  &
                                          * predictors_ad % watervapour(9,:)
  predictors_ad % watervapour(6,:) = predictors_ad % watervapour(6,:)     &
     &                     + SQRT(wtw(:)) * predictors_ad % watervapour(9,:)  

  predictors_ad % watervapour(6,:) = predictors_ad % watervapour(6,:)     &
     &+ 1._jprb/predictors % watervapour(11,:) * predictors_ad % watervapour(8,:)  
  predictors_ad % watervapour(11,:) = predictors_ad % watervapour(11,:)   &
     &- predictors % watervapour(6,:) / predictors % watervapour(11,:)**2 &
     &                                    * predictors_ad % watervapour(8,:)  

  tr_ad(:) = tr_ad(:) + predictors % watervapour(6,:) &
     &                                    * predictors_ad % watervapour(7,:) 
  predictors_ad % watervapour(6,:) = predictors_ad % watervapour(6,:)     &
     &                            + tr(:) * predictors_ad % watervapour(7,:)

  sec_wr_ad(:) = sec_wr_ad(:) + 0.5_jprb / SQRT(sec_wr(:))                     &
     &                                    * predictors_ad % watervapour(6,:) 

  sec_wr_ad(:) = sec_wr_ad(:) + predictors % watervapour(11,:)            &
     &                                    * predictors_ad % watervapour(5,:) 
  predictors_ad % watervapour(11,:) = predictors_ad % watervapour(11,:)   &
     &                        + sec_wr(:) * predictors_ad % watervapour(5,:)

  sec_wr_ad(:) = sec_wr_ad(:) + 1._jprb / predictors % watervapour(11,:)       &
     &                                    * predictors_ad % watervapour(4,:)
  predictors_ad % watervapour(11,:) = predictors_ad % watervapour(11,:)   &
     & - sec_wr(:) / predictors % watervapour(11,:)**2                    &
     &                                    * predictors_ad % watervapour(4,:)

  ww_ad(:) = ww_ad(:) + 0.5_jprb / SQRT(ww(:)) * predictors_ad % watervapour(11,:)

  tr_ad(:) = tr_ad(:) + predictors % watervapour(2,:) &
     &                                    * predictors_ad % watervapour(3,:)
  predictors_ad % watervapour(2,:) = predictors_ad % watervapour(2,:) + tr(:) &
     &                                    * predictors_ad % watervapour(3,:)

  tr_ad(:) = tr_ad(:) + sec_wr(:)         * predictors_ad % watervapour(2,:)
  sec_wr_ad(:) = sec_wr_ad(:) + tr(:)     * predictors_ad % watervapour(2,:)

  sec_wr_ad(:) = sec_wr_ad(:) +             predictors_ad % watervapour(1,:)

  wr_ad(:) = wr_ad(:) + spth(:)           * sec_wr_ad(:)
  spth_ad(:) = spth_ad(:) + wr(:)         * sec_wr_ad(:)

  !4.1 mixed gases
  !---

  If( predictors % nmixed > 11 )Then
    tr_ad(:) = tr_ad(:) - predictors_ad % mixedgas(14,:)/tr(:)**2
    spth_ad(:) = spth_ad(:) + 0.5_jprb * tr(:)/Sqrt(spth(:) * tr(:))     &
                 * predictors_ad % mixedgas(13,:)
    tr_ad(:) = tr_ad(:) + 0.5_jprb * spth(:)/Sqrt(spth(:) * tr(:))       &
                 * predictors_ad % mixedgas(13,:)
    spth_ad(:) = spth_ad(:) + ta(:) * predictors_ad % mixedgas(12,:)
    ta_ad(:) = ta_ad(:) + spth(:) * predictors_ad % mixedgas(12,:)
  End If


  tw_ad(:) = tw_ad(:) + 2._jprb* tw(:)         * predictors_ad % mixedgas(11,:)

  tw_ad(:) = tw_ad(:) +                     predictors_ad % mixedgas(10,:)
  
  tr_ad(:) = tr_ad(:) + 2._jprb* tr(:)         * predictors_ad % mixedgas(9,:)

  tr_ad(:) = tr_ad(:) +                     predictors_ad % mixedgas(8,:)

  tr_ad(:) = tr_ad(:) + spth(:)**1.5_jprb * 0.5_jprb / Sqrt(tr(:))   &
     &                                    * predictors_ad % mixedgas(7,:)
  spth_ad(:) = spth_ad(:) + 1.5_jprb*Sqrt(spth(:)) * Sqrt(tr(:)) &
     &                                    * predictors_ad % mixedgas(7,:)

  tr_ad(:) = tr_ad(:) + predictors % mixedgas(5,:)                           &
     &                                    * predictors_ad % mixedgas(6,:)
  predictors_ad % mixedgas(5,:) = predictors_ad % mixedgas(5,:) + tr(:)      &
     &                                    * predictors_ad % mixedgas(6,:)

  tr_ad(:) = tr_ad(:) + predictors % mixedgas(4,:)                           &
     &                                    * predictors_ad % mixedgas(5,:)
  predictors_ad % mixedgas(4,:) = predictors_ad % mixedgas(4,:) + tr(:)      &
     &                                    * predictors_ad % mixedgas(5,:)

  tr_ad(:) = tr_ad(:) + predictors % mixedgas(3,:)                           &
     &                                    * predictors_ad % mixedgas(4,:)
  predictors_ad % mixedgas(3,:) = predictors_ad % mixedgas(3,:) + tr(:)      &
     &                                    * predictors_ad % mixedgas(4,:)

  tr_ad(:) = tr_ad(:) + spth(:)           * predictors_ad % mixedgas(3,:)
  spth_ad(:) = spth_ad(:) + tr(:)         * predictors_ad % mixedgas(3,:)

  spth_ad(:) = spth_ad(:) +  2._jprb * spth(:) &
     &                                    * predictors_ad % mixedgas(2,:)

  spth_ad(:) = spth_ad(:) +                 predictors_ad % mixedgas(1,:)

  ! 3 calculate profile / reference profile sums: tw ww ow

  ! if no input O3 profile, set to reference value 
  If ( coef % nozone > 0 ) Then
     If ( prof % ozone_Data ) Then 
       sum1 = 0._jprb
       Do level = prof % nlevels, 2, -1
         sum1 = sum1 + 1._jprb / sum2_otw ( level )               * otw_ad ( level )

         t_ad( level ) = t_ad( level )                        &
           & + prof%p(level - 1) * spth( level ) * o( level )* sum1
         o_ad( level ) = o_ad( level )                        &
           & + prof%p(level - 1) * spth( level ) * t( level )* sum1
         spth_ad( level ) = spth_ad( level )          &
           & + prof%p(level - 1) * o( level ) * t( level )   * sum1
       End Do

       sum1 = 0._jprb
       Do level = prof % nlevels, 2, -1
          sum1 = sum1 + 1._jprb / sum2_ow ( level )               * ow_ad ( level )

          spth_ad( level ) = spth_ad( level )          &
           & + prof % p(level - 1) * o ( level )             * sum1
          o_ad( level ) = o_ad( level )                        &
           & + prof % p(level - 1) * spth( level )           * sum1
       End Do

     Else
       sum1 = 0._jprb
       Do level = prof % nlevels, 2, -1
         sum1 = sum1 + 1._jprb / sum2_otw ( level )               * otw_ad ( level )
         
         spth_ad( level ) = spth_ad( level )          &
           & + coef%ref_prfl_p( levels( level ) )             &
           & * coef % ostar( levels(level) )                  &
           & * coef % tstar( levels(level) )                 * sum1 
       End Do


       sum1 = 0._jprb
       Do level = prof % nlevels, 2, -1
         sum1 = sum1 + 1._jprb / sum2_ow ( level )                * ow_ad ( level )

         spth_ad( level ) = spth_ad( level )          &
           & + coef%ref_prfl_p( levels( level ) )             &
           & * coef % ostar( levels(level) )                 * sum1 
       End Do


     Endif
  Endif

  sum1 = 0._jprb
  Do level = prof % nlevels, 2, -1
    sum1 = sum1 + 1._jprb / sum2_wtw ( level )                    * wtw_ad ( level )

    t_ad( level ) = t_ad( level )                                   &
      & + prof%p(level - 1) * spth( level ) * w( level )     * sum1
    w_ad( level ) = w_ad( level )                                   &
      & + prof%p(level - 1) * spth( level ) * t( level )     * sum1
    spth_ad( level ) = spth_ad( level )                     &
      & + prof%p(level - 1) * w( level ) * t( level )        * sum1
  End Do

  sum1 = 0._jprb
  Do level = prof % nlevels, 2, -1
     sum1 = sum1 + 1._jprb / sum2_ww ( level )                    * ww_ad ( level )

     spth_ad( level ) = spth_ad( level )                    &
       & + prof % p(level - 1) * w( level )                  * sum1
     w_ad( level ) = w_ad( level )                                   &
       & + prof % p(level - 1)  * spth( level )              * sum1
  End Do

  sum1 = 0._jprb
  Do level = prof % nlevels, 2, -1
     sum1 = sum1 + 1._jprb / sum2_tw ( level )                    * tw_ad ( level )

     spth_ad( level ) = spth_ad( level )                    &
       & + prof % p(level - 1) * t( level )                  * sum1
     t_ad( level ) = t_ad( level )                                   &
       & + prof % p(level - 1)  * spth( level )              * sum1
  End Do

  ! 2 calculate (profile / reference profile) ratios; tr wr or

  If ( coef % nwvcont > 0 ) Then
    Do level = prof % nlevels, 1, -1
      prof_ad % cgw( level ) = prof_ad % cgw( level )                     &
        +                    wr_cg_ad(level) / coef % wstar(levels ( level) )
      prof_ad % cgt( level ) = prof_ad % cgt( level )                     &
        +                    tr_cg_ad(level) / coef % tstar(levels ( level) )
    End Do
  Endif

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     Do level = prof % nlevels, 1, -1
        o_ad( level ) = o_ad( level ) + 1._jprb/coef % ostar(levels ( level))  &
                                                         * or_ad( level )
     End Do
  Endif

  Do level = prof % nlevels, 1, -1
    w_ad( level ) = w_ad( level ) + 1._jprb/coef % wstar(levels ( level))   &
                                                         * wr_ad( level )

    t_ad( level ) = t_ad( level ) + 1._jprb/coef % tstar(levels ( level))   &
                                                         * tr_ad( level ) 
    j = coef % fmv_gas_pos(gas_id_mixed)
    prof_ad % t( level ) = prof_ad % t( level ) &
      &     + ta_ad( level )/coef % ref_prfl_t (levels ( level), j )  
  End Do

  ! 1 profile layer quantities

  geom_ad % pth(:) = geom_ad % pth(:) + spth_ad(:)/20000._jprb

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     
     prof_ad % o3(1 : prof % nlevels-1) = prof_ad % o3(1 : prof % nlevels-1)&
       &                  + 0.5_jprb                * o_ad(2 : prof % nlevels )
     prof_ad % o3(2 : prof % nlevels) = prof_ad % o3(2 : prof % nlevels)&
       &                  + 0.5_jprb                * o_ad(2 : prof % nlevels )

     prof_ad % o3(1) = prof_ad % o3(1) +         o_ad(1)

  Endif

  prof_ad % q(1 : prof % nlevels-1) = prof_ad % q(1 : prof % nlevels-1)&
       &                  + 0.5_jprb                * w_ad(2 : prof % nlevels )
  prof_ad % q(2 : prof % nlevels) = prof_ad % q(2 : prof % nlevels)&
       &                  + 0.5_jprb                * w_ad(2 : prof % nlevels )

  prof_ad % q(1) = prof_ad % q(1) +              w_ad(1)
  
  prof_ad % t(1 : prof % nlevels-1) = prof_ad % t(1 : prof % nlevels-1)&
       &                  + 0.5_jprb                * t_ad(2 : prof % nlevels )
  prof_ad % t(2 : prof % nlevels) = prof_ad % t(2 : prof % nlevels)&
       &                  + 0.5_jprb                * t_ad(2 : prof % nlevels )

  prof_ad % t(1) = prof_ad % t(1) +              t_ad(1)

  If (lhook) Call dr_hook('RTLIMB_SETPREDICTORS_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_setpredictors_ad
