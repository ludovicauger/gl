!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_setpredictors_tl( &
     levels,    & ! in
     prof,      & ! in
     prof_tl,   & ! in
     geom,      & ! in
     geom_tl,   & ! in
     coef,      & ! in
     predictors,& ! out
     predictors_tl ) ! inout

  !
  ! Method:
  !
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
  Type(profile_Type),    Intent(in)    :: prof_tl    
  Type(rtlimb_coef),     Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom       ! geometry
  Type(geometry_Type),   Intent(in)    :: geom_tl    
  Type(predictors_Type), Intent(in)    :: predictors ! predictors
  Type(predictors_Type), Intent(inout) :: predictors_tl 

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

  ! intermediate variables
  Real(Kind=jprb) :: sum1,sum2
  Real(Kind=jprb) :: deltac(prof %nlevels)
  Real(Kind=jprb) :: sec_or(prof %nlevels)
  Real(Kind=jprb) :: sec_wr(prof %nlevels)

  ! TL variables
  Real(Kind=jprb) :: t_tl(prof % nlevels)
  Real(Kind=jprb) :: w_tl(prof % nlevels)
  Real(Kind=jprb) :: o_tl(prof % nlevels)

  Real(Kind=jprb) :: tr_tl(prof % nlevels)
  Real(Kind=jprb) :: ta_tl(prof % nlevels)
  Real(Kind=jprb) :: wr_tl(prof % nlevels)
  Real(Kind=jprb) :: or_tl(prof % nlevels)
  Real(Kind=jprb) :: tr_cg_tl(prof % nlevels)
  Real(Kind=jprb) :: wr_cg_tl(prof % nlevels)
  Real(Kind=jprb) :: spth_tl(prof % nlevels)

  Real(Kind=jprb) :: tw_tl(prof % nlevels)
  Real(Kind=jprb) :: ww_tl(prof % nlevels)
  Real(Kind=jprb) :: wtw_tl(prof % nlevels)
  Real(Kind=jprb) :: ow_tl(prof % nlevels)
  Real(Kind=jprb) :: otw(prof % nlevels)
  Real(Kind=jprb) :: otw_tl(prof % nlevels)

  Real(Kind=jprb) :: sec_or_tl(prof %nlevels)
  Real(Kind=jprb) :: sec_wr_tl(prof %nlevels)

  Real(Kind=jprb) :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_SETPREDICTORS_TL',0,zhook_handle)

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

  ! TL variables
  t_tl(1) = prof_tl % t(1)
  t_tl(2 : prof_tl % nlevels ) = ( prof_tl % t(1 : prof_tl % nlevels-1) + &
           prof_tl % t(2 : prof_tl % nlevels  ) ) / 2

  w_tl(1) = prof_tl % q(1)
  w_tl(2 : prof_tl % nlevels ) = ( prof_tl % q(1 : prof_tl % nlevels-1) + &
           prof_tl % q(2 : prof_tl % nlevels  ) ) / 2

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     o_tl(1) = prof_tl % o3(1)
     o_tl(2 : prof_tl % nlevels ) = ( prof_tl % o3(1 : prof_tl % nlevels-1) + &
              prof_tl % o3(2 : prof_tl % nlevels  ) ) / 2
  Endif

  spth_tl(:) = geom_tl % pth(:)/20000._jprb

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

  ! TL variables
  Do level=1, prof % nlevels
    tr_tl( level ) = t_tl( level ) / coef % tstar(levels ( level))
    wr_tl( level ) = w_tl( level ) / coef % wstar(levels ( level))
    j = coef % fmv_gas_pos(gas_id_mixed)
    ta_tl( level ) = prof_tl % t( level) / coef % ref_prfl_t(levels ( level),j)
  End Do
  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     Do level=1, prof % nlevels
        or_tl( level ) = o_tl( level ) / coef % ostar(levels ( level))
     End Do
  Else
     or_tl(:) = 0._jprb
  Endif
  If ( coef % nwvcont > 0 ) Then
    Do level=1, prof % nlevels
      tr_cg_tl(level) = prof_tl % cgt( level ) / coef % tstar(levels ( level) )
      wr_cg_tl(level) = prof_tl % cgw( level ) / coef % wstar(levels ( level) )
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
     + prof % p(level - 1) * spth( level ) * w( level ) * t( level )
    Do j = levels ( level - 1 ) + 1, levels( level )
      sum2 = sum2 &
       + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % wstar( j )&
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
              + prof % p(level - 1)    * spth( level ) * o       ( level )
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

  ! TL variables
  sum1 = 0._jprb
  sum2 = 0._jprb
  tw_tl(1) = 0._jprb
  Do level = 2 , prof_tl % nlevels
     sum1 = sum1 &
       + prof % p(level-1) * spth_tl( level ) * t( level )  &
       + prof % p(level-1) * spth( level ) * t_tl( level )
     sum2 = sum2 &
       + prof % p(level-1) * coef % dzstar( levels ( level ) ) &
                           * coef % tstar( levels ( level ) )
     tw_tl( level ) = sum1 / sum2
  End Do

  sum1 = 0._jprb
  sum2 = 0._jprb
  ww_tl(1) = 0.0_jprb
  Do level = 2, prof % nlevels
     sum1 = sum1 &
         + prof % p(level - 1)  * spth_tl( level ) * w   ( level ) &
         + prof % p(level - 1)  * spth( level )    * w_tl( level )
     Do j = levels ( level - 1 ) + 1, levels( level )
       sum2 = sum2 &
         + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % wstar( j )
     End Do
     ww_tl ( level ) = sum1 / sum2
  End Do

  sum1 = 0._jprb
  sum2 = 0._jprb
  wtw_tl(1) = 0.0_jprb
  Do level = 2, prof % nlevels
    sum1 = sum1 &
     + prof%p(level - 1) * spth_tl( level ) * w( level )  * t( level )&
     + prof%p(level - 1) * spth( level )    * w_tl(level) * t( level )&
     + prof%p(level - 1) * spth( level )    * w( level )  * t_tl(level)
    Do j = levels ( level - 1 ) + 1, levels( level )
      sum2 = sum2 &
       + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % wstar( j )&
         * coef % tstar( j )
    End Do
    wtw_tl ( level ) = sum1 / sum2
  End Do

  ! if no input O3 profile, set to reference value 
  If ( coef % nozone > 0 ) Then
     If ( prof % ozone_Data ) Then 
       sum1 = 0._jprb
       sum2 = 0._jprb
       ow_tl(1) = 0.0_jprb
       Do level = 2, prof % nlevels
          sum1 = sum1 &
              + prof % p(level - 1)  * spth_tl( level ) * o   ( level ) &
              + prof % p(level - 1)  * spth( level )    * o_tl( level )
          Do j = levels ( level - 1 ) + 1, levels( level )
            sum2 = sum2 &
              + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )
          End Do
          ow_tl ( level ) = sum1 / sum2
       End Do

       sum1 = 0._jprb
       sum2 = 0._jprb
       otw_tl(1) = 0.0_jprb
       Do level = 2, prof % nlevels
         sum1 = sum1 &
          + prof%p(level - 1) * spth_tl( level ) * o( level )  * t( level )&
          + prof%p(level - 1) * spth( level )    * o_tl(level) * t( level )&
          + prof%p(level - 1) * spth( level )    * o( level )  * t_tl(level)
         Do j = levels ( level - 1 ) + 1, levels( level )
           sum2 = sum2 &
            + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )&
              * coef % tstar( j )
         End Do
         otw_tl ( level ) = sum1 / sum2
       End Do

     Else
       sum1 = 0._jprb
       sum2 = 0._jprb
       ow_tl(1) = 0.0_jprb
       Do level = 2, prof % nlevels
          sum1 = sum1 &
              + coef%ref_prfl_p( levels( level ) ) * spth_tl( level ) * coef % ostar( levels(level) )
          Do j = levels ( level - 1 ) + 1, levels( level )
            sum2 = sum2 &
              + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )
          End Do
          ow_tl ( level ) = sum1 / sum2
       End Do

       sum1 = 0._jprb
       sum2 = 0._jprb
       otw_tl(1) = 0.0_jprb
       Do level = 2, prof % nlevels
         sum1 = sum1 &
          + coef%ref_prfl_p( levels( level ) ) * spth_tl( level ) &
           * coef % ostar( levels(level) ) * coef % tstar( levels(level) ) 
         Do j = levels ( level - 1 ) + 1, levels( level )
           sum2 = sum2 &
            + coef%ref_prfl_p( j - 1 ) * coef%spthstar( j ) * coef % ostar( j )&
              * coef % tstar( j )
         End Do
         otw_tl ( level ) = sum1 / sum2
       End Do
     Endif
  Endif

  !4) set predictors
  !--

  !4.1 mixed gases
  !---

  predictors_tl % mixedgas(1,:)  = spth_tl(:)
  predictors_tl % mixedgas(2,:)  = 2._jprb * spth(:) * spth_tl(:)
  predictors_tl % mixedgas(3,:)  =   spth_tl(:) * tr(:)                 &
        &                          + spth(:)    * tr_tl(:) 
  predictors_tl % mixedgas(4,:)  = predictors_tl % mixedgas(3,:) * tr(:)      &
        &                          +  predictors % mixedgas(3,:) * tr_tl(:)
  predictors_tl % mixedgas(5,:)  = predictors_tl % mixedgas(4,:) * tr(:)      &
        &                          +  predictors % mixedgas(4,:) * tr_tl(:)
  predictors_tl % mixedgas(6,:)  = predictors_tl % mixedgas(5,:) * tr(:)      &
        &                          +  predictors % mixedgas(5,:) * tr_tl(:)
  predictors_tl % mixedgas(7,:)  = 1.5_jprb*Sqrt(spth(:)) * spth_tl(:) &
        &  * Sqrt(tr(:)) + spth(:)**1.5_jprb * 0.5_jprb * tr_tl(:) / Sqrt(tr(:))
  predictors_tl % mixedgas(8,:)  = tr_tl(:)
  predictors_tl % mixedgas(9,:)  = 2._jprb* tr(:) * tr_tl(:)
  predictors_tl % mixedgas(10,:) = tw_tl(:)
  predictors_tl % mixedgas(11,:) = 2._jprb* tw(:) * tw_tl(:)

  If( predictors % nmixed > 11 )Then
    predictors_tl % mixedgas(12,:) = spth_tl(:) * ta(:) + spth(:) * ta_tl(:)
    predictors_tl % mixedgas(13,:) = 0.5_jprb     &
        &                          * (spth_tl(:)*tr(:) + spth(:)*tr_tl(:)) / &
        &                            Sqrt(spth(:) * tr(:))
    predictors_tl % mixedgas(14,:) = -1.0_jprb/tr(:)**2 * tr_tl(:)
  End If

  !4.2 water vapour 
  !----------------

  sec_wr(:) = spth(:) * wr(:)
  sec_wr_tl(:) = spth_tl(:) * wr(:) + spth(:) * wr_tl(:)
  predictors_tl % watervapour(1,:)  = sec_wr_tl(:)
  predictors_tl % watervapour(2,:)  = sec_wr_tl(:) * tr(:)                    &
        &                             +  sec_wr(:) * tr_tl(:)
  predictors_tl % watervapour(3,:)  = predictors_tl % watervapour(2,:) * tr(:)&
        &                           + predictors % watervapour(2,:) * tr_tl(:)
  predictors_tl % watervapour(11,:) = 0.5_jprb * ww_tl(:) / SQRT(ww(:))
  predictors_tl % watervapour(4,:)  = sec_wr_tl(:) / predictors % watervapour(11,:)&
   &  - sec_wr(:) / predictors % watervapour(11,:)**2 * predictors_tl % watervapour(11,:)
  predictors_tl % watervapour(5,:)  = sec_wr_tl(:) * predictors % watervapour(11,:)&
   &                                + sec_wr(:) * predictors_tl % watervapour(11,:)
  predictors_tl % watervapour(6,:)  = 0.5_jprb * sec_wr_tl(:) / SQRT(sec_wr(:))
  predictors_tl % watervapour(7,:)  = predictors_tl % watervapour(6,:) * tr(:)&
        &                           + predictors % watervapour(6,:) * tr_tl(:)
  predictors_tl % watervapour(8,:)  = predictors_tl % watervapour(6,:)        &
        &                                / predictors % watervapour(11,:)     &
        & - predictors % watervapour(6,:) / predictors % watervapour(11,:)**2 &
        &                                * predictors_tl % watervapour(11,:)
  predictors_tl % watervapour(9,:)  = predictors_tl % watervapour(6,:) * SQRT(wtw(:))&
        &     + predictors % watervapour(6,:) * 0.5_jprb * wtw_tl(:) / SQRT(wtw(:))
  predictors_tl % watervapour(10,:) = 2._jprb * sec_wr(:) * sec_wr_tl(:)
  predictors_tl % watervapour(12,:) = 2._jprb * ww(:) * ww_tl(:)

  !4.3 ozone
  !---------
  ! if no input O3 profile, variables or, ow  have been set
  ! to the reference profile values 
  If ( coef % nozone > 0 ) Then
     sec_or(:)    = spth(:) * or(:)
     sec_or_tl(:) = spth_tl(:) * or(:) + spth(:) * or_tl(:)
     predictors_tl % ozone(1,:)  = sec_or_tl(:)		
     predictors_tl % ozone(2,:)  = sec_or_tl(:) * tr(:) + sec_or(:) * tr_tl(:)
     predictors_tl % ozone(3,:)  = predictors_tl % ozone(2,:) * tr(:)         &
        &                          +  predictors % ozone(2,:) * tr_tl(:)
     predictors_tl % ozone(10,:) = 0.5_jprb * ow_tl(:) / Sqrt(ow(:))
     predictors_tl % ozone(4,:)  = sec_or_tl(:) / predictors % ozone(10,:)    &
      & - sec_or(:) / predictors % ozone(10,:)**2 * predictors_tl % ozone(10,:)
     predictors_tl % ozone(5,:)  = sec_or_tl(:) * predictors % ozone(10,:)    &
        &                           + sec_or(:) * predictors_tl % ozone(10,:)
     predictors_tl % ozone(6,:)  = 0.5_jprb * sec_or_tl(:) / SQRT(sec_or(:))
     predictors_tl % ozone(7,:)  = predictors_tl % ozone(6,:) * tr(:)         &
        &                          +  predictors % ozone(6,:) * tr_tl(:)
     predictors_tl % ozone(8,:)  = 1.5_jprb*Sqrt(sec_or(:)) * sec_or_tl(:) / ow(:) &
        &                         - sec_or(:)**1.5_jprb * ow_tl(:) / ( ow(:)*ow(:) )
     predictors_tl % ozone(9,:)  = spth_tl * tr(:)**3                  &
        &                        + spth(:) * 3._jprb * tr(:) * tr(:) * tr_tl(:)
     predictors_tl % ozone(11,:) = 2._jprb* ow(:) * ow_tl(:)
     predictors_tl % ozone(12,:) = 0.5_jprb * otw_tl(:) / Sqrt(otw(:))
     predictors_tl % ozone(13,:) = 2._jprb* otw(:) * otw_tl(:)

     If ( predictors % nozone > 13 ) Then
       predictors_tl % ozone(14,:) = spth_tl(:) * or(:)**0.25_jprb    &
         &                     + spth(:) * 0.25_jprb* or(:)**(-0.75_jprb) * or_tl(:)
     Endif

  Endif

  !4.4 WV continuum
  !----------------
  If ( coef % nwvcont > 0 ) Then
    sec_wr(:) = spth(:) * wr_cg(:)
    sec_wr_tl(:) = spth_tl(:) * wr_cg(:) + spth(:) * wr_cg_tl(:)
    predictors_tl % wvcont(1,:)  = sec_wr_tl(:) / tr_cg(:)     &
        &                     - sec_wr(:) / (tr_cg(:) * tr_cg(:)) * tr_cg_tl(:)
    predictors_tl % wvcont(2,:)  = predictors_tl % wvcont(1,:) / tr_cg(:)    &
        &               - predictors % wvcont(1,:) / tr_cg(:)**2 * tr_cg_tl(:)
    predictors_tl % wvcont(3,:)  = predictors_tl % wvcont(1,:) * wr_cg(:)    &
        &                          +  predictors % wvcont(1,:) * wr_cg_tl(:)
    predictors_tl % wvcont(4,:)  = predictors_tl % wvcont(3,:) / tr_cg(:)**3 &
        &          - 3._jprb * predictors % wvcont(3,:) / tr_cg(:)**4 * tr_cg_tl(:)

  Endif

  If (lhook) Call dr_hook('RTLIMB_SETPREDICTORS_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_setpredictors_tl
