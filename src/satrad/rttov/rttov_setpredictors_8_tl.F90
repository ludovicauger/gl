!
Subroutine rttov_setpredictors_8_tl( &
     & nprofiles,  &!in
     & prof,        &! in
     & prof_tl,     &! in
     & geom,        &! in
     & coef,        &! in
     & aux,         &! in
     & predictors,  &! in
     & predictors_tl,  &! inout
     & raytracing,    &
     & raytracing_tl  ) ! inout 
  ! 
  ! Description
  ! RTTOV-8 Model
  ! TL of rttov_setpredictors_8
  ! To calculate and store the profile variables (predictors) required
  ! in subsequent transmittance calculations.
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  ! see RTTOV7 science and validation report pages 18/19
  ! variable names are close to the documentation
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0   29/01/2003  Original - copy of RTTOV7 model (P Brunel)
  !                               as a template for RTTOV-8
  !  1.1   17/09/2003  Added predictors for wv line and continuum and CO2 (R Saunders)
  !  1.2   03/06/2004  Parkind parametrisation, correction of wwr_tl calculation
  !                    simplify TL of predictor 9 for WVL (P. Brunel)
  !  1.3   23/02/2005  Correction of Twr definition (P. Brunel)
  !  1.4   29/03/2005  Add end of header comment (J. Cameron)
  !  1.5   07/12/2005  Add surface humidity (R. Saunders)
  !  1.6   03/03/2006  Marco Matricardi (ECMWF):
  !           --       Introduced altitude dependent local zenith angle
  !  1.7   14/04/2007  Corrected CO2 profile logic (R Saunders)
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
      & gravity       ,&
      & sensor_id_mw  ,&
      & use_q2m 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
      & rttov_coef     ,&
      & profile_Type   ,&
      & geometry_Type  ,&
      & profile_aux    ,&
      & predictors_Type,&
      & raytracing_type 

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)  :: prof(nprofiles)
  Type(profile_Type),    Intent(in)  :: prof_tl(nprofiles)
  Type(rttov_coef),      Intent(in)  :: coef
  Type(geometry_Type),   Intent(in)  :: geom(nprofiles)
  Type(predictors_Type), Intent(in)  :: predictors
  Type(predictors_Type), Intent(inout) :: predictors_tl ! in because of mem allocation
  Type(raytracing_type), Intent(in)  :: raytracing
  Type(raytracing_type), Intent(in)  :: raytracing_tl
  Type(profile_aux) ,    Intent(in)    :: aux(nprofiles)        ! auxillary profiles info.

!INTF

  !local variables:
  Integer(Kind=jpim) :: level, iprof
  Integer(Kind=jpim) :: iv2, iv3

  ! user profile
  Real(Kind=Jprb) :: t(prof(1) % nlevels)
  Real(Kind=Jprb) :: w(prof(1) % nlevels)
  Real(Kind=jprb) :: o(prof(1) % nlevels)

  ! reference profile
  Real(Kind=Jprb) :: tr(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr(prof(1) % nlevels)
  Real(Kind=jprb) :: or(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr(prof(1) % nlevels)

  ! user - reference
  Real(Kind=Jprb) :: dt(prof(1) % nlevels)
  Real(Kind=Jprb) :: dtabs(prof(1) % nlevels)

  ! pressure weighted
  Real(Kind=Jprb) :: tw(prof(1) % nlevels)
  Real(Kind=jprb) :: ww(prof(1) % nlevels)
  Real(Kind=jprb) :: ow(prof(1) % nlevels)

  ! intermediate variables
  Real(Kind=Jprb) :: sum1,sum2
  Real(Kind=Jprb) :: deltac(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sq(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sqrt(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_4(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_wr(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_wrwr(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_or(prof(1) % nlevels)

  ! TL variables
  Real(Kind=Jprb) :: t_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: w_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: o_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: tr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: or_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2r_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: dt_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: tw_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ww_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ow_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2w_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: sec_or_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr_tl(prof(1) % nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !-------------------------------------------------------------------------------
  ! Recompute direct variables
  !-------------------------------------------------------------------------------
  ! 1) profile layer mean quantities
  !------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_TL',0_jpim,ZHOOK_HANDLE)

Do iprof = 1, nprofiles

  t(1) = prof(iprof) % t(1)
  t(2 : prof(1) % nlevels ) = ( prof(iprof) % t(1 : prof(1) % nlevels-1) + &
          & prof(iprof) % t(2 : prof(1) % nlevels  ) ) / 2._JPRB 

  w(1) = prof(iprof) % q(1)
  w(2 : prof(1) % nlevels ) = ( prof(iprof) % q(1 : prof(1) % nlevels-1) + &
          & prof(iprof) % q(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  !
  If ( use_q2m )Then
  ! include surface humidity
    iv3 = aux(iprof) % nearestlev_surf - 1
    iv2 = aux(iprof) % nearestlev_surf
    If ( iv2 <= coef % nlevels) Then
      w(iv2) = (prof(iprof) % s2m % q  + prof(iprof) % q(iv3)) / 2._JPRB
    Endif
  Endif
  !
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o(1) = prof(iprof) % o3(1)
     o(2 : prof(1) % nlevels ) = ( prof(iprof) % o3(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % o3(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif
  ! Direct value of co2 NOT needed for TL

  !------------------------------------------------------------------------------
  !2) calculate deviations from reference profile (layers)
  !------------------------------------------------------------------------------
  dt(:)  = t(:) - coef % tstar(:)
  dtabs(:) = Abs(dt(:))
  !------------------------------------------------------------------------------
  !3) calculate (profile / reference profile) ratios; tr wr or
  ! if no input O3 profile, set to reference value (or =1)
  !------------------------------------------------------------------------------
  tr(:) = t(:) / coef % tstar(:)
  wr(:) = w(:) / coef % wstar(:)
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
    or(:) = o(:) / coef % ostar(:)
  else
    or(:) = 1._JPRB
  endif
  !-------------------------------------------------------------------
  ! 4. calculate profile / reference profile sums: tw wwr twr
  !--------------------------------------------------------------------
  tw(1) = 0.
  Do level = 2 , prof(1) % nlevels
     tw( level ) = tw( level-1 ) + coef % dpp( level ) * tr ( level -1 )
  End Do
  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )  *  t ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     wwr ( level ) = sum1 / sum2
  End Do

  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w    ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     ww ( level ) = sum1 / sum2
  End Do

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      o       ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ostar ( level )
        ow ( level ) = sum1 / sum2
     End Do
  Else
     ow(:) = 1._JPRB
  Endif

  ! Direct value of co2w NOT needed for TL
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     twr (1 ) =  1._JPRB
     Do level = 2, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t        ( level-1 )
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level-1 )
        twr ( level ) = sum1 / sum2
     End Do
  Else
     twr(:) = 1._JPRB
  Endif
  !-------------------------------------------------------------------------------
  ! Now compute TL variables
  !-------------------------------------------------------------------------------
  ! 1) profile layer mean quantities
  !------------------------------------------------------------------------------
  t_tl(1) = prof_tl(iprof) % t(1)
  t_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % t(1 : prof(1) % nlevels-1) + &
          & prof_tl(iprof) % t(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  w_tl(1) = prof_tl(iprof) % q(1)
  w_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % q(1 : prof(1) % nlevels-1) + &
          & prof_tl(iprof) % q(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  ! include tl surface humidity
  If ( use_q2m )Then
    If ( iv2 <= coef % nlevels) Then
      w_tl(iv2) = (prof_tl(iprof) % s2m % q  + prof_tl(iprof) % q(iv3)) / 2._JPRB 
    Endif
  Endif
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o_tl(1) = prof_tl(iprof) % o3(1)
     o_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % o3(1 : prof(1) % nlevels-1) + &
             & prof_tl(iprof) % o3(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    co2_tl(1) = prof_tl(iprof) % co2(1)
    co2_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % co2(1 : prof(1) % nlevels-1) + &
          & prof_tl(iprof) % co2(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif
  !------------------------------------------------------------------------------
  !2) calculate deviations from reference profile (layers)
  !------------------------------------------------------------------------------
  dt_tl(:)  = t_tl(:)
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     dto_tl(:) = t_tl(:)
  Else
     dto_tl(:) = 0._JPRB
  Endif
  !------------------------------------------------------------------------------
  !3) calculate (profile / reference profile) ratios; tr_tl wr_tl or_tl
  !------------------------------------------------------------------------------
  tr_tl(:) = t_tl(:) / coef % tstar(:)
  wr_tl(:) = w_tl(:) / coef % wstar(:)
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     or_tl(:) = o_tl(:) / coef % ostar(:)
  Else
     or_tl(:) = 0._JPRB
  Endif
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2r_tl(:) = co2_tl(:) / coef % co2star(:)
  Else
     co2r_tl(:) = 0._JPRB
  Endif
  !-------------------------------------------------------------------------
  ! 4. calculate profile / reference profile sums: tw_tl ww_tl ow_tl co2w_tl
  !-------------------------------------------------------------------------
  tw_tl(1) = 0._JPRB
  Do level = 2 , prof(1) % nlevels
     tw_tl( level ) = tw_tl( level-1 ) + coef % dpp( level ) * tr_tl ( level -1 )
  End Do

  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w_tl    ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     ww_tl ( level ) = sum1 / sum2
  End Do
  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) * ( w_tl  ( level )  *  t    ( level ) + &
                                          & w     ( level )  *  t_tl ( level ) ) 
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     wwr_tl ( level ) = sum1 / sum2
  End Do

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      o_tl    ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ostar ( level )
        ow_tl ( level ) = sum1 / sum2
     End Do
  Else
     ow_tl(:) = 0._JPRB
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2_tl     ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
        co2w_tl ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     twr_tl (1 ) =  0._JPRB
    Do level = 2, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t_tl     ( level-1 )
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level-1 )
        twr_tl ( level ) = sum1 / sum2
     End Do
  Else
    co2w_tl(:) = 0._JPRB
    twr_tl(:) = 0._JPRB
  Endif
  ! End of TL profile calcs
  ! ATTENTION
  !  w_tl(:) = prof_tl(iprof) % q(:)

  !5) set predictors for RTTOV-8 options
  !--

  !5.1 mixed gases
  !---
     predictors_tl % mixedgas(1,:,iprof) = raytracing_tl % pathsat(:,iprof) 
     predictors_tl % mixedgas(2,:,iprof) = raytracing_tl % pathsat(:,iprof)*2          * &
                                         & raytracing % pathsat(:,iprof) 
     predictors_tl % mixedgas(3,:,iprof) = tr_tl(:)*raytracing % pathsat(:,iprof)  + &
                                         & raytracing_tl % pathsat(:,iprof) * tr(:) 
     predictors_tl % mixedgas(4,:,iprof) = 2._JPRB * tr_tl(:)                    * &
                                         & predictors % mixedgas(3,:,iprof)            + &
                                         & raytracing_tl % pathsat(:,iprof)            * &
                                         & predictors % mixedgas(5,:,iprof)**2 
     predictors_tl % mixedgas(5,:,iprof) = tr_tl(:)
     predictors_tl % mixedgas(6,:,iprof) = 2._JPRB * tr_tl(:) * tr(:)
     predictors_tl % mixedgas(7,:,iprof) = raytracing_tl % pathsat(:,iprof)*tw(:)  + &
                                         & tw_tl(:)*raytracing % pathsat(:,iprof) 
     predictors_tl % mixedgas(8,:,iprof) = raytracing_tl % pathsat(:,iprof)*tw(:)  / &
                                         & tr(:)                                 + &
                                         & tw_tl(:)*raytracing % pathsat(:,iprof)  / &
                                         & tr(:)                                 - &
                                         & tr_tl(:)*tw(:)                    * &
                                         & raytracing % pathsat(:,iprof)/tr(:)**2._JPRB 
     predictors_tl % mixedgas(9,:,iprof) = raytracing_tl % pathsat(:,iprof)*0.5_JPRB   /  &
                                         & predictors % mixedgas(9,:,iprof) 
     predictors_tl % mixedgas(10,1,iprof)=0
     predictors_tl % mixedgas(10,2:prof(1) % nlevels,iprof)= raytracing_tl % pathsat(2:prof(1) % nlevels, iprof)*0.5_JPRB   * &
                                           & tw(2:prof(1) % nlevels)**0.25_JPRB                      / &
                                           & predictors % mixedgas(9,2:prof(1) % nlevels,iprof)            + &
                                           & tw_tl(2:prof(1) % nlevels)*0.25_JPRB                    * &
                                           & predictors % mixedgas(9,2:prof(1) % nlevels,iprof)            / &
                                           & tw(2:prof(1) % nlevels)**0.75 

  !5.2 water vapour lines based on RTIASI
  !--------------------------------------

  sec_wr         = raytracing%pathsat(:,iprof) * wr(:)
  sec_wrwr       = sec_wr(:) * wr(:)
  sec_wr_tl(:)   = raytracing%pathsat(:,iprof) * wr_tl(:)+ raytracing_tl%pathsat(:,iprof)    * wr(:)
  sec_wrwr_tl(:) = sec_wr_tl(:)          * wr(:)   + predictors%watervapour(7,:,iprof) * wr_tl(:)
  predictors_tl % watervapour(:,:,iprof)  = 0._JPRB
  predictors_tl % watervapour(1,:,iprof)  = 2._JPRB *  predictors % watervapour(7,:,iprof) * sec_wr_tl(:)
  predictors_tl % watervapour(2,:,iprof)  = raytracing%pathsat(:,iprof)    * ww_tl(:)    + &
                                      & raytracing_tl%pathsat(:,iprof) * ww(:) 
  predictors_tl % watervapour(3,:,iprof)  =  2._JPRB * predictors % watervapour(2,:,iprof) * raytracing%pathsat(:,iprof) &
                                       & * ww_tl(:) +  &
                                       & 2._JPRB * predictors % watervapour(2,:,iprof) * raytracing_tl%pathsat(:,iprof) * ww(:) 
  predictors_tl % watervapour(4,:,iprof)  =  predictors % watervapour(7,:,iprof) * dt_tl(:) + sec_wr_tl(:) * dt(:)
  predictors_tl % watervapour(5,:,iprof)  = 0.5_JPRB * sec_wr_tl(:) /  predictors % watervapour(5,:,iprof)
  predictors_tl % watervapour(6,:,iprof)  = 0.25_JPRB * sec_wr_tl(:) /  predictors % watervapour(6,:,iprof)**3
  predictors_tl % watervapour(7,:,iprof)  =  sec_wr_tl(:)
  predictors_tl % watervapour(8,:,iprof)  = 3._JPRB * predictors % watervapour(1,:,iprof) * sec_wr_tl(:)
  ! NB can we sort this next one out?
  predictors_tl % watervapour(9,:,iprof)  =  dtabs(:) * &
                                        & (sec_wr_tl(:) * dt(:) + 2 * predictors % watervapour(7,:,iprof)  * dt_tl(:) )  
  predictors_tl % watervapour(10,:,iprof) = predictors % watervapour(5,:,iprof) * dt_tl(:)    + &
                                      & 0.5_JPRB * dt(:) * sec_wr_tl(:)             / &
                                       & predictors % watervapour(5,:,iprof)  
  predictors_tl % watervapour(11,:,iprof) = sec_wrwr_tl(:)/wwr(:)-wwr_tl(:)*sec_wrwr(:)/wwr(:)**2
  predictors_tl % watervapour(12,:,iprof) = 0.5*raytracing_tl%pathsat(:,iprof)/Sqrt(raytracing%pathsat(:,iprof))&
                                      & *(wr(:)**1.5_JPRB / wwr(:)) +  &
                                      & sqrt(raytracing%pathsat(:,iprof))*1.5*wr_tl(:)*wr(:)**0.5/ wwr(:)-   &
                                      & sqrt(raytracing%pathsat(:,iprof))*wwr_tl(:)* wr(:)**1.5_JPRB / wwr(:)**2 
  !
  !predictors_tl % watervapour(12,:,iprof)  = 1.5 * sec_wr(:)**0.5 * wr_tl(:) / wwr(:) - &
  !                                    &  * wr * sec_wr(:)**0.5 * wwr_tl(:) / (wwr(:) * wwr(:))
  !
  !5.3 water vapour continuum transmittance based on RTIASI
  !--------------------------------------------------------
  !
  If ( coef % nwvcont > 0 ) Then
    tr_sq(:) = tr(:) * tr(:)
    tr_4(:) = tr_sq(:) * tr_sq(:)
    !predictors_tl % wvcont(:,:,iprof)  = 0._JPRB
    predictors_tl % wvcont(1,:,iprof)  = sec_wrwr_tl(:) / tr(:) -  predictors % wvcont(1,:,iprof) * tr_tl(:) / tr(:)
    predictors_tl % wvcont(2,:,iprof)  = sec_wrwr_tl(:) / tr_4(:) - 4 * predictors % wvcont(1,:,iprof) * tr_tl(:) / &
                                      & tr_4(:) 
    predictors_tl % wvcont(3,:,iprof)  = sec_wr_tl(:) / tr(:) -  predictors % watervapour(7,:,iprof) * tr_tl(:) / tr_sq(:)
    predictors_tl % wvcont(4,:,iprof)  = sec_wr_tl(:) / tr_sq(:) - 2 * predictors % watervapour(7,:,iprof) * tr_tl(:) / &
                                      & (tr_sq(:)*tr(:)) 
  Endif
  !
  !5.4 ozone
  !---------

  If ( coef % nozone > 0 ) Then
     sec_or   (:) = raytracing%pathsat(:,iprof)* or(:)
     sec_or_tl(:) = raytracing_tl%pathsat(:,iprof)* or(:)+or_tl(:)*raytracing%pathsat(:,iprof) 
     predictors_tl % ozone(1,:,iprof)  = &
            & sec_or_tl(:) 
     predictors_tl % ozone(2,:,iprof)  = &
            & 0.5_JPRB * sec_or_tl(:) / predictors % ozone(2,:,iprof) 
     predictors_tl % ozone(3,:,iprof)  = &
            & sec_or_tl(:) * predictors % ozone(3,:,iprof) / predictors % ozone(1,:,iprof)&
            & + predictors % ozone(1,:,iprof) * dto_tl(:) 
     predictors_tl % ozone(4,:,iprof)  = &
            & 2 * sec_or_tl(:) * predictors % ozone(1,:,iprof) 
     predictors_tl % ozone(5,:,iprof)  = &
            & 0.5_JPRB * sec_or_tl(:) * predictors % ozone(3,:,iprof) /&
                & ( predictors % ozone(1,:,iprof) *predictors % ozone(2,:,iprof))&
            & + predictors % ozone(2,:,iprof) * dto_tl(:) 
     predictors_tl % ozone(6,:,iprof)  = sec_or_tl(:) * or(:) * ow (:)  +  &
                                       & or_tl(:)*sec_or(:)* ow (:)  +  &
                                       & ow_tl(:)*sec_or(:) * or(:) 
     predictors_tl % ozone(7,:,iprof)  =predictors_tl % ozone(2,:,iprof) * or(:) / ow(:)  +&
                                      & or_tl(:)*predictors % ozone(2,:,iprof) /ow(:)  -&
                                      & ow_tl(:)*predictors % ozone(2,:,iprof) * or(:) /ow(:)**2 
     predictors_tl % ozone(8,:,iprof)  = sec_or_tl(:) * ow(:)  +  &
                                       & sec_or(:) * ow_tl(:) 
     predictors_tl % ozone(9,:,iprof)= raytracing%pathsat(:,iprof)*or_tl(:)  * &
                                     & Sqrt(predictors % ozone(10,:,iprof))      + &
                                     & predictors % ozone(1,:,iprof)*0.5         * &
                                     & raytracing%pathsat(:,iprof)*ow_tl(:)      / &
                                     & Sqrt(predictors % ozone(10,:,iprof))      + &
                                     & 1.5*raytracing_tl%pathsat(:,iprof)        * &
                                     & or(:)*Sqrt(predictors % ozone(10,:,iprof)) 
     predictors_tl % ozone(10,:,iprof)= raytracing_tl%pathsat(:,iprof)*ow(:) + &
                                      & raytracing%pathsat(:,iprof)*ow_tl(:) 
     predictors_tl % ozone(11,:,iprof)=2*ow_tl(:)*raytracing%pathsat(:,iprof)* &
                                            & predictors % ozone(10,:,iprof)  + &
                                     & 2*raytracing_tl%pathsat(:,iprof)*ow(:)* &
                                              & predictors % ozone(10,:,iprof) 
  Endif
  !
  !5.5 cloud
  !---------
  If ( prof(iprof) % clw_Data .And. coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:) / (4.3429_JPRB * gravity)

     predictors_tl % clw(:,iprof)    = deltac(:) * prof_tl(iprof)%clw(:) * geom(iprof)%seczen

     predictors_tl % clw(2:prof(1) % nlevels,iprof) =          &
            & 0.5_JPRB *                                       &
           & ( predictors_tl % clw(2:prof(1) % nlevels,iprof) + &
            & deltac(2:prof(1) % nlevels) * prof_tl(iprof)%clw(1:prof(1) % nlevels-1) * &
            & geom(iprof)%seczen ) 
  Else
     predictors_tl % ncloud   = 0._JPRB
  Endif
  !
  !5.6 carbon dioxide transmittance based on RTIASI
  !-------------------------------------------------
  !
  If (  coef % nco2 > 0 ) Then
     tr_sqrt(:) = Sqrt(tr(:))
     predictors_tl % co2(1,:,iprof)    = raytracing%pathsat(:,iprof) * co2r_tl(:)
     predictors_tl % co2(2,:,iprof)    = 2 * tr_tl(:) * predictors % co2(5,:,iprof)
     predictors_tl % co2(3,:,iprof)    = raytracing%pathsat(:,iprof) * tr_tl(:)
     predictors_tl % co2(4,:,iprof)    = 2 * tr_tl(:) * predictors % co2(3,:,iprof)
     predictors_tl % co2(5,:,iprof)    = tr_tl(:)
     predictors_tl % co2(6,:,iprof)    = 0._JPRB
     predictors_tl % co2(7,:,iprof)    = raytracing%pathsat(:,iprof) * twr_tl(:)
     predictors_tl % co2(8,:,iprof)    = 2 * raytracing%pathsat(:,iprof) * Sqrt( predictors % co2(8,:,iprof)) * co2w_tl(:)
     predictors_tl % co2(9,:,iprof)    = 3 * twr(:) * twr(:) * twr_tl(:)
     predictors_tl % co2(10,:,iprof)   = raytracing%pathsat(:,iprof) * tr_sqrt(:) * twr_tl(:) + &
                                    & 0.5_JPRB * predictors % co2(7,:,iprof) * tr_tl(:) / tr_sqrt(:) 
  Endif

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_TL',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_setpredictors_8_tl
