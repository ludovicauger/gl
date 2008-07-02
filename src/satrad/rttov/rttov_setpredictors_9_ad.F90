!
Subroutine rttov_setpredictors_9_ad( &
     & nprofiles,  &!in
      & prof,        &! in
      & prof_ad,     &! inout
      & geom,        &! in
      & coef,        &! in
      & predictors,  &! in
      & predictors_ad,&
      & raytracing,  &
      & raytracing_ad ) ! inout  

  ! Description
  ! RTTOV-8 Model
  ! AD of rttov_setpredictors_8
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
  !  1.0   01/06/2005  Marco Matricardi (ECMWF):
  !           --       New routine based on rttov_setpredictors_ad.F90.
  !           --       Variable trace gases CO2, N2O,CO and CH4
  !           --       introduced for IASI and AIRS.
  !           --       Altitude dependent local zenith angle also
  !           --       introduced.
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
       & gravity    ,&
       & sensor_id_mw  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
       & rttov_coef     ,&
       & profile_Type   ,&
       & geometry_Type  ,&
       & predictors_Type,&
       & raytracing_type  

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(inout)  :: prof_ad(nprofiles)
  Type(rttov_coef),      Intent(in)     :: coef
  Type(geometry_Type),   Intent(in)     :: geom(nprofiles)
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_ad
  Type(raytracing_type), Intent(in)     :: raytracing
  Type(raytracing_type), Intent(inout)  :: raytracing_ad

!INTF

  !local variables:
  Integer(Kind=jpim) :: level, iprof
  ! user profile
  Real(Kind=Jprb) :: t(prof(1) % nlevels)
  Real(Kind=Jprb) :: w(prof(1) % nlevels)
  Real(Kind=Jprb) :: o(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2(prof(1) % nlevels)
  Real(Kind=jprb) :: co(prof(1) % nlevels)
  Real(Kind=jprb) :: n2o(prof(1) % nlevels)
  Real(Kind=jprb) :: ch4(prof(1) % nlevels)

  ! reference profile
  Real(Kind=Jprb) :: tr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tro(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: or(prof(1) % nlevels)
  Real(Kind=jprb) :: co2r(prof(1) % nlevels)
  Real(Kind=jprb) :: n2or(prof(1) % nlevels)
  Real(Kind=jprb) :: cor(prof(1) % nlevels)
  Real(Kind=jprb) :: ch4r(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr(prof(1) % nlevels)

  ! user - reference
  Real(Kind=Jprb) :: dt(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto(prof(1) % nlevels)
  Real(Kind=Jprb) :: dtabs(prof(1) % nlevels)

  ! pressure weighted
  Real(Kind=Jprb) :: tw(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuw(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuwr(prof(1) % nlevels)
  Real(Kind=jprb) :: ww(prof(1) % nlevels)
  Real(Kind=jprb) :: ow(prof(1) % nlevels)
  Real(Kind=jprb) :: co2w(prof(1) % nlevels)
  Real(Kind=jprb) :: n2ow(prof(1) % nlevels)
  Real(Kind=jprb) :: cow(prof(1) % nlevels)
  Real(Kind=jprb) :: ch4w(prof(1) % nlevels)
  Real(Kind=jprb) :: n2owr(prof(1) % nlevels)
  Real(Kind=jprb) :: cowr(prof(1) % nlevels)
  Real(Kind=jprb) :: ch4wr(prof(1) % nlevels)

  ! intermediate variables
  Real(Kind=Jprb) :: sum1,sum2
  Real(Kind=Jprb) :: deltac(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_ww(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_wwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_ow(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_twr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_tuw(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_co2w(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_ch4w(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_ch4wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_n2ow(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_n2owr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_cow(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_cowr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sq(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sqrt(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_4(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_wrwr(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_wr(prof(1) % nlevels)

  ! AD variables
  Real(Kind=Jprb) :: t_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: w_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: o_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2o_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: co_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: tr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: tro_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: or_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2r_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2or_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: cor_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4r_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: twr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuw_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuwr_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: dt_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: tw_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ww_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ow_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2w_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2ow_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: cow_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4w_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2owr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: cowr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4wr_ad(prof(1) % nlevels)


  Real(Kind=Jprb) :: sec_or_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr_ad(prof(1) % nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !-------------------------------------------------------------------------------
  ! Recompute Direct variables
  !-------------------------------------------------------------------------------
  !1) Profile layer quantities
  !-------------------------------------------------------------------------------

!-Temperature--------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_AD',0_jpim,ZHOOK_HANDLE)

Do iprof = 1, nprofiles

  t(1) = prof(iprof) % t(1)
  t(2 : prof(1) % nlevels ) = ( prof(iprof) % t(1 : prof(1) % nlevels-1) + &
           & prof(iprof) % t(2 : prof(1) % nlevels  ) ) / 2._JPRB  

!-H2O----------------------------------------------------------------------------
  w(1) = prof(iprof) % q(1)
  w(2 : prof(1) % nlevels ) = ( prof(iprof) % q(1 : prof(1) % nlevels-1) + &
           & prof(iprof) % q(2 : prof(1) % nlevels  ) ) / 2._JPRB  

!-O3-----------------------------------------------------------------------------
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o(1) = prof(iprof) % o3(1)
     o(2 : prof(1) % nlevels ) = ( prof(iprof) % o3(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % o3(2 : prof(1) % nlevels  ) ) / 2._JPRB  
  Endif

!-CO2----------------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2(1) = prof(iprof) % co2(1)
     co2(2 : prof(1) % nlevels ) = ( prof(iprof) % co2(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % co2(2 : prof(1) % nlevels  ) ) / 2._JPRB  
  Endif

!-N2O----------------------------------------------------------------------------
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     n2o(1) = prof(iprof) % n2o(1)
     n2o(2 : prof(1) % nlevels ) = ( prof(iprof) % n2o(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % n2o(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif

!-CO-----------------------------------------------------------------------------
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     co(1) = prof(iprof) % co(1)
     co(2 : prof(1) % nlevels ) = ( prof(iprof) % co(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % co(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif

!-CH4----------------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     ch4(1) = prof(iprof) % ch4(1)
     ch4(2 : prof(1) % nlevels ) = ( prof(iprof) % ch4(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % ch4(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif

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
  tr_sq(:) = tr(:) * tr(:)
  tr_4(:) = tr_sq(:) * tr_sq(:)
  tr_sqrt(:) = Sqrt(tr(:))

  wr(:) = w(:) / coef % wstar(:)

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
    tro(:) = t(:) / coef % to3star(:)
    or(:) = o(:) / coef % ostar(:)
    dto(:)  = t(:) - coef % to3star(:)
  else
    or(:) = 1._JPRB
    tro(:) = 1._JPRB
    dto(:) = 1._JPRB
  endif

!-CO2----------------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    co2r(:) = co2(:) / coef % co2star(:)
  else 
    co2r(:) = 1._JPRB  
  endif

!-N2O----------------------------------------------------------------------------
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
    n2or(:) = n2o(:) / coef % n2ostar(:)
  else
    n2or(:) = 1._JPRB
  endif

!-CO----------------------------------------------------------------------------
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
    cor(:) = co(:) / coef % costar(:)
  else
    cor(:) = 1._JPRB
  endif

!-CH4---------------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
    ch4r(:) = ch4(:) / coef % ch4star(:)
  else
    ch4r(:) = 1._JPRB
  endif
  !-------------------------------------------------------------------
  ! 4. calculate profile / reference profile sums: tw wwr
  !--------------------------------------------------------------------
  tw(1) = 0.
  Do level = 2 , prof(1) % nlevels
     tw( level ) = tw( level-1 ) + coef % dpp( level ) * tr ( level -1 )
  End Do

  sum1 = 0._JPRB
  sum2 = 0._JPRB
    Do level = 1, prof(1) % nlevels
        sum1 = sum1 +  t        ( level )
        sum2 = sum2 +  coef % tstar ( level )
        sum2_tuw(level ) =  sum2
        tuw ( level ) = sum1 / sum2 
      End Do

  tuwr(1)=coef % dpp( 1 ) *     t        ( 1 )                       / &
          & (coef % dpp( 1 ) * coef % tstar ( 1 )) 

  tuwr(2:prof(1) % nlevels)=tuw (2:prof(1) % nlevels)


  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0.OR.                               &
       & prof(iprof) % n2o_Data .And. coef % nn2o > 0.OR.                               &
       & prof(iprof) % co_Data  .And. coef % nco  > 0.OR.                               &
       & prof(iprof) % ch4_Data .And. coef % nch4 > 0)then 
    sum1 = 0._JPRB
    sum2 = 0._JPRB
      Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level )
        sum2_twr ( level ) =  sum2
        twr ( level ) = sum1 / sum2
      End Do
  Else
    sum2_twr ( : ) =  0._JPRB
    twr ( : )      = 1._JPRB
  endif

  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )  *  t ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     sum2_wwr ( level ) = sum2
     wwr(level) = sum1 / sum2
  End Do
  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     sum2_ww( level ) = sum2
     ww(level )=sum1/sum2
  End Do

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      o       ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ostar ( level )
        sum2_ow( level ) = sum2
        ow ( level ) = sum1 / sum2
     End Do
  Else
    sum2_ow( :) =  0._JPRB
    ow(:)       = 1._JPRB
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
        sum2_co2w ( level ) = sum2
        co2w( level ) =sum1/sum2
     End Do
  Else
    sum2_co2w( :) = 0._JPRB
    co2w(:)       = 1._JPRB
  Endif

!-N2O---------------------------------------------------------------------------
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        sum2_n2ow(level)=sum2
        n2ow ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      n2o     ( level )  *  t ( level )
       sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level )
       sum2_n2owr(level)=sum2
       n2owr ( level ) = sum1 / sum2
     End Do
  Else
    sum2_n2ow( :) = 0._JPRB
    sum2_n2owr( :)= 0._JPRB
    n2ow(:)       = 1._JPRB
    n2owr(:)      = 1._JPRB
  Endif

!-CO---------------------------------------------------------------------------
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        sum2_cow(level)=sum2
        cow ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      co     ( level )  *  t ( level )
       sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level )
       sum2_cowr(level)=sum2
       cowr ( level ) = sum1 / sum2
     End Do
  Else
    sum2_cow( :) = 0._JPRB
    sum2_cowr( :)= 0._JPRB
    cow(:)       = 1._JPRB
    cowr(:)      = 1._JPRB
  Endif

!-CH4---------------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels 
        sum1 = sum1 + coef % dpp( level ) *     ch4      ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        sum2_ch4w(level)=sum2
        ch4w ( level ) = sum1 / sum2
     End Do 
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      ch4     ( level )  *  t ( level )
       sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level )
       sum2_ch4wr(level)=sum2
       ch4wr ( level ) = sum1 / sum2
     End Do
  Else
    sum2_ch4w( :) = 0._JPRB
    sum2_ch4wr( :)= 0._JPRB
    ch4w(:)       = 1._JPRB
    ch4wr(:)      = 1._JPRB
  Endif
  !-------------------------------------------------------------------------
  ! Ajoint code
  !-------------------------------------------------------------------------
  w_ad(:)       = 0._JPRB
  wr_ad(:)      = 0._JPRB
  ww_ad(:)      = 0._JPRB
  wwr_ad(:)     = 0._JPRB
  sec_wr_ad(:)  = 0._JPRB
  sec_wrwr_ad(:)= 0._JPRB
  dt_ad(:)      = 0._JPRB
  dto_ad(:)     = 0._JPRB
  t_ad(:)       = 0._JPRB
  tr_ad(:)      = 0._JPRB
  tro_ad(:)     = 0._JPRB
  tw_ad(:)      = 0._JPRB
  twr_ad(:)     = 0._JPRB
  tuw_ad(:)     = 0._JPRB
  tuwr_ad(:)    = 0._JPRB
  ch4_ad(:)     = 0._JPRB
  ch4r_ad(:)    = 0._JPRB
  ch4w_ad(:)    = 0._JPRB
  ch4wr_ad(:)   = 0._JPRB
  co_ad(:)      = 0._JPRB
  cor_ad(:)     = 0._JPRB
  cow_ad(:)     = 0._JPRB
  cowr_ad(:)    = 0._JPRB
  n2o_ad(:)     = 0._JPRB
  n2or_ad(:)    = 0._JPRB
  n2ow_ad(:)    = 0._JPRB
  n2owr_ad(:)   = 0._JPRB
  co2_ad(:)     = 0._JPRB
  co2r_ad(:)    = 0._JPRB
  co2w_ad(:)    = 0._JPRB



  !5.9 ch4            transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then

    ch4r_ad(:) = ch4r_ad(:) +predictors_ad%ch4(11,:,iprof) *1.5*predictors%ch4(2,:,iprof)/ &
                 & ch4w(:)    
    ch4w_ad(:) = ch4w_ad(:) - predictors_ad%ch4(11,:,iprof)*predictors%ch4(2,:,iprof)**3 / &
                 & (raytracing%pathsat(:,iprof)*ch4w(:)**2) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(11,:,iprof)*0.5*ch4r(:)**1.5                    / &
                 & (raytracing%pathsat(:,iprof)**0.5*ch4w(:)) 

    ch4w_ad(:) = ch4w_ad(:) + raytracing%pathsat(:,iprof)*predictors_ad%ch4(10,:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(10,:,iprof)*ch4w(:) 

    ch4w_ad(:) = ch4w_ad(:) + predictors_ad%ch4(9,:,iprof)*predictors%ch4(10,:,iprof)    * &
                 & 2*raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(9,:,iprof)*2*predictors%ch4(10,:,iprof)*ch4w(:) 

    ch4wr_ad(:)= ch4wr_ad(:)+ predictors_ad%ch4(8,:,iprof) 

    ch4wr_ad(:)= ch4wr_ad(:)+ predictors_ad%ch4(7,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(7,:,iprof)*ch4wr(:) 

    ch4r_ad(:) = ch4r_ad(:) + predictors_ad%ch4(6,:,iprof)*raytracing%pathsat(:,iprof)   * &
                 & 0.25 /predictors%ch4(6,:,iprof)**3 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(6,:,iprof)*ch4r(:) * 0.25  /predictors%ch4(6,:,iprof)**3  

    dt_ad(:)   = dt_ad(:)   + predictors_ad%ch4(5,:,iprof)*ch4r(:)
    ch4r_ad(:) = ch4r_ad(:) + predictors_ad%ch4(5,:,iprof)*dt(:)

    ch4r_ad(:) = ch4r_ad(:) + predictors_ad%ch4(4,:,iprof)*predictors%ch4(1,:,iprof)     * &
                 & raytracing%pathsat(:,iprof)*2 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(4,:,iprof)*2 * predictors%ch4(1,:,iprof) *ch4r(:) 

    dt_ad(:)   = dt_ad(:)   + predictors_ad%ch4(3,:,iprof)*predictors%ch4(1,:,iprof)
    ch4r_ad(:) = ch4r_ad(:) + predictors_ad%ch4(3,:,iprof)*raytracing%pathsat(:,iprof)*dt(:)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(3,:,iprof)*ch4r(:)*dt(:) 

    ch4r_ad(:) = ch4r_ad(:)+predictors_ad%ch4(2,:,iprof)*0.5*raytracing%pathsat(:,iprof) / &
                 & predictors%ch4(2,:,iprof)  
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(2,:,iprof)*0.5*ch4r(:)/predictors%ch4(2,:,iprof) 

    ch4r_ad(:) = ch4r_ad(:) + predictors_ad%ch4(1,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%ch4(1,:,iprof)*ch4r(:) 

  endif



  !5.8 co             transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then

    cowr_ad(:)= cowr_ad(:)+predictors_ad%co(13,:,iprof)*0.25*raytracing%pathsat(:,iprof) * &
                & (raytracing%pathsat(:,iprof)*cowr(:))**(-0.75) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(13,:,iprof)*0.25*cowr(:)                          * &
                & (raytracing%pathsat(:,iprof)*cowr(:))**(-0.75) 

    cowr_ad(:)= cowr_ad(:) +predictors_ad%co(12,:,iprof)*raytracing%pathsat(:,iprof)*0.4 * &
                & (raytracing%pathsat(:,iprof)*cowr(:))**(-0.6) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(12,:,iprof)*cowr(:)*0.4                           * &
                & (raytracing%pathsat(:,iprof)*cowr(:))**(-0.6) 


    cor_ad(:) = cor_ad(:) + predictors_ad%co(11,:,iprof)*2*predictors%co(1,:,iprof)      / &
                & cow(:)**0.25 
    cow_ad(:) = cow_ad(:)-predictors_ad%co(11,:,iprof)*0.25*predictors%co(11,:,iprof)    / &
                & cow(:) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(11,:,iprof)*cor(:)**2  /cow(:)**0.25 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(10,:,iprof)*2*predictors%co(1,:,iprof)      / &
                & cow(:)**0.5 
    cow_ad(:) = cow_ad(:) - predictors_ad%co(10,:,iprof)*0.5*predictors%co(10,:,iprof)   / &
                & cow(:) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(10,:,iprof)*cor(:)**2 / SQRT(cow(:)) 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(9,:,iprof)*1.5*predictors%co(2,:,iprof)     / &
                & cow(:)  
    cow_ad(:) = cow_ad(:) - predictors_ad%co(9,:,iprof)*predictors%co(2,:,iprof)**3      / &
                & (raytracing%pathsat(:,iprof)*cow(:)**2) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(9,:,iprof)*0.5*cor(:)**1.5                        / &
                & (raytracing%pathsat(:,iprof)**0.5*cow(:)) 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(8,:,iprof)*2*predictors%co(1,:,iprof)       / &
                & cow(:)  
    cow_ad(:)  = cow_ad(:) - predictors_ad%co(8,:,iprof)*predictors%co(8,:,iprof)/cow(:)
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(8,:,iprof)*cor(:)**2/cow(:) 

    cor_ad(:)=cor_ad(:)+predictors_ad % co(7,:,iprof)*dtabs(:)                     * &
              & raytracing%pathsat(:,iprof)*dt(:) 
    dt_ad(:)=dt_ad(:)+predictors_ad % co(7,:,iprof)*dtabs(:)*predictors % co(1,:,iprof)*2
    raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % co(7,:,iprof)* &
             & dtabs(:)*cor(:)*dt(:) 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(6,:,iprof)*raytracing%pathsat(:,iprof)*0.25 / &
                & predictors%co(6,:,iprof)**3 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(6,:,iprof)* cor(:) *0.25 /predictors%co(6,:,iprof)**3 

    dt_ad(:)  = dt_ad(:)  + predictors_ad%co(5,:,iprof)*predictors%co(2,:,iprof)
    cor_ad(:) = cor_ad(:) + predictors_ad%co(5,:,iprof)*0.5*dt(:)                  * &
                & raytracing%pathsat(:,iprof)/predictors%co(2,:,iprof) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(5,:,iprof)*0.5*dt(:)*cor(:)/predictors%co(2,:,iprof) 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(4,:,iprof)*2*predictors%co(1,:,iprof)       * &
                & raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(4,:,iprof) *2*predictors%co(1,:,iprof)*cor(:) 

    dt_ad(:)  = dt_ad(:)  + predictors_ad%co(3,:,iprof)*predictors%co(1,:,iprof)
    cor_ad(:) = cor_ad(:) + predictors_ad%co(3,:,iprof)*dt(:)                      * &
                & raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(3,:,iprof)*cor(:)*dt(:) 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(2,:,iprof)*0.5*raytracing%pathsat(:,iprof)  / &
                & predictors%co(2,:,iprof)  
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(2,:,iprof)*0.5*cor(:) /predictors%co(2,:,iprof) 

    cor_ad(:) = cor_ad(:) + predictors_ad%co(1,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)                   + &
                & predictors_ad%co(1,:,iprof)*cor(:) 

  endif






  !5.7 n2o            transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
    dt_ad(:)   = dt_ad(:)+predictors_ad%n2o(13,:,iprof)*raytracing%pathsat(:,iprof)**2   * &
                 & n2owr(:) 
    n2owr_ad(:)= n2owr_ad(:)+predictors_ad%n2o(13,:,iprof)*raytracing%pathsat(:,iprof)**2* &
                 & dt(:) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(13,:,iprof)*2*raytracing%pathsat(:,iprof)*n2owr(:)*dt(:) 

    n2owr_ad(:)= n2owr_ad(:)+predictors_ad%n2o(12,:,iprof)*3                       * &
                 & predictors%n2o(8,:,iprof)**2*raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(12,:,iprof)*3                                   * &
                 & predictors%n2o(8,:,iprof)**2*n2owr(:) 

    n2owr_ad(:)= n2owr_ad(:)+predictors_ad%n2o(11,:,iprof)*2                       * &
                 & predictors%n2o(8,:,iprof)*raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(11,:,iprof)*predictors%n2o(8,:,iprof)*2*n2owr(:) 


    n2or_ad(:) = n2or_ad(:) + predictors_ad%n2o(10,:,iprof)*1.5*predictors%n2o(2,:,iprof)/ &
                 & n2ow(:) 
    n2ow_ad(:) = n2ow_ad(:) - predictors_ad%n2o(10,:,iprof)                        * &
                 & predictors%n2o(2,:,iprof)**3/(raytracing%pathsat(:,iprof)*n2ow(:)**2) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(10,:,iprof)*0.5*n2or(:)**1.5                    / &
                 & (raytracing%pathsat(:,iprof)**0.5*n2ow(:)) 

    n2owr_ad(:)= n2owr_ad(:)+ predictors_ad%n2o(9,:,iprof) 

    n2owr_ad(:)= n2owr_ad(:)+ predictors_ad%n2o(8,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(8,:,iprof)*n2owr(:) 

    n2ow_ad(:) = n2ow_ad(:) + predictors_ad%n2o(7,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(7,:,iprof)*n2ow(:) 

    n2or_ad(:) = n2or_ad(:) + predictors_ad%n2o(6,:,iprof)                         * &
                 & raytracing%pathsat(:,iprof)*0.25  / predictors%n2o(6,:,iprof)**3 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(6,:,iprof)*n2or(:) * 0.25/predictors%n2o(6,:,iprof)**3 

    dt_ad(:)   = dt_ad(:)   + predictors_ad%n2o(5,:,iprof)*n2or(:)
    n2or_ad(:) = n2or_ad(:) + predictors_ad%n2o(5,:,iprof)*dt(:)

    n2or_ad(:) = n2or_ad(:) + predictors_ad%n2o(4,:,iprof)*2*predictors%n2o(1,:,iprof)   * &
                 & raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(4,:,iprof)*2 * predictors%n2o(1,:,iprof)*n2or(:) 

    dt_ad(:)   = dt_ad(:)   + predictors_ad%n2o(3,:,iprof)*predictors%n2o(1,:,iprof)
    n2or_ad(:) = n2or_ad(:) + predictors_ad%n2o(3,:,iprof)*raytracing%pathsat(:,iprof)*dt(:)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(3,:,iprof)*n2or(:)*dt(:) 

    n2or_ad(:) = n2or_ad(:) +predictors_ad%n2o(2,:,iprof)*0.5*raytracing%pathsat(:,iprof)/ &
                 & predictors%n2o(2,:,iprof)  
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(2,:,iprof)*0.5 *n2or(:)/predictors%n2o(2,:,iprof) 

    n2or_ad(:) = n2or_ad(:) + predictors_ad%n2o(1,:,iprof) * raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad%n2o(1,:,iprof)*n2or(:) 

  endif


  !5.6 CO2
  !-------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
!    co2r_ad(:)    = 0._JPRB
!    co2w_ad(:)    = 0._JPRB
!    twr_ad(:)     = 0._JPRB
!    co2_ad(:)     = 0._JPRB

    tr_ad(:)   = tr_ad(:)+predictors_ad % co2(15,:,iprof)*2                        * &
                  & SQRT(predictors % co2(15,:,iprof))*twr(:) 
    twr_ad(:)   = twr_ad(:)+predictors_ad % co2(15,:,iprof)*2                      * &
                  & SQRT(predictors % co2(15,:,iprof))*tr(:) 

    twr_ad(:)   = twr_ad(:)+predictors_ad % co2(14,:,iprof)*3                      * &
                  & twr(:)**2*tr(:)**2*raytracing%pathsat(:,iprof)**0.5  
    tr_ad(:)   = tr_ad(:)+predictors_ad % co2(14,:,iprof)*2*tr(:)                  * &
                  & twr(:)**3*SQRT(raytracing%pathsat(:,iprof)) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(14,:,iprof)*tr(:)**2                         * &
                  & twr(:)**3 *0.5/SQRT(raytracing%pathsat(:,iprof)) 

    tr_ad(:)   = tr_ad(:)+predictors_ad % co2(13,:,iprof)*3                        * &
                  & tr(:)**2*raytracing%pathsat(:,iprof) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(13,:,iprof)*tr(:)**3 

    tr_ad(:)   = tr_ad(:)+predictors_ad % co2(12,:,iprof)*3*tr(:)**2   

    co2r_ad(:)  = co2r_ad(:)+predictors_ad % co2(11,:,iprof)*0.5                   * &
                  & raytracing%pathsat(:,iprof)/SQRT(predictors % co2(1,:,iprof)) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(11,:,iprof)*0.5*co2r(:)                      / &
                  & SQRT(predictors % co2(1,:,iprof)) 



    twr_ad(:)   = twr_ad(:)   + predictors_ad % co2(10,:,iprof)                    * &
                  & raytracing%pathsat(:,iprof)*SQRT(predictors % co2(5,:,iprof)) 
    tr_ad(:)   = tr_ad(:)   + predictors_ad % co2(10,:,iprof)*0.5                  * &
                  & predictors % co2(7,:,iprof)/SQRT(predictors % co2(5,:,iprof)) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(10,:,iprof)*twr(:)*tr(:)**0.5 


    twr_ad(:)   = twr_ad(:)   + predictors_ad % co2(9,:,iprof)*3*twr(:)**2

    co2w_ad(:)  = co2w_ad(:) + predictors_ad % co2(8,:,iprof)*2                    * &
                  & raytracing%pathsat(:,iprof)*SQRT(predictors % co2(8,:,iprof)) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(8,:,iprof)*2*co2w(:)*SQRT(predictors % co2(8,:,iprof)) 

    twr_ad(:)   = twr_ad(:)   + predictors_ad % co2(7,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(7,:,iprof)*twr(:) 

    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(6,:,iprof) 

    tr_ad(:)   = tr_ad(:)   + predictors_ad % co2(5,:,iprof) 

    tr_ad(:)   = tr_ad(:)   + predictors_ad % co2(4,:,iprof)*2* predictors % co2(3,:,iprof) 
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(4,:,iprof)*tr(:)**2 

    tr_ad(:)   = tr_ad(:)   + predictors_ad % co2(3,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                  & predictors_ad % co2(3,:,iprof)*tr(:) 

    tr_ad(:)   = tr_ad(:)   + predictors_ad % co2(2,:,iprof)*2*predictors % co2(5,:,iprof)

    co2r_ad(:) = co2r_ad(:) + predictors_ad % co2(1,:,iprof)*raytracing%pathsat(:,iprof)
    raytracing_ad%pathsat(:,iprof)     = raytracing_ad%pathsat(:,iprof)                  + &
                 & predictors_ad % co2(1,:,iprof)*co2r(:) 
  Endif

  !5.5 cloud
  !---------
  If ( prof(iprof) % clw_Data .And. coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:) / (4.3429_JPRB * gravity)

     prof_ad(iprof)%clw(1:prof(1) % nlevels-1) = prof_ad(iprof)%clw(1:prof(1) % nlevels-1) +&
            & 0.5_JPRB * predictors_ad % clw(2:prof(1) % nlevels,iprof) *&
            & deltac(2:prof(1) % nlevels) * geom(iprof)%seczen  

     predictors_ad % clw(2:prof(1) % nlevels,iprof) = 0.5_JPRB *  predictors_ad % clw(2:prof(1) % nlevels,iprof)

     prof_ad(iprof)%clw(:) = prof_ad(iprof)%clw(:)  + predictors_ad % clw(:,iprof) *&
            & deltac(:) * geom(iprof)%seczen  

  Endif

  !5.4 ozone
  !---------
  If ( coef % nozone > 0 ) Then


     o_ad(:)      = 0._JPRB
     or_ad(:)     = 0._JPRB
     wr_ad(:)     = 0._JPRB
     ow_ad(:)     = 0._JPRB
     dto_ad(:)    = 0._JPRB
     sec_or_ad(:) = 0._JPRB

     ! One can pack all ow_ad lines in one longer statement
     ! same for sec_or_ad and dto_ad

     raytracing_ad%pathsat(:,iprof)  = raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(15,:,iprof)*tro(:)**3
     tro_ad(:) = tro_ad(:)+predictors_ad % ozone(15,:,iprof)*3*tro(:)**2     * &
                          & raytracing%pathsat(:,iprof) 

     raytracing_ad%pathsat(:,iprof)  = raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(14,:,iprof)*&
                          &0.5*raytracing%pathsat(:,iprof)**(-0.5)    * &
                          & ow(:)**2*dto(:) 
     ow_ad(:) = ow_ad(:)+predictors_ad % ozone(14,:,iprof)*2*ow(:)          * &
                          & raytracing%pathsat(:,iprof)**0.5 *dto(:) 
     dto_ad(:)=dto_ad(:)+predictors_ad % ozone(14,:,iprof)*raytracing%pathsat(:,iprof)**0.5        * &
                          & ow(:)**2 

     ow_ad(:) = ow_ad(:)+predictors_ad % ozone(13,:,iprof)*1.75*raytracing%pathsat(:,iprof)         * &
                          & (raytracing%pathsat(:,iprof)    *ow(:))**0.75 
     raytracing_ad%pathsat(:,iprof)  = raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(13,:,iprof)*1.75*ow(:)         * &
                          & (raytracing%pathsat(:,iprof)    *ow(:))**0.75 

     raytracing_ad%pathsat(:,iprof)  = raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(12,:,iprof)*or(:)              / &
                          & ow(:) 
     or_ad(:)= or_ad(:)+predictors_ad % ozone(12,:,iprof)*raytracing%pathsat(:,iprof)              / &
                          & ow(:) 
     ow_ad(:) = ow_ad(:)-predictors_ad % ozone(12,:,iprof)*or(:)            * &
                          & raytracing%pathsat(:,iprof)/ow(:)**2 

     ow_ad(:) = ow_ad(:) +  predictors_ad % ozone(11,:,iprof)*2 * raytracing%pathsat(:,iprof)        * &
                         & predictors % ozone(10,:,iprof)  
     raytracing_ad%pathsat(:,iprof)  = raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(11,:,iprof)*2 *ow(:)           * &
                         & predictors % ozone(10,:,iprof)  

     ow_ad(:) = ow_ad(:) + predictors_ad % ozone(10,:,iprof)*raytracing%pathsat(:,iprof)

     raytracing_ad%pathsat(:,iprof) = raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(10,:,iprof)*ow(:)


     or_ad(:)= or_ad(:) + predictors_ad % ozone(9,:,iprof)*SQRT(raytracing%pathsat(:,iprof)        * &
                          & ow(:))*raytracing%pathsat(:,iprof) 
     ow_ad(:) = ow_ad(:) + predictors_ad % ozone(9,:,iprof)*predictors % ozone(1,:,iprof)*0.5      * &
                          & raytracing%pathsat(:,iprof)/SQRT(raytracing%pathsat(:,iprof)*ow(:)) 
     raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(9,:,iprof)*1.5*or(:)          * &
                          & SQRT(predictors % ozone(10,:,iprof)) 

     or_ad(:)=or_ad(:) + predictors_ad % ozone(8,:,iprof)*predictors % ozone(10,:,iprof)
     ow_ad(:)=ow_ad(:)+ predictors_ad % ozone(8,:,iprof)*raytracing%pathsat(:,iprof)  *or(:)
     raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(8,:,iprof)*or(:)*ow(:)


     or_ad(:)=or_ad(:) + predictors_ad % ozone(7,:,iprof)*1.5*predictors % ozone(2,:,iprof)      / &
                         & ow(:)  
     ow_ad(:) = ow_ad(:)  - predictors_ad % ozone(7,:,iprof)*predictors % ozone(7,:,iprof)          / &
                       & ow(:)  
     raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(7,:,iprof)*   &
                            & 0.5*or(:)**1.5      / &
                          & (raytracing%pathsat(:,iprof)**0.5*ow(:)) 

     or_ad(:)=or_ad(:) + predictors_ad % ozone(6,:,iprof)*2*predictors % ozone(1,:,iprof)        * &
                         & ow(:)  
     ow_ad(:) = ow_ad(:) + predictors_ad % ozone(6,:,iprof)*predictors % ozone(4,:,iprof)/raytracing%pathsat(:,iprof)
     raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % ozone(6,:,iprof)*or(:)**2*ow(:)

     sec_or_ad(:)=sec_or_ad(:)+predictors_ad % ozone(5,:,iprof)*0.5_JPRB* predictors % ozone(3,:,iprof) /&
                & ( predictors % ozone(1,:,iprof) *predictors % ozone(2,:,iprof)) 
     dto_ad(:)=dto_ad(:)+predictors_ad % ozone(5,:,iprof)*predictors % ozone(2,:,iprof)

     
      sec_or_ad(:)=sec_or_ad(:)+ predictors_ad % ozone(4,:,iprof)*2*predictors % ozone(1,:,iprof)

     sec_or_ad(:)=sec_or_ad(:)+predictors_ad % ozone(3,:,iprof)* predictors % ozone(3,:,iprof) / predictors % ozone(1,:,iprof)
     dto_ad(:)=dto_ad(:)+predictors_ad % ozone(3,:,iprof)*predictors % ozone(1,:,iprof)

    sec_or_ad(:)=sec_or_ad(:)+predictors_ad % ozone(2,:,iprof)*0.5_JPRB/ predictors % ozone(2,:,iprof)

    sec_or_ad(:)=sec_or_ad(:)+predictors_ad % ozone(1,:,iprof)



     or_ad(:)=or_ad(:)+sec_or_ad(:) *raytracing%pathsat(:,iprof)
     raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+sec_or_ad(:)*or(:)

  Endif

  !5.3 Water Vapour Continuum based on RTIASI
  !------------------------------------------
  If ( coef % nwvcont > 0 ) Then


    sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % wvcont(4,:,iprof) / tr_sq(:)
    tr_ad(:) = tr_ad(:) - 2 * predictors_ad % wvcont(4,:,iprof)* &
            & predictors % watervapour(7,:,iprof) / (tr_sq(:) * tr(:))  
    sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % wvcont(3,:,iprof) / tr(:)
    tr_ad(:) = tr_ad(:) - predictors_ad % wvcont(3,:,iprof) * &
            & predictors % watervapour(7,:,iprof) / tr_sq(:)  
    sec_wrwr_ad(:) = sec_wrwr_ad(:) + predictors_ad % wvcont(2,:,iprof) / tr_4(:)
    tr_ad(:) = tr_ad(:) - 4 * predictors_ad % wvcont(2,:,iprof) * &
            & predictors % wvcont(1,:,iprof) / tr_4(:)  
    sec_wrwr_ad(:) = sec_wrwr_ad(:) + predictors_ad % wvcont(1,:,iprof) / tr(:)
    tr_ad(:) = tr_ad(:) - predictors_ad % wvcont(1,:,iprof) * &
            & predictors % wvcont(1,:,iprof) / tr(:)  


  Endif

  !
  !5.2 water vapour based on RTIASI
  !--------------------------------

  sec_wr         = raytracing%pathsat(:,iprof) * wr(:)
  sec_wrwr       = sec_wr(:) * wr(:)

  wr_ad(:)  = wr_ad(:)+predictors_ad % watervapour(19,:,iprof)*2*predictors % watervapour(7,:,iprof) / &
                           & ww(:) 
  ww_ad(:)  = ww_ad(:)-predictors_ad % watervapour(19,:,iprof)*predictors % watervapour(1,:,iprof) / &
                           & (raytracing%pathsat(:,iprof)*ww(:)**2) 
  raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(19,:,iprof)*wr(:)**2 / &
                           & ww(:) 
  dt_ad(:)  = dt_ad(:)+predictors_ad % watervapour(18,:,iprof)*predictors % watervapour(7,:,iprof)**1.5
  wr_ad(:)  = wr_ad(:)+predictors_ad % watervapour(18,:,iprof)*1.5                     * &
                           & predictors % watervapour(5,:,iprof)*raytracing%pathsat(:,iprof)*dt(:) 
  raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(18,:,iprof) *1.5 * &
                           & predictors % watervapour(5,:,iprof)*wr(:)*dt(:) 
  wr_ad(:)  = wr_ad(:)+predictors_ad % watervapour(17,:,iprof)*1.5*predictors % watervapour(5,:,iprof)
  raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(17,:,iprof)*0.5 * &
                           & wr(:)**1.5/raytracing%pathsat(:,iprof)**0.5 
  ww_ad(:)  = ww_ad(:)+predictors_ad % watervapour(16,:,iprof)*1.25*raytracing%pathsat(:,iprof)        * &
                           & (predictors % watervapour(2,:,iprof))**0.25 
  raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(16,:,iprof)*1.25*ww(:) * &
                           & (predictors % watervapour(2,:,iprof))**0.25 
  wr_ad(:)  = wr_ad(:)+predictors_ad % watervapour(15,:,iprof)*1.5*raytracing%pathsat(:,iprof)         * &
                           & SQRT(predictors % watervapour(7,:,iprof)) 
  raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(15,:,iprof)*1.5*wr(:) * &
                           & SQRT(predictors % watervapour(7,:,iprof)) 
  ww_ad(:)  = ww_ad(:)+predictors_ad % watervapour(14,:,iprof)*1.5*raytracing%pathsat(:,iprof)         * &
                           & SQRT(predictors % watervapour(2,:,iprof)) 
  raytracing_ad%pathsat(:,iprof)    = raytracing_ad%pathsat(:,iprof)+&
                           &predictors_ad % watervapour(14,:,iprof)*1.5*ww(:) * &
                           & SQRT(predictors % watervapour(2,:,iprof)) 

  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(13,:,iprof)*  &
                 & 0.5/Sqrt(raytracing%pathsat(:,iprof))*(wr(:)**1.5_JPRB / wwr(:)) 
  wr_ad(:)=wr_ad(:)+predictors_ad % watervapour(13,:,iprof)*sqrt(raytracing%pathsat(:,iprof))*1.5*wr(:)**0.5/ wwr(:)
  wwr_ad(:)=wwr_ad(:)-predictors_ad % watervapour(13,:,iprof)*sqrt(raytracing%pathsat(:,iprof))*wr(:)**1.5_JPRB / wwr(:)**2

  sec_wrwr_ad(:)=sec_wrwr_ad(:)+predictors_ad % watervapour(12,:,iprof)/wwr(:)
  wwr_ad(:)=wwr_ad(:)-predictors_ad % watervapour(12,:,iprof)*sec_wrwr(:)/wwr(:)**2

  dt_ad(:) = dt_ad(:) + predictors_ad % watervapour(11,:,iprof) *&
      & predictors % watervapour(5,:,iprof)  
  sec_wr_ad(:) = sec_wr_ad(:) + 0.5_JPRB * predictors_ad % watervapour(11,:,iprof) *&
         & dt(:) / predictors % watervapour(5,:,iprof)  

  sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % watervapour(10,:,iprof) * dtabs(:) * dt(:)
  dt_ad(:) = dt_ad(:) + 2 * predictors_ad % watervapour(10,:,iprof) *&
                            & predictors % watervapour(7,:,iprof) * dtabs(:)  

  sec_wr_ad(:)=sec_wr_ad(:)+predictors_ad % watervapour(9,:,iprof)*4 * predictors % watervapour(8,:,iprof)

  sec_wr_ad(:) = sec_wr_ad(:) + 3 * predictors_ad % watervapour(8,:,iprof) *&
          & predictors % watervapour(1,:,iprof)  

  sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % watervapour(7,:,iprof)

  sec_wr_ad(:) = sec_wr_ad(:) + 0.25_JPRB * predictors_ad % watervapour(6,:,iprof) /&
         & predictors % watervapour(6,:,iprof)**3  

  sec_wr_ad(:) = sec_wr_ad(:) + 0.5_JPRB * predictors_ad % watervapour(5,:,iprof) /&
         & predictors % watervapour(5,:,iprof)  

  dt_ad(:) = dt_ad(:) + predictors_ad % watervapour(4,:,iprof) *&
      & predictors % watervapour(7,:,iprof)  

  sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % watervapour(4,:,iprof) * dt(:)

  ww_ad(:)=ww_ad(:)+predictors_ad % watervapour(3,:,iprof)*2 * predictors % watervapour(2,:,iprof) * raytracing%pathsat(:,iprof)
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+ predictors_ad % watervapour(3,:,iprof)&
                                 &*2 * predictors % watervapour(2,:,iprof) *ww(:)

  ww_ad(:)=ww_ad(:)+predictors_ad % watervapour(2,:,iprof)*raytracing%pathsat(:,iprof)
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(2,:,iprof)*ww(:)


  sec_wr_ad(:) = sec_wr_ad(:) + 2 * predictors_ad % watervapour(1,:,iprof) * &
          & predictors % watervapour(7,:,iprof)  


  sec_wr_ad(:)=sec_wr_ad(:)+sec_wrwr_ad(:)*wr(:)
  wr_ad(:)=wr_ad(:)+sec_wrwr_ad(:)*predictors%watervapour(7,:,iprof)


  wr_ad(:)=wr_ad(:)+ sec_wr_ad(:)*raytracing%pathsat(:,iprof)
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+sec_wr_ad(:)*wr(:)



  !5.1 mixed gases
  !---------------



  ! X10
  tr_ad(:)   = tr_ad(:)+predictors_ad % mixedgas(10,:,iprof)*0.5                     * &
               & raytracing % pathsat(:,iprof)**1.5/SQRT(tr(:)) 
  raytracing_ad % pathsat(:,iprof)     = raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(10,:,iprof)*1.5 * &
               & SQRT(predictors % mixedgas(3,:,iprof)) 
  ! X9
  tr_ad(:)   = tr_ad(:)+predictors_ad % mixedgas(9,:,iprof)*3*raytracing % pathsat(:,iprof)            * &
               & tr(:)**2 
   raytracing_ad % pathsat(:,iprof)     = raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(9,:,iprof)*tr(:)**3

  ! X8
  tuwr_ad(:)=tuwr_ad(:)+predictors_ad % mixedgas(8,:,iprof)*raytracing % pathsat(:,iprof)
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(8,:,iprof)*tuwr(:)
  ! X7
  tuw_ad(:)=tuw_ad(:)+predictors_ad % mixedgas(7,:,iprof)*raytracing % pathsat(:,iprof)
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(7,:,iprof)*tuw(:)
  ! X6
  tr_ad(:) = tr_ad(:)   + predictors_ad % mixedgas(6,:,iprof)*2*predictors % mixedgas(5,:,iprof)
  ! X5
  tr_ad(:) = tr_ad(:)     + predictors_ad % mixedgas(5,:,iprof) 
  ! X4
  tr_ad(:) = tr_ad(:)   + predictors_ad % mixedgas(4,:,iprof)*2*predictors % mixedgas(3,:,iprof) 
  raytracing_ad % pathsat(:,iprof)= raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(4,:,iprof)&
                                   & *predictors % mixedgas(5,:,iprof)**2
  ! X3
  tr_ad(:) = tr_ad(:)    + predictors_ad % mixedgas(3,:,iprof)*raytracing % pathsat(:,iprof)
  raytracing_ad % pathsat(:,iprof) = raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(3,:,iprof)*tr(:)
  ! X2
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(2,:,iprof)*2*&
                                   &raytracing % pathsat(:,iprof)
  ! X1
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(1,:,iprof)


  !-------------------------------------------------------------------
  !   calc adjoint of profile/reference sums
  !-------------------------------------------------------------------

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1 , -1
        sum1 = sum1 + ch4w_ad(level) / sum2_ch4w(level)
        ch4_ad( level ) = ch4_ad( level ) + sum1 * coef % dpp( level )
     End Do
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1, -1
       sum1 = sum1 + ch4wr_ad ( level ) / sum2_ch4wr(level)
       ch4_ad( level ) = ch4_ad( level ) + sum1 * coef % dpp( level ) * t( level )
       t_ad( level ) = t_ad( level ) + sum1 * coef % dpp( level ) * ch4( level )
     End Do
  Else
    ch4_ad(:) = 0._JPRB
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1 , -1
        sum1 = sum1 + cow_ad(level) / sum2_cow(level)
        co_ad( level ) = co_ad( level ) + sum1 * coef % dpp( level )
     End Do
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1, -1
       sum1 = sum1 + cowr_ad ( level ) / sum2_cowr(level)
       co_ad( level ) = co_ad( level ) + sum1 * coef % dpp( level ) * t( level )
       t_ad( level ) = t_ad( level ) + sum1 * coef % dpp( level ) * co( level )
     End Do
  Else
    co_ad(:) = 0._JPRB
  Endif


  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1 , -1
        sum1 = sum1 + n2ow_ad(level) / sum2_n2ow(level)
        n2o_ad( level ) = n2o_ad( level ) + sum1 * coef % dpp( level )
     End Do
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1, -1
       sum1 = sum1 + n2owr_ad ( level ) / sum2_n2owr(level)
       n2o_ad( level ) = n2o_ad( level ) + sum1 * coef % dpp( level ) * t( level )
       t_ad( level ) = t_ad( level ) + sum1 * coef % dpp( level ) * n2o( level )
     End Do
  Else
    n2o_ad(:) = 0._JPRB
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1 , -1
        sum1 = sum1 + co2w_ad(level) / sum2_co2w(level)
        co2_ad( level ) = co2_ad( level ) + sum1 * coef % dpp( level )
     End Do
  Else
    co2_ad(:) = 0._JPRB
  Endif
 !
  sum1 = 0._JPRB
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     Do level = prof(1) % nlevels, 1, -1
        sum1 = sum1 + ow_ad ( level ) / sum2_ow(level)
        o_ad( level ) = o_ad( level ) + sum1 * coef % dpp( level )
     End Do
  Else
     o_ad(:) = 0._JPRB
  Endif
 !
  sum1 = 0._JPRB
  Do level = prof(1) % nlevels, 1, -1
     sum1 = sum1 + wwr_ad ( level ) / sum2_wwr(level)
     w_ad( level ) = w_ad( level ) + sum1 * coef % dpp( level ) * t( level )
     t_ad( level ) = t_ad( level ) + sum1 * coef % dpp( level ) * w( level )
  End Do
 !
  sum1 = 0._JPRB
  Do level = prof(1) % nlevels, 1, -1
     sum1 = sum1 + ww_ad ( level ) / sum2_ww(level)
     w_ad( level ) = w_ad( level ) + sum1 * coef % dpp( level )
  End Do

  sum1 = 0._JPRB
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0.OR.                               &
       & prof(iprof) % n2o_Data .And. coef % nn2o > 0.OR.                               &
       & prof(iprof) % co_Data  .And. coef % nco  > 0.OR.                               &
       & prof(iprof) % ch4_Data .And. coef % nch4 > 0)then 
  Do level = prof(1) % nlevels, 1, -1 
    sum1=sum1+twr_ad ( level)/sum2_twr(level) 
    t_ad ( level )=t_ad ( level )+sum1*coef % dpp( level )
  Enddo
  else
    twr_ad(:) = 0._JPRB
  endif

  tuw_ad (2:prof(1) % nlevels)=tuw_ad (2:prof(1) % nlevels)+tuwr_ad(2:prof(1) % nlevels)

  t_ad( 1 )=t_ad( 1 )+tuwr_ad(1)*coef % dpp( 1 )/(coef % dpp( 1 ) * coef % tstar ( 1 ))

  sum1 = 0._JPRB
  Do level = prof(1) % nlevels, 1, -1
    sum1=sum1+tuw_ad ( level )/sum2_tuw(level)
    t_ad( level )=t_ad( level )+sum1
  End Do


  Do level = prof(1) % nlevels, 2, -1
     tw_ad( level-1 ) = tw_ad( level-1 ) + tw_ad( level )
     tr_ad( level-1 ) = tr_ad( level-1 ) + tw_ad( level ) *&
            & coef % dpp( level )  
  End Do
  !-------------------------------------------------------------------
  !   calc adjoint of profile deviations
  !-------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     ch4_ad(:) = ch4_ad(:) + ch4r_ad(:) / coef % ch4star(:)
  else
     ch4_ad(:) =0
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     co_ad(:) = co_ad(:) + cor_ad(:) / coef % costar(:)
  else
     co_ad(:) =0
  Endif

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     n2o_ad(:) = n2o_ad(:) + n2or_ad(:) / coef % n2ostar(:)
  else    
     n2o_ad(:) =0
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2_ad(:) = co2_ad(:) + co2r_ad(:) / coef % co2star(:)
  else
     co2_ad(:) =0
  Endif

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o_ad(:) = o_ad(:) + or_ad(:) / coef % ostar(:)
     t_ad(:) = t_ad(:)+ tro_ad(:)/coef % to3star(:)
  else
     o_ad(:) = 0
  Endif

  w_ad(:) = w_ad(:) + wr_ad(:) / coef % wstar(:)

  t_ad(:) = t_ad(:) + tr_ad(:) / coef % tstar(:)


  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     t_ad(:) = t_ad(:) + dto_ad(:)
  Endif

  t_ad(:) = t_ad(:) + dt_ad(:)

  !-------------------------------------------------------------------
  !   calc adjoint of profile layer means
  !-------------------------------------------------------------------

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     prof_ad(iprof) % ch4(1 : prof(1) % nlevels-1) = prof_ad(iprof) % ch4(1 : prof(1) % nlevels-1) +&
            & 0.5_JPRB *ch4_ad(2 : prof(1) % nlevels ) 
     prof_ad(iprof) % ch4(2 : prof(1) % nlevels)   = prof_ad(iprof) % ch4(2 : prof(1) % nlevels) +&
            & 0.5_JPRB *ch4_ad(2 : prof(1) % nlevels ) 
     prof_ad(iprof) % ch4(1) = prof_ad(iprof) % ch4(1) + ch4_ad(1)
  Endif

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     prof_ad(iprof) % n2o(1 : prof(1) % nlevels-1) = prof_ad(iprof) % n2o(1 : prof(1) % nlevels-1) +&
            & 0.5_JPRB *n2o_ad(2 : prof(1) % nlevels ) 
     prof_ad(iprof) % n2o(2 : prof(1) % nlevels)   = prof_ad(iprof) % n2o(2 : prof(1) % nlevels) +&
            & 0.5_JPRB *n2o_ad(2 : prof(1) % nlevels ) 
     prof_ad(iprof) % n2o(1) = prof_ad(iprof) % n2o(1) + n2o_ad(1)
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     prof_ad(iprof) % co(1 : prof(1) % nlevels-1) = prof_ad(iprof) % co(1 : prof(1) % nlevels-1) +&
            & 0.5_JPRB *co_ad(2 : prof(1) % nlevels ) 
     prof_ad(iprof) % co(2 : prof(1) % nlevels)   = prof_ad(iprof) % co(2 : prof(1) % nlevels) +&
            & 0.5_JPRB *co_ad(2 : prof(1) % nlevels ) 
     prof_ad(iprof) % co(1) = prof_ad(iprof) % co(1) + co_ad(1)
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     prof_ad(iprof) % co2(1 : prof(1) % nlevels-1) = prof_ad(iprof) % co2(1 : prof(1) % nlevels-1) +&
            & 0.5_JPRB *co2_ad(2 : prof(1) % nlevels )  
     prof_ad(iprof) % co2(2 : prof(1) % nlevels)   = prof_ad(iprof) % co2(2 : prof(1) % nlevels) +&
            & 0.5_JPRB *co2_ad(2 : prof(1) % nlevels )  
     prof_ad(iprof) % co2(1) = prof_ad(iprof) % co2(1) + co2_ad(1)
  Endif

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     prof_ad(iprof) % o3(1 : prof(1) % nlevels-1) = prof_ad(iprof) % o3(1 : prof(1) % nlevels-1) +&
            & 0.5_JPRB *o_ad(2 : prof(1) % nlevels )  
     prof_ad(iprof) % o3(2 : prof(1) % nlevels)   = prof_ad(iprof) % o3(2 : prof(1) % nlevels) +&
            & 0.5_JPRB *o_ad(2 : prof(1) % nlevels )  
     prof_ad(iprof) % o3(1) = prof_ad(iprof) % o3(1) + o_ad(1)
  Endif

  prof_ad(iprof) % q(1 : prof(1) % nlevels-1) = prof_ad(iprof) % q(1 : prof(1) % nlevels-1) +&
         & 0.5_JPRB *w_ad(2 : prof(1) % nlevels )  
  prof_ad(iprof) % q(2 : prof(1) % nlevels)   = prof_ad(iprof) % q(2 : prof(1) % nlevels) +&
         & 0.5_JPRB *w_ad(2 : prof(1) % nlevels )  
  prof_ad(iprof) % q(1) = prof_ad(iprof) % q(1) + w_ad(1)

  prof_ad(iprof) % t(1 : prof(1) % nlevels-1) = prof_ad(iprof) % t(1 : prof(1) % nlevels-1) +&
         & 0.5_JPRB *t_ad(2 : prof(1) % nlevels )  
  prof_ad(iprof) % t(2 : prof(1) % nlevels)   = prof_ad(iprof) % t(2 : prof(1) % nlevels) +&
         & 0.5_JPRB *t_ad(2 : prof(1) % nlevels )  
  prof_ad(iprof) % t(1) = prof_ad(iprof) % t(1) + t_ad(1)

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_AD',1_jpim,ZHOOK_HANDLE)



End Subroutine rttov_setpredictors_9_ad
