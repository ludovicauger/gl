!
Subroutine rttov_setpredictors_9_k( &
      & nchannels,     &! in
      & nprofiles,     &! in
      & nlevels,       &! in
      & angles,        &! in
      & lprofiles,     &! in
      & prof,        &! in
      & prof_k,      &! inout
      & coef,        &! in
      & predictors,  &! in
      & predictors_k,&
      & raytracing,  &
      & raytracing_k ) ! inout  

  ! Description
  ! RTTOV-8 Model
  ! K of rttov_setpredictors_88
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
  !  1.0   16/08/2006  Roger Saunders
  !           --       New routine based on rttov_setpredictors_k.F90.
  !           --       Variable trace gases CO2, N2O,CO and CH4
  !           --       introduced for IASI and AIRS.
  !           --       Altitude dependent local zenith angle also
  !           --       introduced.
  !  1.1   12/02/2007  Removed polarisation index (R Saunders)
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
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels                 ! Number of levels 
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices

  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(inout)  :: prof_k(nchannels)
  Type(geometry_Type),   Intent(in)     :: angles(nprofiles)
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_k
  Type(raytracing_type), Intent(in)     :: raytracing
  Type(raytracing_type), Intent(inout)  :: raytracing_k
  Type(rttov_coef),      Intent(in)     :: coef

!INTF

  !local variables:
  Integer(Kind=jpim) :: level
  Integer(Kind=jpim) :: i
  Integer(Kind=jpim) :: j
  ! user profile
  Real(Kind=Jprb) :: t(nlevels,nprofiles)
  Real(Kind=Jprb) :: w(nlevels,nprofiles)
  Real(Kind=Jprb) :: o(nlevels,nprofiles)
  Real(Kind=Jprb) :: co2(nlevels,nprofiles)
  Real(Kind=jprb) :: co(nlevels,nprofiles)
  Real(Kind=jprb) :: n2o(nlevels,nprofiles)
  Real(Kind=jprb) :: ch4(nlevels,nprofiles)

  ! reference profile
  Real(Kind=Jprb) :: tr(nlevels,nprofiles)
  Real(Kind=Jprb) :: tro(nlevels,nprofiles)
  Real(Kind=Jprb) :: wr(nlevels,nprofiles)
  Real(Kind=Jprb) :: or(nlevels,nprofiles)
  Real(Kind=jprb) :: co2r(nlevels,nprofiles)
  Real(Kind=jprb) :: n2or(nlevels,nprofiles)
  Real(Kind=jprb) :: cor(nlevels,nprofiles)
  Real(Kind=jprb) :: ch4r(nlevels,nprofiles)
  Real(Kind=Jprb) :: wwr(nlevels,nprofiles)

  ! user - reference
  Real(Kind=Jprb) :: dt(nlevels,nprofiles)
  Real(Kind=Jprb) :: dto(nlevels,nprofiles)
  Real(Kind=Jprb) :: dtabs(nlevels,nprofiles)

  ! pressure weighted
  Real(Kind=Jprb) :: tw( nlevels,nprofiles)
  Real(Kind=Jprb) :: twr( nlevels,nprofiles)
  Real(Kind=Jprb) :: tuw( nlevels,nprofiles)
  Real(Kind=Jprb) :: tuwr( nlevels,nprofiles)
  Real(Kind=jprb) :: ww( nlevels,nprofiles)
  Real(Kind=jprb) :: ow( nlevels,nprofiles)
  Real(Kind=jprb) :: co2w( nlevels,nprofiles)
  Real(Kind=jprb) :: n2ow( nlevels,nprofiles)
  Real(Kind=jprb) :: cow( nlevels,nprofiles)
  Real(Kind=jprb) :: ch4w( nlevels,nprofiles)
  Real(Kind=jprb) :: n2owr( nlevels,nprofiles)
  Real(Kind=jprb) :: cowr( nlevels,nprofiles)
  Real(Kind=jprb) :: ch4wr( nlevels,nprofiles)

  ! intermediate variables
  Real(Kind=Jprb) :: sum1,sum2
  Real(Kind=Jprb) :: deltac(nlevels)
  Real(Kind=Jprb) :: sum2_ww(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_wwr(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_ow(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_twr(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_tuw(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_co2w(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_ch4w(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_ch4wr(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_n2ow(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_n2owr(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_cow(nlevels,nprofiles)
  Real(Kind=Jprb) :: sum2_cowr(nlevels,nprofiles)
  Real(Kind=Jprb) :: tr_sq( nlevels,nprofiles)
  Real(Kind=Jprb) :: tr_sqrt( nlevels,nprofiles)
  Real(Kind=Jprb) :: tr_4( nlevels,nprofiles)
  Real(Kind=jprb) :: sec_wrwr(nlevels,nprofiles)
  Real(Kind=jprb) :: sec_wr(nlevels,nprofiles)

  ! K variables
  Real(Kind=Jprb) :: t_k( nlevels,nchannels)
  Real(Kind=Jprb) :: w_k( nlevels,nchannels)
  Real(Kind=Jprb) :: o_k( nlevels,nchannels)
  Real(Kind=Jprb) :: co2_k( nlevels,nchannels)
  Real(Kind=Jprb) :: n2o_k( nlevels,nchannels)
  Real(Kind=Jprb) :: co_k( nlevels,nchannels)
  Real(Kind=Jprb) :: ch4_k( nlevels,nchannels)

  Real(Kind=Jprb) :: tr_k( nlevels,nchannels)
  Real(Kind=Jprb) :: tro_k( nlevels,nchannels)
  Real(Kind=Jprb) :: wr_k( nlevels,nchannels)
  Real(Kind=Jprb) :: or_k( nlevels,nchannels)
  Real(Kind=Jprb) :: wwr_k( nlevels,nchannels)
  Real(Kind=Jprb) :: co2r_k( nlevels,nchannels)
  Real(Kind=Jprb) :: n2or_k( nlevels,nchannels)
  Real(Kind=Jprb) :: cor_k( nlevels,nchannels)
  Real(Kind=Jprb) :: ch4r_k( nlevels,nchannels)

  Real(Kind=Jprb) :: twr_k( nlevels,nchannels)
  Real(Kind=Jprb) :: tuw_k( nlevels,nchannels)
  Real(Kind=Jprb) :: tuwr_k( nlevels,nchannels)

  Real(Kind=Jprb) :: dt_k( nlevels,nchannels)
  Real(Kind=Jprb) :: dto_k( nlevels,nchannels)

  Real(Kind=Jprb) :: tw_k( nlevels,nchannels)
  Real(Kind=Jprb) :: ww_k( nlevels,nchannels)
  Real(Kind=Jprb) :: ow_k( nlevels,nchannels)
  Real(Kind=Jprb) :: co2w_k( nlevels,nchannels)
  Real(Kind=Jprb) :: n2ow_k( nlevels,nchannels)
  Real(Kind=Jprb) :: cow_k( nlevels,nchannels)
  Real(Kind=Jprb) :: ch4w_k( nlevels,nchannels)
  Real(Kind=Jprb) :: n2owr_k( nlevels,nchannels)
  Real(Kind=Jprb) :: cowr_k( nlevels,nchannels)
  Real(Kind=Jprb) :: ch4wr_k( nlevels,nchannels)


  Real(Kind=Jprb) :: sec_or_k(nlevels,nchannels)
  Real(Kind=Jprb) :: sec_wr_k(nlevels,nchannels)
  Real(Kind=Jprb) :: sec_wrwr_k(nlevels,nchannels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !-------------------------------------------------------------------------------
  ! Recompute Direct variables
  !-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_K',0_jpim,ZHOOK_HANDLE)
 Do j = 1, nprofiles
  !-------------------------------------------------------------------------------
  !1) Profile layer quantities
  !-------------------------------------------------------------------------------

!-Temperature--------------------------------------------------------------------
  t(1,j) = prof(j) % t(1)
  t(2 : prof(j) % nlevels,j ) = ( prof(j) % t(1 : prof(j) % nlevels-1) + &
           & prof(j) % t(2 : prof(j) % nlevels  ) ) / 2._JPRB  

!-H2O----------------------------------------------------------------------------
  w(1,j) = prof(j) % q(1)
  w(2 : prof(j) % nlevels,j ) = ( prof(j) % q(1 : prof(j) % nlevels-1) + &
           & prof(j) % q(2 : prof(j) % nlevels  ) ) / 2._JPRB  

!-O3-----------------------------------------------------------------------------
  If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
     o(1,j) = prof(j) % o3(1)
     o(2 : prof(j) % nlevels,j ) = ( prof(j) % o3(1 : prof(j) % nlevels-1) + &
              & prof(j) % o3(2 : prof(j) % nlevels  ) ) / 2._JPRB  
  Endif

!-CO2----------------------------------------------------------------------------
  If ( prof(j) % co2_Data .And. coef % nco2 > 0 ) Then
     co2(1,j) = prof(j) % co2(1)
     co2(2 : prof(j) % nlevels,j ) = ( prof(j) % co2(1 : prof(j) % nlevels-1) + &
              & prof(j) % co2(2 : prof(j) % nlevels  ) ) / 2._JPRB  
  Endif

!-N2O----------------------------------------------------------------------------
  If ( prof(j) % n2o_Data .And. coef % nn2o > 0 ) Then
     n2o(1,j) = prof(j) % n2o(1)
     n2o(2 : prof(j) % nlevels,j ) = ( prof(j) % n2o(1 : prof(j) % nlevels-1) + &
              & prof(j) % n2o(2 : prof(j) % nlevels  ) ) / 2._JPRB 
  Endif

!-CO-----------------------------------------------------------------------------
  If ( prof(j) % co_Data .And. coef % nco > 0 ) Then
     co(1,j) = prof(j) % co(1)
     co(2 : prof(j) % nlevels,j ) = ( prof(j) % co(1 : prof(j) % nlevels-1) + &
              & prof(j) % co(2 : prof(j) % nlevels  ) ) / 2._JPRB 
  Endif

!-CH4----------------------------------------------------------------------------
  If ( prof(j) % ch4_Data .And. coef % nch4 > 0 ) Then
     ch4(1,j) = prof(j) % ch4(1)
     ch4(2 : prof(j) % nlevels,j ) = ( prof(j) % ch4(1 : prof(j) % nlevels-1) + &
              & prof(j) % ch4(2 : prof(j) % nlevels  ) ) / 2._JPRB 
  Endif

  !------------------------------------------------------------------------------
  !2) calculate deviations from reference profile (layers)
  !------------------------------------------------------------------------------
  dt(:,j)  = t(:,j) - coef % tstar(:)
  dtabs(:,j) = Abs(dt(:,j))
  !------------------------------------------------------------------------------
  !3) calculate (profile / reference profile) ratios; tr wr or
  ! if no input O3 profile, set to reference value (or =1)
  !------------------------------------------------------------------------------
  tr(:,j) = t(:,j) / coef % tstar(:)
  tr_sq(:,j) = tr(:,j) * tr(:,j)
  tr_4(:,j) = tr_sq(:,j) * tr_sq(:,j)
  tr_sqrt(:,j) = Sqrt(tr(:,j))

  wr(:,j) = w(:,j) / coef % wstar(:)

  If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
    tro(:,j) = t(:,j) / coef % to3star(:)
    or(:,j) = o(:,j) / coef % ostar(:)
    dto(:,j)  = t(:,j) - coef % to3star(:)
  else
    or(:,j) = 1._JPRB
    tro(:,j) = 1._JPRB
    dto(:,j) = 1._JPRB
  endif

!-CO2----------------------------------------------------------------------------
  If ( prof(j) % co2_Data .And. coef % nco2 > 0 ) Then
    co2r(:,j) = co2(:,j) / coef % co2star(:)
  else 
    co2r(:,j) = 1._JPRB  
  endif

!-N2O----------------------------------------------------------------------------
  If ( prof(j) % n2o_Data .And. coef % nn2o > 0 ) Then
    n2or(:,j) = n2o(:,j) / coef % n2ostar(:)
  else
    n2or(:,j) = 1._JPRB
  endif

!-CO----------------------------------------------------------------------------
  If ( prof(j) % co_Data .And. coef % nco > 0 ) Then
    cor(:,j) = co(:,j) / coef % costar(:)
  else
    cor(:,j) = 1._JPRB
  endif

!-CH4---------------------------------------------------------------------------
  If ( prof(j) % ch4_Data .And. coef % nch4 > 0 ) Then
    ch4r(:,j) = ch4(:,j) / coef % ch4star(:)
  else
    ch4r(:,j) = 1._JPRB
  endif
  !-------------------------------------------------------------------
  ! 4. calculate profile / reference profile sums: tw wwr
  !--------------------------------------------------------------------
  tw(1,j) = 0.
  Do level = 2 , prof(j) % nlevels
     tw( level,j ) = tw( level-1,j ) + coef % dpp( level ) * tr(level-1,j)
  End Do

  sum1 = 0._JPRB
  sum2 = 0._JPRB
    Do level = 1, prof(j) % nlevels
        sum1 = sum1 +  t        ( level,j )
        sum2 = sum2 +  coef % tstar ( level )
        sum2_tuw(level,j ) =  sum2
        tuw ( level,j ) = sum1 / sum2 
    End Do

  tuwr(1,j)=coef % dpp( 1 ) *     t        ( 1,j )                       / &
          & (coef % dpp( 1 ) * coef % tstar ( 1 )) 

  tuwr(2:prof(j) % nlevels,j)=tuw (2:prof(j) % nlevels,j)


  If ( prof(j) % co2_Data .And. coef % nco2 > 0.OR.                    &
       & prof(j) % n2o_Data .And. coef % nn2o > 0.OR.                    &
       & prof(j) % co_Data  .And. coef % nco  > 0.OR.                    &
       & prof(j) % ch4_Data .And. coef % nch4 > 0)then 
    sum1 = 0._JPRB
    sum2 = 0._JPRB
      Do level = 1, prof(j) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t        ( level,j )
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level )
        sum2_twr ( level,j ) =  sum2
        twr ( level,j ) = sum1 / sum2
      End Do
  Else
    sum2_twr ( :,j ) = 0._JPRB
    twr ( :,j )      = 1._JPRB
  endif

  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(j) % nlevels
     sum1 = sum1 + coef % dpp( level ) * w( level,j )  *  t ( level,j )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar(level) * coef % tstar ( level )
     sum2_wwr ( level,j ) = sum2
     wwr(level,j) = sum1 / sum2
  End Do
  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(j) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level,j )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     sum2_ww( level,j ) = sum2
     ww(level,j )=sum1/sum2
  End Do

  If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      o       ( level,j )
        sum2 = sum2 + coef % dpp( level ) * coef % ostar ( level )
        sum2_ow( level,j ) = sum2
        ow ( level,j ) = sum1 / sum2
     End Do
  Else
    sum2_ow( :,j ) = 0._JPRB
    ow ( :,j )     = 1._JPRB
  Endif

  If ( prof(j) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2        ( level,j )
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
        sum2_co2w ( level,j ) = sum2
        co2w( level,j ) =sum1/sum2
     End Do
  Else
    sum2_co2w ( :,j ) = 0._JPRB
    co2w ( :,j )      = 1._JPRB
  Endif

!-N2O---------------------------------------------------------------------------
  If ( prof(j) % n2o_Data .And. coef % nn2o > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o      ( level,j )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        sum2_n2ow(level,j)=sum2
        n2ow ( level,j ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      n2o     ( level,j )  *  t ( level,j )
       sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level )
       sum2_n2owr(level,j)=sum2
       n2owr ( level,j ) = sum1 / sum2
     End Do
  Else
    sum2_n2ow ( :,j ) = 0._JPRB
    sum2_n2owr( :,j ) = 0._JPRB
    n2ow  ( :,j )     = 1._JPRB
    n2owr ( :,j )     = 1._JPRB
  Endif

!-CO---------------------------------------------------------------------------
  If ( prof(j) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co      ( level,j )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        sum2_cow(level,j)=sum2
        cow ( level,j ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      co     ( level,j )  *  t ( level,j )
       sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level )
       sum2_cowr(level,j)=sum2
       cowr ( level,j ) = sum1 / sum2
     End Do
  Else
    sum2_cow(:,j) = 0._JPRB
    sum2_cowr(:,j)= 0._JPRB
    cow  ( :,j )  = 1._JPRB
    cowr ( :,j )  = 1._JPRB
  Endif

!-CH4---------------------------------------------------------------------------
  If ( prof(j) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels 
        sum1 = sum1 + coef % dpp( level ) *     ch4      ( level,j ) 
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        sum2_ch4w(level,j)=sum2
        ch4w ( level,j ) = sum1 / sum2
     End Do 
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(j) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      ch4     ( level,j )  *  t ( level,j )
       sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level )
       sum2_ch4wr(level,j)=sum2
       ch4wr ( level,j ) = sum1 / sum2
     End Do
  Else
    sum2_ch4w(:,j) = 0._JPRB
    sum2_ch4wr(:,j)= 0._JPRB
    ch4wr ( :,j )  = 1._JPRB
    ch4w ( :,j )   = 1._JPRB
  Endif
  End Do  ! Loop on profiles

  !-------------------------------------------------------------------------
  ! K code
  !-------------------------------------------------------------------------
  w_k(:,:)       = 0._JPRB
  wr_k(:,:)      = 0._JPRB
  ww_k(:,:)      = 0._JPRB
  wwr_k(:,:)     = 0._JPRB
  sec_wr_k(:,:)  = 0._JPRB
  sec_wrwr_k(:,:)= 0._JPRB
  dt_k(:,:)      = 0._JPRB
  dto_k(:,:)     = 0._JPRB
  t_k(:,:)       = 0._JPRB
  tr_k(:,:)      = 0._JPRB
  tro_k(:,:)     = 0._JPRB
  tw_k(:,:)      = 0._JPRB
  twr_k(:,:)     = 0._JPRB
  o_k(:,:)       = 0._JPRB
  or_k(:,:)      = 0._JPRB
  ow_k(:,:)      = 0._JPRB
  sec_or_k(:,:)  = 0._JPRB
  tuw_k(:,:)     = 0._JPRB
  tuwr_k(:,:)    = 0._JPRB
  ch4_k(:,:)     = 0._JPRB
  ch4r_k(:,:)    = 0._JPRB
  ch4w_k(:,:)    = 0._JPRB
  ch4wr_k(:,:)   = 0._JPRB
  co_k(:,:)      = 0._JPRB
  cor_k(:,:)     = 0._JPRB
  cow_k(:,:)     = 0._JPRB
  cowr_k(:,:)    = 0._JPRB
  n2o_k(:,:)     = 0._JPRB
  n2or_k(:,:)    = 0._JPRB
  n2ow_k(:,:)    = 0._JPRB
  n2owr_k(:,:)   = 0._JPRB
  co2_k(:,:)     = 0._JPRB
  co2r_k(:,:)    = 0._JPRB
  co2w_k(:,:)    = 0._JPRB
  !-------------------------------------------------
  !5.9 ch4            transmittance based on RTIASI
  !-------------------------------------------------
  !
    If ( coef % nch4 > 0 ) Then
     Do i = 1, nchannels
        j = lprofiles( i )
        Do level = 1,prof_k(i) % nlevels
          ch4r_k(level,i) = ch4r_k(level,i)+predictors_k%ch4(11,level,i)*1.5*predictors%ch4(2,level,j)/ &
                 & ch4w(level,j)    
          ch4w_k(level,i) = ch4w_k(level,i) - predictors_k%ch4(11,level,i)*predictors%ch4(2,level,j)**3/ &
                 & (raytracing%pathsat(level,j)*ch4w(level,j)**2) 
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%ch4(11,level,i)*0.5*ch4r(level,j)**1.5     / &
                 & (raytracing%pathsat(level,j)**0.5*ch4w(level,j)) 
          ch4w_k(level,i) = ch4w_k(level,i)+raytracing%pathsat(level,j)*predictors_k%ch4(10,level,i)
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%ch4(10,level,i)*ch4w(level,j) 
          ch4w_k(level,i) = ch4w_k(level,i) + predictors_k%ch4(9,level,i)*predictors%ch4(10,level,j)* &
                 & 2*raytracing%pathsat(level,j) 
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%ch4(9,level,i)*2*predictors%ch4(10,level,j)*ch4w(level,j) 
          ch4wr_k(level,i)= ch4wr_k(level,i)+ predictors_k%ch4(8,level,i) 
          ch4wr_k(level,i)= ch4wr_k(level,i)+ predictors_k%ch4(7,level,i)*raytracing%pathsat(level,j)
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)  + &
                 & predictors_k%ch4(7,level,i)*ch4wr(level,j) 
          ch4r_k(level,i) = ch4r_k(level,i) + predictors_k%ch4(6,level,i)*raytracing%pathsat(level,j)* &
                 & 0.25 /predictors%ch4(6,level,j)**3 
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)  + &
                 & predictors_k%ch4(6,level,i)*ch4r(level,j) * 0.25  /predictors%ch4(6,level,j)**3  
          dt_k(level,i) = dt_k(level,i) + predictors_k%ch4(5,level,i)*ch4r(level,j)
          ch4r_k(level,i) = ch4r_k(level,i) + predictors_k%ch4(5,level,i)*dt(level,j)
          ch4r_k(level,i) = ch4r_k(level,i) + predictors_k%ch4(4,level,i)*predictors%ch4(1,level,j)* &
                 & raytracing%pathsat(level,j)*2 
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%ch4(4,level,i)*2 * predictors%ch4(1,level,j) *ch4r(level,j) 
          dt_k(level,i) = dt_k(level,i) + predictors_k%ch4(3,level,i)*predictors%ch4(1,level,j)
          ch4r_k(level,i) = ch4r_k(level,i)+ predictors_k%ch4(3,level,i)*raytracing%pathsat(level,j)*&
                 & dt(level,j) 
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%ch4(3,level,i)*ch4r(level,j)*dt(level,j) 
          ch4r_k(level,i) = ch4r_k(level,i)+predictors_k%ch4(2,level,i)*0.5* &
                 & raytracing%pathsat(level,j) / predictors%ch4(2,level,j)  
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)   + &
                 & predictors_k%ch4(2,level,i)*0.5*ch4r(level,j)/predictors%ch4(2,level,j) 
          ch4r_k(level,i) = ch4r_k(level,i) + predictors_k%ch4(1,level,i)*raytracing%pathsat(level,j)
          raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%ch4(1,level,i)*ch4r(level,j) 
        Enddo
      Enddo
  Endif

  !-------------------------------------------------
  !5.8 CO             transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( coef % nco > 0 ) Then
     Do i = 1, nchannels
        j = lprofiles( i )
        Do level = 1,prof_k(i) % nlevels
        cowr_k(level,i)= cowr_k(level,i)+predictors_k%co(13,level,i)*0.25*raytracing%pathsat(level,j)* &
                & (raytracing%pathsat(level,j)*cowr(level,j))**(-0.75) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)     + &
                & predictors_k%co(13,level,i)*0.25*cowr(level,j)             * &
                & (raytracing%pathsat(level,j)*cowr(level,j))**(-0.75) 
        cowr_k(level,i)= cowr_k(level,i)+predictors_k%co(12,level,i)*raytracing%pathsat(level,j)*0.4* &
                & (raytracing%pathsat(level,j)*cowr(level,j))**(-0.6) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)     + &
                & predictors_k%co(12,level,i)*cowr(level,j)*0.4              * &
                & (raytracing%pathsat(level,j)*cowr(level,j))**(-0.6) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(11,level,i)*2*predictors%co(1,level,j)/ &
                & cow(level,j)**0.25 
        cow_k(level,i) = cow_k(level,i)-predictors_k%co(11,level,i)*0.25*predictors%co(11,level,j)/&
                & cow(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)  + &
                & predictors_k%co(11,level,i)*cor(level,j)**2  /cow(level,j)**0.25 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(10,level,i)*2*predictors%co(1,level,j)/ &
                & cow(level,j)**0.5 
        cow_k(level,i) = cow_k(level,i) - predictors_k%co(10,level,i)* &
                & 0.5*predictors%co(10,level,j)/ cow(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+ &
                & predictors_k%co(10,level,i)*cor(level,j)**2 / SQRT(cow(level,j)) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(9,level,i)*1.5*predictors%co(2,level,j)/ &
                & cow(level,j)  
        cow_k(level,i) = cow_k(level,i) - predictors_k%co(9,level,i)*predictors%co(2,level,j)**3 / &
                & (raytracing%pathsat(level,j)*cow(level,j)**2) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                & predictors_k%co(9,level,i)*0.5*cor(level,j)**1.5       / &
                & (raytracing%pathsat(level,j)**0.5*cow(level,j)) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(8,level,i)*2*predictors%co(1,level,j)/ &
                & cow(level,j)  
        cow_k(level,i) = cow_k(level,i) - predictors_k%co(8,level,i)*predictors%co(8,level,j)/ &
                & cow(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                & predictors_k%co(8,level,i)*cor(level,j)**2/cow(level,j) 
        cor_k(level,i)=cor_k(level,i)+predictors_k % co(7,level,i)*dtabs(level,j)  * &
              & raytracing%pathsat(level,j)*dt(level,j) 
        dt_k(level,i)=dt_k(level,i)+predictors_k % co(7,level,i)*dtabs(level,j)*predictors%co(1,level,j)*2
        raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % co(7,level,i)* &
             & dtabs(level,j)*cor(level,j)*dt(level,j) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(6,level,i)*raytracing%pathsat(level,j)*0.25 / &
                & predictors%co(6,level,j)**3 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)    + &
                & predictors_k%co(6,level,i)* cor(level,j) *0.25 /predictors%co(6,level,j)**3 
        dt_k(level,i) = dt_k(level,i) + predictors_k%co(5,level,i)*predictors%co(2,level,j)
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(5,level,i)*0.5*dt(level,j)   * &
                & raytracing%pathsat(level,j)/predictors%co(2,level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)   + &
                & predictors_k%co(5,level,i)*0.5*dt(level,j)*cor(level,j)/predictors%co(2,level,j) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(4,level,i)*2*predictors%co(1,level,j) * &
                & raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)   + &
                & predictors_k%co(4,level,i) *2*predictors%co(1,level,j)*cor(level,j) 
        dt_k(level,i) = dt_k(level,i) + predictors_k%co(3,level,i)*predictors%co(1,level,j)
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(3,level,i)*dt(level,j)   * &
                & raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                & predictors_k%co(3,level,i)*cor(level,j)*dt(level,j) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(2,level,i)*0.5*raytracing%pathsat(level,j) / &
                & predictors%co(2,level,j)  
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)  + &
                & predictors_k%co(2,level,i)*0.5*cor(level,j) /predictors%co(2,level,j) 
        cor_k(level,i) = cor_k(level,i) + predictors_k%co(1,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                & predictors_k%co(1,level,i)*cor(level,j) 
        Enddo
      Enddo
  Endif

  !-------------------------------------------------
  !5.7 N2O            transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( coef % nn2o > 0 ) Then
    Do i = 1, nchannels
      j = lprofiles( i )
      Do level = 1,prof_k(i) % nlevels
        dt_k(level,i)   = dt_k(level,i)+predictors_k%n2o(13,level,i)*raytracing%pathsat(level,j)**2 * &
                 & n2owr(level,j) 
        n2owr_k(level,i)= n2owr_k(level,i)+predictors_k%n2o(13,level,i)*raytracing%pathsat(level,j)**2* &
                 & dt(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(13,level,i)*2*raytracing%pathsat(level,j)*n2owr(level,j)*dt(level,j) 
        n2owr_k(level,i)= n2owr_k(level,i)+predictors_k%n2o(12,level,i)*3 * &
                 & predictors%n2o(8,level,j)**2*raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)  + &
                 & predictors_k%n2o(12,level,i)*3*predictors%n2o(8,level,j)**2*n2owr(level,j) 
        n2owr_k(level,i)= n2owr_k(level,i)+predictors_k%n2o(11,level,i)*2 * &
                 & predictors%n2o(8,level,j)*raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)    + &
                 & predictors_k%n2o(11,level,i)*predictors%n2o(8,level,j)*2*n2owr(level,j) 
        n2or_k(level,i) = n2or_k(level,i) + predictors_k%n2o(10,level,i)*1.5*predictors%n2o(2,level,j)/ &
                 & n2ow(level,j) 
        n2ow_k(level,i) = n2ow_k(level,i) - predictors_k%n2o(10,level,i) * &
                 & predictors%n2o(2,level,j)**3/(raytracing%pathsat(level,j)*n2ow(level,j)**2) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(10,level,i)*0.5*n2or(level,j)**1.5 / &
                 & (raytracing%pathsat(level,j)**0.5*n2ow(level,j)) 
        n2owr_k(level,i)= n2owr_k(level,i)+ predictors_k%n2o(9,level,i) 
        n2owr_k(level,i)= n2owr_k(level,i)+ predictors_k%n2o(8,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(8,level,i)*n2owr(level,j) 
        n2ow_k(level,i) = n2ow_k(level,i) + predictors_k%n2o(7,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k%n2o(7,level,i)*n2ow(level,j)
        n2or_k(level,i) = n2or_k(level,i) + predictors_k%n2o(6,level,i) * &
                 & raytracing%pathsat(level,j)*0.25  / predictors%n2o(6,level,j)**3 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(6,level,i)*n2or(level,j) * 0.25/predictors%n2o(6,level,j)**3 
        dt_k(level,i) = dt_k(level,i) + predictors_k%n2o(5,level,i)*n2or(level,j)
        n2or_k(level,i) = n2or_k(level,i) + predictors_k%n2o(5,level,i)*dt(level,j)
        n2or_k(level,i) = n2or_k(level,i) + predictors_k%n2o(4,level,i)*2*predictors%n2o(1,level,j)* &
                 & raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(4,level,i)*2 * predictors%n2o(1,level,j)*n2or(level,j) 
        dt_k(level,i) = dt_k(level,i) + predictors_k%n2o(3,level,i)*predictors%n2o(1,level,j)
        n2or_k(level,i) = n2or_k(level,i) + predictors_k%n2o(3,level,i)*raytracing%pathsat(level,j)*dt(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(3,level,i)*n2or(level,j)*dt(level,j) 
        n2or_k(level,i) = n2or_k(level,i) +predictors_k%n2o(2,level,i)*0.5*raytracing%pathsat(level,j)/ &
                 & predictors%n2o(2,level,j)  
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(2,level,i)*0.5 *n2or(level,j)/predictors%n2o(2,level,j) 
        n2or_k(level,i) = n2or_k(level,i) + predictors_k%n2o(1,level,i) * raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k%n2o(1,level,i)*n2or(level,j) 
        Enddo
      Enddo
  Endif
  !-----------------------------------------------------------------------------------------------
  !5.6 CO2 transmittance
  !-----------------------------------------------------------------------------------------------
  If ( coef % nco2 > 0 ) Then
    Do i = 1, nchannels
      j = lprofiles( i )
      Do level = 1,prof_k(i) % nlevels
        tr_k(level,i) = tr_k(level,i)+predictors_k % co2(15,level,i)*2 * &
                  & SQRT(predictors % co2(15,level,j))*twr(level,j) 
        twr_k(level,i) = twr_k(level,i)+predictors_k % co2(15,level,i)*2 * &
                  & SQRT(predictors % co2(15,level,j))*tr(level,j) 
        twr_k(level,i) = twr_k(level,i)+predictors_k % co2(14,level,i)*3 * &
                  & twr(level,j)**2*tr(level,j)**2*raytracing%pathsat(level,j)**0.5  
        tr_k(level,i) = tr_k(level,i)+predictors_k % co2(14,level,i)*2*tr(level,j) * &
                  & twr(level,j)**3*SQRT(raytracing%pathsat(level,j)) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(14,level,i)*tr(level,j)**2 * &
                  & twr(level,j)**3 *0.5/SQRT(raytracing%pathsat(level,j)) 
        tr_k(level,i) = tr_k(level,i)+predictors_k % co2(13,level,i)*3 * &
                  & tr(level,j)**2*raytracing%pathsat(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(13,level,i)*tr(level,j)**3 
        tr_k(level,i) = tr_k(level,i)+predictors_k % co2(12,level,i)*3*tr(level,j)**2   
        co2r_k(level,i) = co2r_k(level,i)+predictors_k % co2(11,level,i)*0.5 * &
                  & raytracing%pathsat(level,j)/SQRT(predictors % co2(1,level,j)) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(11,level,i)*0.5*co2r(level,j) / &
                  & SQRT(predictors % co2(1,level,j)) 
        twr_k(level,i) = twr_k(level,i) + predictors_k % co2(10,level,i) * &
                  & raytracing%pathsat(level,j)*SQRT(predictors % co2(5,level,j)) 
        tr_k(level,i) = tr_k(level,i) + predictors_k % co2(10,level,i)*0.5 * &
                  & predictors % co2(7,level,j)/SQRT(predictors % co2(5,level,j)) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(10,level,i)*twr(level,j)*tr(level,j)**0.5 
        twr_k(level,i) = twr_k(level,i) + predictors_k % co2(9,level,i)*3*twr(level,j)**2
        co2w_k(level,i) = co2w_k(level,i) + predictors_k % co2(8,level,i)*2   * &
                  & raytracing%pathsat(level,j)*SQRT(predictors % co2(8,level,j)) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(8,level,i)*2*co2w(level,j)*SQRT(predictors%co2(8,level,j)) 
        twr_k(level,i)= twr_k(level,i) + predictors_k % co2(7,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(7,level,i)*twr(level,j) 
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(6,level,i) 
        tr_k(level,i) = tr_k(level,i) + predictors_k % co2(5,level,i) 
        tr_k(level,i) = tr_k(level,i) + predictors_k % co2(4,level,i)*2* predictors%co2(3,level,j) 
        raytracing_k%pathsat(level,i)     = raytracing_k%pathsat(level,i) + &
                  & predictors_k % co2(4,level,i)*tr(level,j)**2 
        tr_k(level,i) = tr_k(level,i) + predictors_k % co2(3,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)                  + &
                  & predictors_k % co2(3,level,i)*tr(level,j) 
        tr_k(level,i) = tr_k(level,i) + predictors_k % co2(2,level,i)*2*predictors%co2(5,level,j)
        co2r_k(level,i) = co2r_k(level,i) + predictors_k % co2(1,level,i)*raytracing%pathsat(level,j)
        raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i) + &
                 & predictors_k % co2(1,level,i)*co2r(level,j) 
        Enddo
      Enddo
  Endif

  !-------------------------------------------------------------------------------------
  !5.5 cloud
  !-------------------------------------------------------------------------------------
  If ( coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:) / (4.3429_JPRB * gravity)
     Do i = 1, nchannels
        j = lprofiles( i )
        If ( prof(j) % clw_Data ) Then
           prof_k(i)%clw(1:prof_k(i) % nlevels-1) = prof_k(i)%clw(1:prof_k(i) % nlevels-1) +&
                 & 0.5_JPRB * predictors_k % clw(2:prof_k(i) % nlevels,i) * &
                 & deltac(2:prof_k(i) % nlevels) * angles(j)%seczen 
           predictors_k % clw(2:prof_k(i) % nlevels,i) = 0.5_JPRB*predictors_k % clw(2:prof_k(i)% nlevels,i)
           prof_k(i)%clw(:) = prof_k(i)%clw(:)  + predictors_k % clw(:,i) *&
                 & deltac(:) * angles(j)%seczen 
        Endif
     End Do
  End If
  !------------------------------------------------------------------------------------
  !5.4 ozone
  !------------------------------------------------------------------------------------
  If ( coef % nozone > 0 ) Then
    Do i = 1, nchannels
      j = lprofiles( i )
      Do level = 1,prof_k(i) % nlevels

     ! One can pack all ow_k lines in one longer statement
     ! same for sec_or_k and dto_k

      raytracing_k%pathsat(level,i)  = raytracing_k%pathsat(level,i)+predictors_k%ozone(15,level,i)*tro(level,j)**3
      tro_k(level,i) = tro_k(level,i)+predictors_k % ozone(15,level,i)*3*tro(level,j)**2     * &
                          & raytracing%pathsat(level,j) 
      raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k % ozone(14,level,i)*&
                          & 0.5*raytracing%pathsat(level,j)**(-0.5)* ow(level,j)**2*dto(level,j) 
      ow_k(level,i) = ow_k(level,i)+predictors_k % ozone(14,level,i)*2*ow(level,j)   * &
                          & raytracing%pathsat(level,j)**0.5 *dto(level,j) 
      dto_k(level,i)=dto_k(level,i)+predictors_k % ozone(14,level,i)*raytracing%pathsat(level,j)**0.5 * &
                          & ow(level,j)**2 
      ow_k(level,i) = ow_k(level,i)+predictors_k % ozone(13,level,i)*1.75*raytracing%pathsat(level,j) * &
                          & (raytracing%pathsat(level,j) *ow(level,j))**0.75 
      raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k%ozone(13,level,i)*1.75*ow(level,j)* &
                          & (raytracing%pathsat(level,j)*ow(level,j))**0.75 
      raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k%ozone(12,level,i)*or(level,j)/ &
                          & ow(level,j) 
      or_k(level,i)= or_k(level,i)+predictors_k%ozone(12,level,i)*raytracing%pathsat(level,j) / &
                          & ow(level,j) 
      ow_k(level,i) = ow_k(level,i)-predictors_k % ozone(12,level,i)*or(level,j) * &
                          & raytracing%pathsat(level,j)/ow(level,j)**2 
      ow_k(level,i) = ow_k(level,i) +  predictors_k % ozone(11,level,i)*2 * raytracing%pathsat(level,j)* &
                         & predictors % ozone(10,level,j)  
      raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k%ozone(11,level,i)*2 *ow(level,j)* &
                         & predictors % ozone(10,level,j)  
      ow_k(level,i) = ow_k(level,i) + predictors_k % ozone(10,level,i)*raytracing%pathsat(level,j)
      raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k % ozone(10,level,i)*ow(level,j)
      or_k(level,i)= or_k(level,i) + predictors_k % ozone(9,level,i)*SQRT(raytracing%pathsat(level,j) * &
                          & ow(level,j))*raytracing%pathsat(level,j) 
      ow_k(level,i) = ow_k(level,i) + predictors_k % ozone(9,level,i)*predictors% ozone(1,level,j)*0.5 * &
                          & raytracing%pathsat(level,j)/SQRT(raytracing%pathsat(level,j)*ow(level,j)) 
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(9,level,i)*1.5*or(level,j) * &
                          & SQRT(predictors% ozone(10,level,j)) 
      or_k(level,i)=or_k(level,i) + predictors_k % ozone(8,level,i)*predictors % ozone(10,level,j)
      ow_k(level,i)=ow_k(level,i)+ predictors_k % ozone(8,level,i)*raytracing%pathsat(level,j) *or(level,j)
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k% ozone(8,level,i)* &
                          & or(level,j)*ow(level,j) 
      or_k(level,i)=or_k(level,i) + predictors_k % ozone(7,level,i)*1.5*predictors% ozone(2,level,j) / &
                         & ow(level,j)  
      ow_k(level,i) = ow_k(level,i)  - predictors_k % ozone(7,level,i)*predictors% ozone(7,level,j)  / &
                       & ow(level,j)  
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(7,level,i)*   &
                            & 0.5*or(level,j)**1.5 / (raytracing%pathsat(level,j)**0.5*ow(level,j)) 
      or_k(level,i)=or_k(level,i) + predictors_k % ozone(6,level,i)*2*predictors % ozone(1,level,j) * &
                         & ow(level,j)  
      ow_k(level,i) = ow_k(level,i) + predictors_k % ozone(6,level,i)*predictors%ozone(4,level,j)/ &
                         & raytracing%pathsat(level,j) 
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % ozone(6,level,i)* &
                         & or(level,j)**2*ow(level,j) 
      sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(5,level,i)*0.5_JPRB* predictors% ozone(3,level,j)/&
                         & ( predictors % ozone(1,level,j) *predictors % ozone(2,level,j)) 
      dto_k(level,i)=dto_k(level,i)+predictors_k % ozone(5,level,i)*predictors % ozone(2,level,j)
      sec_or_k(level,i)=sec_or_k(level,i)+ predictors_k % ozone(4,level,i)*2*predictors % ozone(1,level,j)
      sec_or_k(level,i)=sec_or_k(level,i)+predictors_k %ozone(3,level,i)* predictors% ozone(3,level,j) /&
                          & predictors % ozone(1,level,j) 
      dto_k(level,i)=dto_k(level,i)+predictors_k % ozone(3,level,i)*predictors% ozone(1,level,j)
      sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(2,level,i)*0.5_JPRB/ predictors% ozone(2,level,j)
      sec_or_k(level,i)=sec_or_k(level,i)+predictors_k % ozone(1,level,i)
      or_k(level,i)=or_k(level,i)+sec_or_k(level,i) *raytracing%pathsat(level,j)
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+sec_or_k(level,i)*or(level,j)
      Enddo
    Enddo
  Endif
  !--------------------------------------------
  !5.3 Water Vapour Continuum based on RTIASI
  !--------------------------------------------
  If ( coef % nwvcont > 0 ) Then
    Do i = 1, nchannels
      j = lprofiles( i )
      Do level = 1,prof_k(i) % nlevels
       sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % wvcont(4,level,i) / tr_sq(level,j)
       tr_k(level,i) = tr_k(level,i) - 2 * predictors_k % wvcont(4,level,i)* &
            & predictors % watervapour(7,level,j) / (tr_sq(level,j) * tr(level,j))  
       sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % wvcont(3,level,i) / tr(level,j)
       tr_k(level,i) = tr_k(level,i) - predictors_k % wvcont(3,level,i) * &
            & predictors % watervapour(7,level,j) / tr_sq(level,j)  
       sec_wrwr_k(level,i) = sec_wrwr_k(level,i) + predictors_k % wvcont(2,level,i) / tr_4(level,j)
       tr_k(level,i) = tr_k(level,i) - 4 * predictors_k % wvcont(2,level,i) * &
            & predictors % wvcont(1,level,j) / tr_4(level,j)  
       sec_wrwr_k(level,i) = sec_wrwr_k(level,i) + predictors_k % wvcont(1,level,i) / tr(level,j)
       tr_k(level,i) = tr_k(level,i) - predictors_k % wvcont(1,level,i) * &
            & predictors % wvcont(1,level,j) / tr(level,j)  
      Enddo
    Enddo
  Endif
  !---------------------------------
  !5.2 water vapour based on RTIASI
  !---------------------------------
  Do i = 1, nchannels
    j = lprofiles( i )
    Do level = 1,prof_k(i) % nlevels
     sec_wr(level,j)   = raytracing%pathsat(level,j) * wr(level,j)
     sec_wrwr(level,j) = sec_wr(level,j) * wr(level,j)
     wr_k(level,i) = wr_k(level,i)+predictors_k % watervapour(19,level,i)*2*predictors%watervapour(7,level,j)/ &
                           & ww(level,j) 
     ww_k(level,i) = ww_k(level,i)-predictors_k % watervapour(19,level,i)*predictors% watervapour(1,level,j) / &
                           & (raytracing%pathsat(level,j)*ww(level,j)**2) 
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k%watervapour(19,level,i)* &
                            & wr(level,j)**2 / ww(level,j) 
     dt_k(level,i) = dt_k(level,i)+predictors_k % watervapour(18,level,i)*predictors% watervapour(7,level,j)**1.5
     wr_k(level,i) = wr_k(level,i)+predictors_k % watervapour(18,level,i)*1.5 * &
                           & predictors % watervapour(5,level,j)*raytracing%pathsat(level,j)*dt(level,j) 
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k % watervapour(18,level,i)*1.5* &
                           & predictors % watervapour(5,level,j)*wr(level,j)*dt(level,j) 
     wr_k(level,i) = wr_k(level,i)+predictors_k % watervapour(17,level,i)*1.5*predictors % watervapour(5,level,j)
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k % watervapour(17,level,i)*0.5* &
                           & wr(level,j)**1.5/raytracing%pathsat(level,j)**0.5 
     ww_k(level,i) = ww_k(level,i)+predictors_k % watervapour(16,level,i)*1.25*raytracing%pathsat(level,j) * &
                           & (predictors % watervapour(2,level,j))**0.25 
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k %watervapour(16,level,i)* &
                           & 1.25*ww(level,j)* (predictors % watervapour(2,level,j))**0.25 
     wr_k(level,i) = wr_k(level,i)+predictors_k % watervapour(15,level,i)*1.5*raytracing%pathsat(level,j)* &
                           & SQRT(predictors % watervapour(7,level,j)) 
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k %  watervapour(15,level,i)* &
                           & 1.5*wr(level,j) * SQRT(predictors % watervapour(7,level,j)) 
     ww_k(level,i)  = ww_k(level,i)+predictors_k % watervapour(14,level,i)*1.5*raytracing%pathsat(level,j) * &
                           & SQRT(predictors % watervapour(2,level,j)) 
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k % watervapour(14,level,i)* &
                           & 1.5*ww(level,j)* SQRT(predictors % watervapour(2,level,j)) 
     raytracing_k%pathsat(level,i) = raytracing_k%pathsat(level,i)+predictors_k % watervapour(13,level,i)*  &
                           & 0.5/Sqrt(raytracing%pathsat(level,j))*(wr(level,j)**1.5_JPRB / wwr(level,j)) 
     wr_k(level,i)=wr_k(level,i)+predictors_k % watervapour(13,level,i)*sqrt(raytracing%pathsat(level,j))* &
                           & 1.5*wr(level,j)**0.5/ wwr(level,j) 
     wwr_k(level,i)=wwr_k(level,i)-predictors_k % watervapour(13,level,i)*sqrt(raytracing%pathsat(level,j))*&
                           & wr(level,j)**1.5_JPRB / wwr(level,j)**2 
     sec_wrwr_k(level,i)=sec_wrwr_k(level,i)+predictors_k % watervapour(12,level,i)/wwr(level,j)
     wwr_k(level,i)=wwr_k(level,i)-predictors_k % watervapour(12,level,i)*sec_wrwr(level,j)/wwr(level,j)**2
     dt_k(level,i) = dt_k(level,i) + predictors_k % watervapour(11,level,i) *&
                           & predictors % watervapour(5,level,j)  
     sec_wr_k(level,i) = sec_wr_k(level,i) + 0.5_JPRB * predictors_k % watervapour(11,level,i) *&
                           & dt(level,j) / predictors % watervapour(5,level,j)  
     sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % watervapour(10,level,i)*dtabs(level,j)*dt(level,j)
     dt_k(level,i) = dt_k(level,i) + 2 * predictors_k % watervapour(10,level,i) *&
                           & predictors % watervapour(7,level,j) * dtabs(level,j)  
     sec_wr_k(level,i)=sec_wr_k(level,i)+predictors_k % watervapour(9,level,i)*4*predictors%watervapour(8,level,j)
     sec_wr_k(level,i) = sec_wr_k(level,i) + 3 * predictors_k % watervapour(8,level,i) *&
                           & predictors % watervapour(1,level,j)  
     sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % watervapour(7,level,i)
     sec_wr_k(level,i) = sec_wr_k(level,i) + 0.25_JPRB * predictors_k % watervapour(6,level,i) /&
                           & predictors % watervapour(6,level,j)**3  
     sec_wr_k(level,i) = sec_wr_k(level,i) + 0.5_JPRB * predictors_k % watervapour(5,level,i) /&
                           & predictors % watervapour(5,level,j)  
     dt_k(level,i) = dt_k(level,i) + predictors_k % watervapour(4,level,i) *&
                           & predictors % watervapour(7,level,j)  
     sec_wr_k(level,i) = sec_wr_k(level,i) + predictors_k % watervapour(4,level,i) * dt(level,j)
     ww_k(level,i)=ww_k(level,i)+predictors_k % watervapour(3,level,i)*2 * predictors % watervapour(2,level,j) *&
                           & raytracing%pathsat(level,j) 
     raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % watervapour(3,level,i)*2 *&
                           & predictors % watervapour(2,level,j) *ww(level,j) 
     ww_k(level,i)=ww_k(level,i)+predictors_k % watervapour(2,level,i)*raytracing%pathsat(level,j)
     raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % watervapour(2,level,i)*ww(level,j)
     sec_wr_k(level,i) = sec_wr_k(level,i) + 2 * predictors_k % watervapour(1,level,i) * &
                           & predictors % watervapour(7,level,j)  
     sec_wr_k(level,i)=sec_wr_k(level,i)+sec_wrwr_k(level,i)*wr(level,j)
     wr_k(level,i)=wr_k(level,i)+sec_wrwr_k(level,i)*predictors%watervapour(7,level,j)
     wr_k(level,i)=wr_k(level,i)+ sec_wr_k(level,i)*raytracing%pathsat(level,j)
     raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+sec_wr_k(level,i)*wr(level,j)
     Enddo
   Enddo
  !-----------------------------------------------------------------------------------------------------
  !5.1 mixed gases
  !-----------------------------------------------------------------------------------------------------
  Do i = 1, nchannels
    j = lprofiles( i )
    Do level = 1,prof_k(i) % nlevels
  ! X10
      tr_k(level,i) = tr_k(level,i)+predictors_k % mixedgas(10,level,i)*0.5  * &
               & raytracing % pathsat(level,j)**1.5/SQRT(tr(level,j)) 
      raytracing_k % pathsat(level,i) = raytracing_k % pathsat(level,i)+predictors_k % mixedgas(10,level,i)*1.5 * &
               & SQRT(predictors % mixedgas(3,level,j)) 
  ! X9
      tr_k(level,i) = tr_k(level,i)+predictors_k % mixedgas(9,level,i)*3*raytracing % pathsat(level,j) * &
               & tr(level,j)**2 
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k % mixedgas(9,level,i)*tr(level,j)**3
  ! X8
      tuwr_k(level,i)=tuwr_k(level,i)+predictors_k % mixedgas(8,level,i)*raytracing % pathsat(level,j)
      raytracing_k%pathsat(level,i)=raytracing_k%pathsat(level,i)+predictors_k%mixedgas(8,level,i)*tuwr(level,j)
  ! X7
      tuw_k(level,i)=tuw_k(level,i)+predictors_k % mixedgas(7,level,i)*raytracing % pathsat(level,j)
      raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(7,level,i)*tuw(level,j)
  ! X6
      tr_k(level,i) = tr_k(level,i) + predictors_k % mixedgas(6,level,i)*2*predictors % mixedgas(5,level,j)
  ! X5
      tr_k(level,i) = tr_k(level,i) + predictors_k % mixedgas(5,level,i) 
  ! X4
      tr_k(level,i) = tr_k(level,i) + predictors_k % mixedgas(4,level,i)*2*predictors % mixedgas(3,level,j) 
      raytracing_k % pathsat(level,i)= raytracing_k % pathsat(level,i)+predictors_k % mixedgas(4,level,i)* &
               & predictors % mixedgas(5,level,j)**2 
  ! X3
      tr_k(level,i) = tr_k(level,i) + predictors_k % mixedgas(3,level,i)*raytracing % pathsat(level,j)
      raytracing_k % pathsat(level,i) = raytracing_k % pathsat(level,i)+predictors_k % mixedgas(3,level,i)*tr(level,j)
  ! X2 
      raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(2,level,i)*2* &
               & raytracing % pathsat(level,j) 
  ! X1
      raytracing_k % pathsat(level,i)=raytracing_k % pathsat(level,i)+predictors_k % mixedgas(1,level,i)
     Enddo
   Enddo
  !-------------------------------------------------------------------
  !   calc adjoint of profile/reference sums
  !-------------------------------------------------------------------
  Do i = 1, nchannels
    j = lprofiles( i )
    If ( prof(j) % ch4_Data .And. coef % nch4 > 0 ) Then
      sum1 = 0._JPRB
      Do level = prof_k(i) % nlevels, 1 , -1
        sum1 = sum1 + ch4w_k(level,i) / sum2_ch4w(level,j)
        ch4_k( level,i ) = ch4_k( level,i ) + sum1 * coef % dpp( level )
      End Do
      sum1 = 0._JPRB
      Do level = prof_k(i) % nlevels, 1, -1
        sum1 = sum1 + ch4wr_k ( level,i ) / sum2_ch4wr(level,j)
        ch4_k( level,i ) = ch4_k( level,i ) + sum1 * coef % dpp( level ) * t( level,j )
        t_k( level,i ) = t_k( level,i ) + sum1 * coef % dpp( level ) * ch4( level,j )
      End Do
    Else
      ch4_k(:,i) = 0._JPRB
    Endif

    If ( prof(j) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1 , -1
        sum1 = sum1 + cow_k(level,i) / sum2_cow(level,j)
        co_k( level,i ) = co_k( level,i ) + sum1 * coef % dpp( level )
     End Do
     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1, -1
       sum1 = sum1 + cowr_k ( level,i ) / sum2_cowr(level,j)
       co_k( level,i ) = co_k( level,i ) + sum1 * coef % dpp( level ) * t( level,j )
       t_k( level,i ) = t_k( level,i ) + sum1 * coef % dpp( level ) * co( level,j )
     End Do
     Else
       co_k(:,i) = 0._JPRB
     Endif

     If ( prof(j) % n2o_Data .And. coef % nn2o > 0 ) Then
       sum1 = 0._JPRB
       Do level = prof_k(i) % nlevels, 1 , -1
        sum1 = sum1 + n2ow_k(level,i) / sum2_n2ow(level,j)
        n2o_k( level,i ) = n2o_k( level,i ) + sum1 * coef % dpp( level )
       End Do
       sum1 = 0._JPRB
       Do level = prof_k(i) % nlevels, 1, -1
         sum1 = sum1 + n2owr_k ( level,i ) / sum2_n2owr(level,j)
         n2o_k( level,i ) = n2o_k( level,i ) + sum1 * coef % dpp( level ) * t( level,j )
         t_k( level,i ) = t_k( level,i ) + sum1 * coef % dpp( level ) * n2o( level,j )
       End Do
     Else
       n2o_k(:,i) = 0._JPRB
     Endif

     If ( prof(j) % co2_Data .And. coef % nco2 > 0 ) Then
       sum1 = 0._JPRB
       Do level = prof_k(i) % nlevels, 1 , -1
         sum1 = sum1 + co2w_k(level,i) / sum2_co2w(level,j)
         co2_k( level,i ) = co2_k( level,i ) + sum1 * coef % dpp( level )
       End Do
     Else
       co2_k(:,i) = 0._JPRB
     Endif
 
     If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
       sum1 = 0._JPRB
       Do level = prof_k(i) % nlevels, 1, -1
         sum1 = sum1 + ow_k ( level,i ) / sum2_ow(level,j)
         o_k( level,i ) = o_k( level,i ) + sum1 * coef % dpp( level )
       End Do
     Else
       o_k(:,i) = 0._JPRB
     Endif
 !
     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1, -1
       sum1 = sum1 + wwr_k ( level,i ) / sum2_wwr(level,j)
       w_k( level,i ) = w_k( level,i ) + sum1 * coef % dpp( level ) * t( level,j )
       t_k( level,i ) = t_k( level,i ) + sum1 * coef % dpp( level ) * w( level,j )
     End Do
 !
     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1, -1
       sum1 = sum1 + ww_k ( level,i ) / sum2_ww(level,j)
       w_k( level,i ) = w_k( level,i ) + sum1 * coef % dpp( level )
     End Do

     sum1 = 0._JPRB
     If ( prof(j) % co2_Data .And. coef % nco2 > 0. .OR.  &
       & prof(j) % n2o_Data .And. coef % nn2o > 0. .OR.        &
       & prof(j) % co_Data  .And. coef % nco  > 0. .OR.        &
       & prof(j) % ch4_Data .And. coef % nch4 > 0.)then 
       Do level = prof_k(i) % nlevels, 1, -1 
         sum1=sum1+twr_k ( level,i)/sum2_twr(level,j) 
         t_k ( level,i )=t_k ( level,i )+sum1*coef % dpp( level )
       Enddo
     Else
       twr_k(:,i) = 0._JPRB
     Endif

     tuw_k(2:prof(j) % nlevels,i)=tuw_k (2:prof(j) % nlevels,i)+tuwr_k(2:prof(j) % nlevels,i)
     t_k( 1,i )=t_k( 1,i )+tuwr_k(1,i)*coef % dpp( 1 )/(coef % dpp( 1 ) * coef % tstar ( 1 ))

     sum1 = 0._JPRB
     Do level = prof_k(i) % nlevels, 1, -1
       sum1=sum1+tuw_k ( level,i )/sum2_tuw(level,j)
       t_k( level,i )=t_k( level,i )+sum1
     End Do

     Do level = prof_k(i) % nlevels, 2, -1
       tw_k( level-1,i ) = tw_k( level-1,i ) + tw_k( level,i )
       tr_k( level-1,i ) = tr_k( level-1,i ) + tw_k( level,i ) * coef % dpp( level ) 
     End Do
  !-------------------------------------------------------------------
  !   calc adjoint of profile deviations
  !-------------------------------------------------------------------
     If ( prof(j) % ch4_Data .And. coef % nch4 > 0 ) Then
       ch4_k(:,i) = ch4_k(:,i) + ch4r_k(:,i) / coef % ch4star(:)
     else
       ch4_k(:,i) =0._JPRB
     Endif

     If ( prof(j) % co_Data .And. coef % nco > 0 ) Then
       co_k(:,i) = co_k(:,i) + cor_k(:,i) / coef % costar(:)
     else
       co_k(:,i) =0._JPRB
     Endif

     If ( prof(j) % n2o_Data .And. coef % nn2o > 0 ) Then
       n2o_k(:,i) = n2o_k(:,i) + n2or_k(:,i) / coef % n2ostar(:)
     else    
       n2o_k(:,i) =0._JPRB
     Endif

     If ( prof(j) % co2_Data .And. coef % nco2 > 0 ) Then
       co2_k(:,i) = co2_k(:,i) + co2r_k(:,i) / coef % co2star(:)
     else
       co2_k(:,i) =0._JPRB
     Endif

     If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
       o_k(:,i) = o_k(:,i) + or_k(:,i) / coef % ostar(:)
       t_k(:,i) = t_k(:,i)+ tro_k(:,i)/coef % to3star(:)
     else
       o_k(:,i) = 0._JPRB
     Endif

     w_k(:,i) = w_k(:,i) + wr_k(:,i) / coef % wstar(:)
     t_k(:,i) = t_k(:,i) + tr_k(:,i) / coef % tstar(:)
     If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
       t_k(:,i) = t_k(:,i) + dto_k(:,i)
     Endif
     t_k(:,i) = t_k(:,i) + dt_k(:,i)
  !-------------------------------------------------------------------
  !   calc adjoint of profile layer means
  !-------------------------------------------------------------------
     If ( prof(j) % ch4_Data .And. coef % nch4 > 0 ) Then
       prof_k(i) % ch4(1 : prof_k(i) % nlevels-1) = prof_k(i) % ch4(1 : prof_k(i) % nlevels-1) +&
            & 0.5_JPRB *ch4_k(2 : prof_k(i) % nlevels,i ) 
       prof_k(i) % ch4(2 : prof_k(i) % nlevels)   = prof_k(i) % ch4(2 : prof_k(i) % nlevels) +&
            & 0.5_JPRB *ch4_k(2 : prof_k(i) % nlevels,i ) 
       prof_k(i) % ch4(1) = prof_k(i) % ch4(1) + ch4_k(1,i)
     Endif

     If ( prof(j) % n2o_Data .And. coef % nn2o > 0 ) Then
       prof_k(i) % n2o(1 : prof_k(i) % nlevels-1) = prof_k(i) % n2o(1 : prof_k(i) % nlevels-1) +&
            & 0.5_JPRB *n2o_k(2 : prof_k(i) % nlevels,i ) 
       prof_k(i) % n2o(2 : prof_k(i) % nlevels)   = prof_k(i) % n2o(2 : prof_k(i) % nlevels) +&
            & 0.5_JPRB *n2o_k(2 : prof_k(i) % nlevels,i ) 
       prof_k(i) % n2o(1) = prof_k(i) % n2o(1) + n2o_k(1,i)
     Endif

     If ( prof(j) % co_Data .And. coef % nco > 0 ) Then
       prof_k(i) % co(1 : prof_k(i) % nlevels-1) = prof_k(i) % co(1 : prof_k(i) % nlevels-1) +&
            & 0.5_JPRB *co_k(2 : prof_k(i) % nlevels,i ) 
       prof_k(i) % co(2 : prof_k(i) % nlevels)   = prof_k(i) % co(2 : prof_k(i) % nlevels) +&
            & 0.5_JPRB *co_k(2 : prof_k(i) % nlevels,i ) 
       prof_k(i) % co(1) = prof_k(i) % co(1) + co_k(1,i)
     Endif

     If ( prof(j) % co2_Data .And. coef % nco2 > 0 ) Then
       prof_k(i) % co2(1 : prof_k(i) % nlevels-1) = prof_k(i) % co2(1 : prof_k(i) % nlevels-1) +&
            & 0.5_JPRB *co2_k(2 : prof_k(i) % nlevels,i )  
       prof_k(i) % co2(2 : prof_k(i) % nlevels)   = prof_k(i) % co2(2 : prof_k(i) % nlevels) +&
            & 0.5_JPRB *co2_k(2 : prof_k(i) % nlevels,i )  
       prof_k(i) % co2(1) = prof_k(i) % co2(1) + co2_k(1,i)
     Endif

     If ( prof(j) % ozone_Data .And. coef % nozone > 0 ) Then
       prof_k(i) % o3(1 : prof_k(i) % nlevels-1) = prof_k(i) % o3(1 : prof_k(i) % nlevels-1) +&
            & 0.5_JPRB *o_k(2 : prof_k(i) % nlevels,i )  
       prof_k(i) % o3(2 : prof_k(i) % nlevels)   = prof_k(i) % o3(2 : prof_k(i) % nlevels) +&
            & 0.5_JPRB *o_k(2 : prof_k(i) % nlevels,i )  
       prof_k(i) % o3(1) = prof_k(i) % o3(1) + o_k(1,i)
     Endif

     prof_k(i) % q(1 : prof_k(i) % nlevels-1) = prof_k(i) % q(1 : prof_k(i) % nlevels-1) +&
         & 0.5_JPRB *w_k(2 : prof_k(i) % nlevels,i )  
     prof_k(i) % q(2 : prof_k(i) % nlevels)   = prof_k(i) % q(2 : prof_k(i) % nlevels) +&
         & 0.5_JPRB *w_k(2 : prof_k(i) % nlevels,i )  
     prof_k(i) % q(1) = prof_k(i) % q(1) + w_k(1,i)

     prof_k(i) % t(1 : prof_k(i) % nlevels-1) = prof_k(i) % t(1 : prof_k(i) % nlevels-1) +&
         & 0.5_JPRB *t_k(2 : prof_k(i) % nlevels,i )  
     prof_k(i) % t(2 : prof_k(i) % nlevels)   = prof_k(i) % t(2 : prof_k(i) % nlevels) +&
         & 0.5_JPRB *t_k(2 : prof_k(i) % nlevels,i )  
     prof_k(i) % t(1) = prof_k(i) % t(1) + t_k(1,i)
  Enddo  ! End of channel loop
IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_K',1_jpim,ZHOOK_HANDLE)
End Subroutine rttov_setpredictors_9_k
