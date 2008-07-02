!
Subroutine rttov_setpredictors_9_solar_tl( &
     & nprofiles,  &!in
      & prof,        &! in
      & prof_tl,     &! in
      & geom,        &! in
      & coef,        &! in
      & predictors,  &! in
      & predictors_tl,&
      & raytracing,  &
      & raytracing_tl ) ! inout  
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
  !  1.0   01/06/2005  Marco Matricardi (ECMWF):
  !           --       New routine based on rttov_setpredictors_tl.F90.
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
       & predictors_Type, &
       & raytracing_type 

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(in)     :: prof_tl(nprofiles)
  Type(rttov_coef),      Intent(in)     :: coef
  Type(geometry_Type),   Intent(in)     :: geom(nprofiles)
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_tl ! in because of mem allocation
  Type(raytracing_type), Intent(in)     :: raytracing
  Type(raytracing_type), Intent(inout)  :: raytracing_tl

!INTF

  !local variables:
  Integer(Kind=jpim) :: level, iprof
  ! user profile
  Real(Kind=Jprb) :: t  (prof(1) % nlevels)
  Real(Kind=Jprb) :: w  (prof(1) % nlevels)
  Real(Kind=jprb) :: o  (prof(1) % nlevels)
  Real(Kind=jprb) :: co2(prof(1) % nlevels)
  Real(Kind=jprb) :: co (prof(1) % nlevels)
  Real(Kind=jprb) :: n2o(prof(1) % nlevels)
  Real(Kind=jprb) :: ch4(prof(1) % nlevels)



  ! reference profile
  Real(Kind=Jprb) :: tr   (prof(1) % nlevels)
  Real(Kind=Jprb) :: tro  (prof(1) % nlevels)
  Real(Kind=Jprb) :: wr   (prof(1) % nlevels)
  Real(Kind=jprb) :: or   (prof(1) % nlevels)
  Real(Kind=jprb) :: co2r (prof(1) % nlevels)
  Real(Kind=jprb) :: n2or (prof(1) % nlevels)
  Real(Kind=jprb) :: cor  (prof(1) % nlevels)
  Real(Kind=jprb) :: ch4r (prof(1) % nlevels)
  
  Real(Kind=Jprb) :: wwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuw(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuwr(prof(1) % nlevels)

  ! user - reference
  Real(Kind=Jprb) :: dt(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto(prof(1) % nlevels)
  Real(Kind=Jprb) :: dtabs(prof(1) % nlevels)

  ! pressure weighted
  Real(Kind=Jprb) :: tw    (prof(1) % nlevels)
  Real(Kind=jprb) :: ww    (prof(1) % nlevels)
  Real(Kind=jprb) :: ow    (prof(1) % nlevels)
  Real(Kind=jprb) :: co2w  (prof(1) % nlevels)
  Real(Kind=jprb) :: n2ow  (prof(1) % nlevels)
  Real(Kind=jprb) :: cow   (prof(1) % nlevels)
  Real(Kind=jprb) :: ch4w  (prof(1) % nlevels)
  Real(Kind=jprb) :: n2owr (prof(1) % nlevels)
  Real(Kind=jprb) :: cowr  (prof(1) % nlevels)
  Real(Kind=jprb) :: ch4wr (prof(1) % nlevels)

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
  Real(Kind=Jprb) :: n2o_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: co_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: tr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: tro_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: or_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2r_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2or_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: cor_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4r_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuw_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuwr_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: dt_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: tw_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ww_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ow_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2w_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2ow_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: cow_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4w_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2owr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: cowr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4wr_tl(prof(1) % nlevels)

  Real(Kind=Jprb) :: sec_or_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr_tl(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr_tl(prof(1) % nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !-------------------------------------------------------------------------------
  ! Recompute direct variables
  !-------------------------------------------------------------------------------
  ! 1) profile layer mean quantities
  !------------------------------------------------------------------------------


!-Temperature--------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_SOLAR_TL',0_jpim,ZHOOK_HANDLE)

Do iprof = 1, nprofiles

  If( .not. prof(iprof)%addsolar ) cycle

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

  ! Direct value of o and co2 NOT needed for TL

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

!-CO2---------------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    co2r(:) = co2(:) / coef % co2star(:)
  else
    co2r(:) = 1._JPRB
  endif

!-Ozone--------------------------------------------------------------------------
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
    or(:) = o(:) / coef % ostar(:)
    dto(:) = t(:) - coef % to3star(:)
    tro(:) = t(:) / coef % to3star(:)
  else
    or(:) = 1._JPRB
    tro(:) = 1._JPRB
    dto(:) = 1._JPRB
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
  ! 4. calculate profile / reference profile sums: tw wwr twr
  !--------------------------------------------------------------------
!-Temperature-------------------------------------------------------------------

  tw(1) = 0.
  Do level = 2 , prof(1) % nlevels
     tw( level ) = tw( level-1 ) + coef % dpp( level ) * tr ( level -1 )
  End Do

  sum1 = 0._JPRB
  sum2 = 0._JPRB
    Do level = 1, prof(1) % nlevels
        sum1 = sum1 +  t        ( level )
        sum2 = sum2 +  coef % tstar ( level )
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
        twr ( level ) = sum1 / sum2
      End Do
  else
    twr ( : )=1._JPRB
  endif

!-H2O----------------------------------------------------------------------------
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

!-O3-----------------------------------------------------------------------------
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


!-CO2---------------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
        co2w ( level ) = sum1 / sum2
     End Do
  Else
     co2w(:) = 1._JPRB
  Endif

!-N2O---------------------------------------------------------------------------
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        n2ow ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      n2o     ( level )  *  t ( level )
       sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level )
     n2owr ( level ) = sum1 / sum2
     End Do 
  Else
     n2ow(:) = 1._JPRB
     n2owr(:) = 1._JPRB
  Endif

!-CO---------------------------------------------------------------------------
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        cow ( level ) = sum1 / sum2
     End Do 
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      co     ( level )  *  t ( level )
       sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level )
     cowr ( level ) = sum1 / sum2
     End Do
  Else
     cow(:) = 1._JPRB
     cowr(:) = 1._JPRB
  Endif

!-CH4---------------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     ch4      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        ch4w ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) *      ch4     ( level )  *  t ( level )
       sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level )
     ch4wr ( level ) = sum1 / sum2
     End Do
  Else
     ch4w(:) = 1._JPRB
     ch4wr(:) = 1._JPRB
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

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
    n2o_tl(1) = prof_tl(iprof) % n2o(1) 
    n2o_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % n2o(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % n2o(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
    co_tl(1) = prof_tl(iprof) % co(1)
    co_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % co(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % co(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
    ch4_tl(1) = prof_tl(iprof) % ch4(1)
    ch4_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % ch4(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % ch4(2 : prof(1) % nlevels  ) ) / 2._JPRB 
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
     tro_tl(:)= t_tl(:) / coef % to3star(:)
  Else
     or_tl(:) = 0._JPRB
     tro_tl(:)= 0._JPRB
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2r_tl(:) = co2_tl(:) / coef % co2star(:)
  Else
     co2r_tl(:) = 0._JPRB
  Endif

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     n2or_tl(:) = n2o_tl(:) / coef % n2ostar(:)
  Else
     n2or_tl(:) = 0._JPRB
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     cor_tl(:) = co_tl(:) / coef % costar(:)
  Else
     cor_tl(:) = 0._JPRB
  Endif

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     ch4r_tl(:) = ch4_tl(:) / coef % ch4star(:)
  Else
     ch4r_tl(:) = 0._JPRB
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
        sum1 = sum1 +  t_tl        ( level )
        sum2 = sum2 +  coef % tstar ( level )
        tuw_tl ( level ) = sum1 / sum2
      End Do

  tuwr_tl(1)=coef % dpp( 1 ) *     t_tl        ( 1 )                         / &
          & (coef % dpp( 1 ) * coef % tstar ( 1 )) 

  tuwr_tl(2:prof(1) % nlevels)=tuw_tl (2:prof(1) % nlevels)


  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0.OR.                               &
       & prof(iprof) % n2o_Data .And. coef % nn2o > 0.OR.                               &
       & prof(iprof) % co_Data  .And. coef % nco  > 0.OR.                               &
       & prof(iprof) % ch4_Data .And. coef % nch4 > 0)then 
    sum1 = 0._JPRB
    sum2 = 0._JPRB
    Do level = 1, prof(1) % nlevels
      sum1 = sum1 + coef % dpp( level ) *     t_tl     ( level )
      sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level )
      twr_tl ( level ) = sum1 / sum2
    enddo
  else
    twr_tl(:) = 0._JPRB
  endif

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
  Else
    co2w_tl(:) = 0._JPRB
  Endif

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o_tl     ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        n2ow_tl ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) * ( n2o_tl  ( level )  *  t    ( level ) + &
                                           & n2o     ( level )  *  t_tl ( level ) ) 
       sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level )
       n2owr_tl ( level ) = sum1 / sum2
    End Do
  Else
    n2ow_tl(:) = 0._JPRB
    n2owr_tl(:) = 0._JPRB
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co_tl     ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        cow_tl ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) * ( co_tl  ( level )  *  t    ( level ) + &
                                           & co     ( level )  *  t_tl ( level ) ) 
       sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level )
       cowr_tl ( level ) = sum1 / sum2
    End Do
  Else
    cow_tl(:) = 0._JPRB
    cowr_tl(:)=0
  Endif

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     ch4_tl     ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        ch4w_tl ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
       sum1 = sum1 + coef % dpp( level ) * ( ch4_tl  ( level )  *  t    ( level ) + &
                                           & ch4     ( level )  *  t_tl ( level ) ) 
       sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level )
       ch4wr_tl ( level ) = sum1 / sum2
    End Do
  Else
    ch4w_tl(:) = 0._JPRB
    ch4wr_tl (:) = 0._JPRB
  Endif

  ! End of TL profile calcs
  ! ATTENTION
  !  w_tl(:) = prof_tl(iprof) % q(:)

  !5) set predictors for RTTOV-8 options
  !--

  raytracing_tl%patheff(:,iprof)=raytracing_tl%pathsat(:,iprof)+raytracing_tl%pathsun(:,iprof)

  !5.1 mixed gases
  !---


     predictors_tl % mixedgas_sun(1,:,iprof) = raytracing_tl % patheff(:,iprof) 
     predictors_tl % mixedgas_sun(2,:,iprof) = raytracing_tl % patheff(:,iprof)*2            * &
                     & raytracing % patheff(:,iprof) 
     predictors_tl % mixedgas_sun(3,:,iprof) = tr_tl(:)*raytracing % patheff(:,iprof)        + &
                     & raytracing_tl % patheff(:,iprof) * tr(:) 
     predictors_tl % mixedgas_sun(4,:,iprof) = 2._JPRB * tr_tl(:)                      * &
                     & predictors % mixedgas_sun(3,:,iprof)                              + &
                     & raytracing_tl % patheff(:,iprof)                              * &
                     & predictors % mixedgas_sun(5,:,iprof)**2 
     predictors_tl % mixedgas_sun(5,:,iprof) = tr_tl(:)
     predictors_tl % mixedgas_sun(6,:,iprof) = 2._JPRB * tr_tl(:) * tr(:)
     predictors_tl % mixedgas_sun(7,:,iprof) =raytracing % patheff(:,iprof)*tuw_tl(:)        + &
                                        & raytracing_tl % patheff(:,iprof)*tuw(:) 
     predictors_tl % mixedgas_sun(8,:,iprof) =raytracing % patheff(:,iprof)*tuwr_tl(:)       + &
                                        & raytracing_tl % patheff(:,iprof)*tuwr(:) 

     predictors_tl % mixedgas_sun(9,:,iprof) =raytracing_tl % patheff(:,iprof)*tr(:)**3      + &
                           & tr_tl(:)*3*raytracing % patheff(:,iprof)*tr(:)**2 
     predictors_tl % mixedgas_sun(10,:,iprof) =raytracing_tl % patheff(:,iprof)  *1.5        * &
                     & sqrt(predictors % mixedgas_sun(3,:,iprof))                        + &
                     & tr_tl(:)*0.5*raytracing % patheff(:,iprof)**1.5/sqrt(tr(:)) 


  !5.2 water vapour lines based on RTIASI
  !--------------------------------------

  sec_wr         = raytracing%patheff(:,iprof) * wr(:)
  sec_wrwr       = sec_wr(:) * wr(:)

  sec_wr_tl(:)   = raytracing%patheff(:,iprof) * wr_tl(:)                          + &
                   & raytracing_tl%patheff(:,iprof)*wr(:) 
  sec_wrwr_tl(:) = sec_wr_tl(:)          * wr(:)                             + &
                   & predictors%watervapour_sun(7,:,iprof) * wr_tl(:) 

  predictors_tl % watervapour_sun(:,:,iprof)  = 0._JPRB

  predictors_tl % watervapour_sun(1,:,iprof)  = 2 *  predictors % watervapour_sun(7,:,iprof)     * &
                  & sec_wr_tl(:) 

  predictors_tl % watervapour_sun(2,:,iprof)  = raytracing%patheff(:,iprof)    * ww_tl(:)    + &
                  & raytracing_tl%patheff(:,iprof) * ww(:) 

  predictors_tl % watervapour_sun(3,:,iprof)  =  2 * predictors % watervapour_sun(2,:,iprof)     * &
                  & raytracing%patheff(:,iprof)    * ww_tl(:)                        + &
                  & 2 * predictors % watervapour_sun(2,:,iprof)*raytracing_tl%patheff(:,iprof) * &
                  & ww(:) 

  predictors_tl % watervapour_sun(4,:,iprof)  =  predictors % watervapour_sun(7,:,iprof)*dt_tl(:)+ &
                  & sec_wr_tl(:) * dt(:) 

  predictors_tl % watervapour_sun(5,:,iprof)  = 0.5_JPRB * sec_wr_tl(:)                / &
                  & predictors % watervapour_sun(5,:,iprof) 

  predictors_tl % watervapour_sun(6,:,iprof)  = 0.25_JPRB * sec_wr_tl(:)               / &
                  & predictors % watervapour_sun(6,:,iprof)**3 

  predictors_tl % watervapour_sun(7,:,iprof)  =  sec_wr_tl(:)

  predictors_tl % watervapour_sun(8,:,iprof) =raytracing_tl%patheff(:,iprof)*1.5            * &
                  & SQRT(predictors % watervapour_sun(2,:,iprof))* ww(:)                 + &
                  & ww_tl(:)*1.5*SQRT(predictors % watervapour_sun(2,:,iprof))           * &
                  & raytracing%patheff(:,iprof) 

  predictors_tl % watervapour_sun(9,:,iprof) =raytracing_tl%patheff(:,iprof)*1.5            * &
                  & SQRT(predictors % watervapour_sun(7,:,iprof)) *wr(:)                 + &
                  & wr_tl(:)*1.5*SQRT(predictors % watervapour_sun(7,:,iprof))           * &
                  & raytracing%patheff(:,iprof) 


  predictors_tl % watervapour_sun(10,:,iprof)  =dtabs(:) *(sec_wr_tl(:) * dt(:)         + &
                  & 2 * predictors % watervapour_sun(7,:,iprof)  * dt_tl(:) )  


  predictors_tl % watervapour_sun(11,:,iprof) = predictors % watervapour_sun(5,:,iprof)*dt_tl(:) + &
                  & 0.5_JPRB * dt(:) * sec_wr_tl(:)/predictors % watervapour_sun(5,:,iprof) 


  predictors_tl % watervapour_sun(12,:,iprof) =raytracing_tl%patheff(:,iprof)*1.25           * &
                  & (predictors % watervapour_sun(2,:,iprof))**0.25*ww(:)                + &
                  & ww_tl(:)*1.25*(predictors % watervapour_sun(2,:,iprof))**0.25        * &
                  & raytracing%patheff(:,iprof) 

  predictors_tl % watervapour_sun(13,:,iprof) =1.5*predictors % watervapour_sun(5,:,iprof)       * &
                  & wr_tl(:)                                                   + &
                  & raytracing_tl%patheff(:,iprof)*0.5*wr(:)**1.5                    / &
                  & raytracing%patheff(:,iprof)**0.5 

  predictors_tl % watervapour_sun(14,:,iprof) =dt_tl(:)                                * &
                  & predictors % watervapour_sun(7,:,iprof)**1.5                         + &
                  & raytracing_tl%patheff(:,iprof)*1.5* predictors % watervapour_sun(5,:,iprof)* &
                  & wr(:)*dt(:)                                                + &
                  & wr_tl(:)*1.5* predictors % watervapour_sun(5,:,iprof)                * &
                  & raytracing%patheff(:,iprof)*dt(:) 

  predictors_tl % watervapour_sun(15,:,iprof) =2*predictors % watervapour_sun(7,:,iprof)         * &
                  & wr_tl(:)/ww(:)                                             - &
                  & predictors % watervapour_sun(1,:,iprof)*ww_tl(:)                     / &
                  & (raytracing%patheff(:,iprof)*ww(:)**2)                           + &
                  & raytracing_tl%patheff(:,iprof)  *wr(:)**2/ww(:) 


  !
  !5.3 water vapour continuum transmittance based on RTIASI
  !--------------------------------------------------------
  !
  If ( coef % nwvcont > 0 ) Then
    tr_sq(:) = tr(:) * tr(:)
    tr_4(:)  = tr_sq(:) * tr_sq(:)

    predictors_tl % wvcont_sun(1,:,iprof)  = sec_wrwr_tl(:) / tr(:)                    - &
                    & predictors % wvcont_sun(1,:,iprof) * tr_tl(:) / tr(:) 
    predictors_tl % wvcont_sun(2,:,iprof)  = sec_wrwr_tl(:) / tr_4(:)                  - &
                    & 4 * predictors % wvcont_sun(1,:,iprof) * tr_tl(:) /tr_4(:) 
    predictors_tl % wvcont_sun(3,:,iprof)  = sec_wr_tl(:) / tr(:)                      - &
                    & predictors % watervapour_sun(7,:,iprof) * tr_tl(:) / tr_sq(:) 
    predictors_tl % wvcont_sun(4,:,iprof)  = sec_wr_tl(:) / tr_sq(:)                   - &
                    & 2 * predictors % watervapour_sun(7,:,iprof) * tr_tl(:)             / &
                     & (tr_sq(:)*tr(:)) 



  Endif
  !
  !5.4 ozone
  !---------

  If ( coef % nozone > 0 ) Then
     sec_or   (:) = raytracing%patheff(:,iprof)* or(:)

     sec_or_tl(:) = raytracing_tl%patheff(:,iprof)* or(:)                          + &
                    & or_tl(:)*raytracing%patheff(:,iprof)  

     predictors_tl % ozone_sun(1,:,iprof)  = sec_or_tl(:)


     predictors_tl % ozone_sun(2,:,iprof)  =0.5_JPRB*sec_or_tl(:)/predictors % ozone_sun(2,:,iprof)

     predictors_tl % ozone_sun(3,:,iprof)=raytracing_tl%patheff(:,iprof)*or(:)/ow(:)        + &
                     & or_tl(:)*raytracing%patheff(:,iprof)/ow(:)                    - &
                     & or(:)*raytracing%patheff(:,iprof)*ow_tl(:)                    / &
                     & ow(:)**2 


     predictors_tl % ozone_sun(4,:,iprof)  =2 * sec_or_tl(:) * predictors % ozone_sun(1,:,iprof)


     predictors_tl % ozone_sun(5,:,iprof)  =                                             &
                     & 0.5_JPRB * sec_or_tl(:) * dto(:)                        / &
                     & ( predictors % ozone_sun(2,:,iprof))                              + &
                      & predictors % ozone_sun(2,:,iprof) * dto_tl(:) 


     predictors_tl % ozone_sun(6,:,iprof)  = sec_or_tl(:) * or(:) * ow (:)             + &
                     & or_tl(:)*sec_or(:)* ow (:)                              + &
                     & ow_tl(:)*sec_or(:) * or(:) 


     predictors_tl % ozone_sun(7,:,iprof)  =predictors_tl % ozone_sun(2,:,iprof) * or(:) / ow(:) + &
                     & or_tl(:)*predictors % ozone_sun(2,:,iprof) /ow(:)                 - &
                     & ow_tl(:)*predictors % ozone_sun(2,:,iprof) * or(:) /ow(:)**2 

     predictors_tl % ozone_sun(8,:,iprof)=ow_tl(:)*1.75*raytracing%patheff(:,iprof)         * &
                     & (raytracing%patheff(:,iprof)    *ow(:))**0.75                 + &
                     & raytracing_tl%patheff(:,iprof)  *1.75*ow(:)                   * &
                     & (raytracing%patheff(:,iprof)    *ow(:))**0.75 



     predictors_tl % ozone_sun(9,:,iprof)= raytracing%patheff(:,iprof)*or_tl(:)              * &
                     & Sqrt(predictors % ozone_sun(10,:,iprof))                          + &
                     & predictors % ozone_sun(1,:,iprof)*0.5                             * &
                     & raytracing%patheff(:,iprof)*ow_tl(:)                          / &
                     & Sqrt(predictors % ozone_sun(10,:,iprof))                          + &
                     & 1.5*raytracing_tl%patheff(:,iprof)                            * &
                     & or(:)*Sqrt(predictors % ozone_sun(10,:,iprof)) 


     predictors_tl % ozone_sun(10,:,iprof)= raytracing_tl%patheff(:,iprof)*ow(:) + &
                                       & raytracing%patheff(:,iprof)*ow_tl(:) 


     predictors_tl % ozone_sun(11,:,iprof)=2*ow_tl(:)*raytracing%patheff(:,iprof)            * &
                     & predictors % ozone_sun(10,:,iprof)                                + &
                     & 2*raytracing_tl%patheff(:,iprof)*ow(:)                        * &
                     & predictors % ozone_sun(10,:,iprof) 


     predictors_tl % ozone_sun(12,:,iprof)=raytracing_tl%patheff(:,iprof)*0.5                * &
                     & raytracing%patheff(:,iprof)**(-0.5)*ow(:)**2*dto(:)           + &
                     & ow_tl(:)*2*ow(:)*raytracing%patheff(:,iprof)**0.5*dto(:)      + &
                     & dto_tl(:)*raytracing%patheff(:,iprof)**0.5*ow(:)**2 

     predictors_tl % ozone_sun(13,:,iprof)=raytracing_tl%patheff(:,iprof)     *tro(:)**3      + &
                     & tro_tl(:)*3*tro(:)**2*raytracing%patheff(:,iprof) 

  Endif
  !
  !5.6 carbon dioxide transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    tr_sqrt(:) = Sqrt(tr(:))

    predictors_tl % co2_sun(1,:,iprof)= raytracing%patheff(:,iprof) * co2r_tl(:)            + &
                    & raytracing_tl%patheff(:,iprof) * co2r(:) 

    predictors_tl % co2_sun(2,:,iprof)= 2 * tr_tl(:) *predictors % co2_sun(5,:,iprof) 

    predictors_tl % co2_sun(3,:,iprof)= raytracing%patheff(:,iprof) * tr_tl(:)              + &
                    & raytracing_tl%patheff(:,iprof) * tr(:) 

    predictors_tl % co2_sun(4,:,iprof)= 2* tr_tl(:) * predictors % co2_sun(3,:,iprof)           + &
                    & raytracing_tl%patheff(:,iprof)      *tr(:)**2 

    predictors_tl % co2_sun(5,:,iprof)= tr_tl(:)


    predictors_tl % co2_sun(6,:,iprof)= raytracing%patheff(:,iprof)*twr_tl(:)               + &
                    & raytracing_tl%patheff(:,iprof)*twr(:) 

    predictors_tl % co2_sun(7,:,iprof)= 2*raytracing%patheff(:,iprof)                       * &
                    & SQRT(predictors % co2_sun(7,:,iprof))*co2w_tl(:)                  + &
                    & 2*co2w(:)*SQRT(predictors % co2_sun(7,:,iprof))                   * &
                    & raytracing_tl%patheff(:,iprof) 

    predictors_tl % co2_sun(8,:,iprof)=raytracing%patheff(:,iprof)*cor_tl(:)                + &
                             & cor(:)*raytracing_tl%patheff(:,iprof) 


    predictors_tl % co2_sun(9,:,iprof)= raytracing%patheff(:,iprof)                        * &
                    & SQRT(predictors % co2_sun(5,:,iprof))*twr_tl(:)                   + &
                    & 0.5*predictors % co2_sun(6,:,iprof)*tr_tl(:)                      / &
                    & SQRT(predictors % co2_sun(5,:,iprof))                             + &
                    & raytracing_tl%patheff(:,iprof)*twr(:)*tr(:)**0.5 


    predictors_tl % co2_sun(10,:,iprof)=raytracing_tl%patheff(:,iprof)*0.5*co2r(:)          / &
                    & SQRT(predictors % co2_sun(1,:,iprof))                             + &
                    & co2r_tl(:)*0.5*raytracing%patheff(:,iprof)                    / &
                    & SQRT(predictors % co2_sun(1,:,iprof)) 

    predictors_tl % co2_sun(11,:,iprof)=tr_tl(:)*3*tr(:)**2

    predictors_tl % co2_sun(12,:,iprof)=raytracing_tl%patheff(:,iprof)*tr(:)**3             + &
                    & tr_tl(:)*3*tr(:)**2*raytracing%patheff(:,iprof) 

    predictors_tl % co2_sun(13,:,iprof)=raytracing_tl%patheff(:,iprof)*tr(:)**2*twr(:)**3   * &
                    & 0.5/SQRT(raytracing%patheff(:,iprof))                         + &
                    & tr_tl(:)*2*tr(:)                                        * &
                    & twr(:)**3*SQRT(raytracing%patheff(:,iprof))                   + &
                    & twr_tl(:)*3*twr(:)**2                                   * &
                    & tr(:)**2*raytracing%patheff(:,iprof)**0.5 

    predictors_tl % co2_sun(14,:,iprof)=tr_tl(:)*2*SQRT(predictors % co2_sun(14,:,iprof))*twr(:)+ &
                    & twr_tl(:)*2*SQRT(predictors % co2_sun(14,:,iprof))*tr(:) 
  Endif


  !5.7 n2o            transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
    predictors_tl % n2o_sun(1,:,iprof)= raytracing%patheff(:,iprof)* n2or_tl(:)              + &
                    & raytracing_tl%patheff(:,iprof)     * n2or(:) 

    predictors_tl % n2o_sun(2,:,iprof)= 0.5 * raytracing%patheff(:,iprof) * n2or_tl(:)       / &
                    & predictors % n2o_sun(2,:,iprof)                                    + &
                    & 0.5*raytracing_tl%patheff(:,iprof)*n2or(:)/predictors % n2o_sun(2,:,iprof) 

    predictors_tl % n2o_sun(3,:,iprof)= predictors % n2o_sun(1,:,iprof) * dt_tl(:)               + &
                    & raytracing%patheff(:,iprof)    * n2or_tl(:) * dt(:)            + &
                    & raytracing_tl%patheff(:,iprof)     *n2or(:)*dt(:) 

    predictors_tl % n2o_sun(4,:,iprof)= 2 * predictors % n2o_sun(1,:,iprof) * n2or_tl(:)         * &
                    & raytracing%patheff(:,iprof)                                    + &
                    & 2 * predictors % n2o_sun(1,:,iprof) * n2or(:)                      * &
                    & raytracing_tl%patheff(:,iprof) 

    predictors_tl % n2o_sun(5,:,iprof)= n2or(:)  * dt_tl(:) + n2or_tl(:)  *dt(:)

    predictors_tl % n2o_sun(6,:,iprof)= raytracing%patheff(:,iprof) * n2or_tl(:) * 0.25      / &
                    & predictors % n2o_sun(6,:,iprof)**3                                 + &
                    & raytracing_tl%patheff(:,iprof)*n2or(:)*0.25                    / &
                    & predictors % n2o_sun(6,:,iprof)**3 

    predictors_tl % n2o_sun(7,:,iprof)= raytracing%patheff(:,iprof) * n2ow_tl(:)             + &
                    & raytracing_tl%patheff(:,iprof)        * n2ow(:) 

    predictors_tl % n2o_sun(8,:,iprof)= raytracing%patheff(:,iprof)  * n2owr_tl(:)           + &
                    & raytracing_tl%patheff(:,iprof)        * n2owr(:) 

    predictors_tl % n2o_sun(9,:,iprof)=raytracing_tl%patheff(:,iprof)*2*predictors % n2o_sun(8,:,iprof)*&
                    & n2owr(:)                                                 + &
                    & n2owr_tl(:)*2*predictors % n2o_sun(8,:,iprof)*raytracing%patheff(:,iprof) 


    predictors_tl % n2o_sun(10,:,iprof)= 1.5_JPRB*predictors % n2o_sun(2,:,iprof)*n2or_tl(:)/n2ow(:) - &
                    & predictors % n2o_sun(2,:,iprof)**3                                 * &
                    & n2ow_tl(:)/(raytracing%patheff(:,iprof)*n2ow(:)**2)            + &
                    & 0.5_JPRB*n2or(:)**1.5_JPRB*raytracing_tl%patheff(:,iprof)      / &
                    & (raytracing%patheff(:,iprof)**0.5_JPRB*n2ow(:)) 


    predictors_tl % n2o_sun(11,:,iprof)=raytracing_tl%patheff(:,iprof)*3                     * &
                    & predictors % n2o_sun(8,:,iprof)**2*n2owr(:)                        + &
                    & n2owr_tl(:)*3*predictors % n2o_sun(8,:,iprof)**2*raytracing%patheff(:,iprof) 

    predictors_tl % n2o_sun(12,:,iprof)=raytracing_tl%patheff(:,iprof)*2                     * &
                    & raytracing%patheff(:,iprof)*n2owr(:)*dt(:)                     + &
                    & n2owr_tl(:)*raytracing%patheff(:,iprof)**2*dt(:)               + &
                    & dt_tl(:)*raytracing%patheff(:,iprof)**2  *n2owr(:) 
  Endif



  !5.8 co             transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
    predictors_tl % co_sun(1,:,iprof)= raytracing%patheff(:,iprof) * cor_tl(:)                   + &
                    & raytracing_tl%patheff(:,iprof)        * cor(:) 

    predictors_tl % co_sun(2,:,iprof)= 0.5*raytracing%patheff(:,iprof)*cor_tl(:)                 / &
                    & predictors % co_sun(2,:,iprof)                                         + &
                    & 0.5*raytracing_tl%patheff(:,iprof)  * cor(:)/predictors % co_sun(2,:,iprof) 

    predictors_tl % co_sun(3,:,iprof)= predictors % co_sun(1,:,iprof)  * dt_tl(:)                + &
                    & dt(:)*raytracing%patheff(:,iprof)*cor_tl(:)                            + &
                    & raytracing_tl%patheff(:,iprof) *cor(:)*dt(:) 

    predictors_tl % co_sun(4,:,iprof)= 2*predictors % co_sun(1,:,iprof)* cor_tl(:)               * &
                    & raytracing%patheff(:,iprof)                                            + &
                    & 2*predictors % co_sun(1,:,iprof)* cor(:)*raytracing_tl%patheff(:,iprof) 

    predictors_tl % co_sun(5,:,iprof)= predictors % co_sun(2,:,iprof)  * dt_tl(:)                + &
                    & 0.5*dt(:)* raytracing%patheff(:,iprof)*cor_tl(:)                       / &
                    & predictors % co_sun(2,:,iprof)                                         + &
                    & 0.5*dt(:)* raytracing_tl%patheff(:,iprof)*cor(:)                       / &
                    & predictors % co_sun(2,:,iprof)  

    predictors_tl % co_sun(6,:,iprof)= raytracing%patheff(:,iprof) * cor_tl(:) *0.25             / &
                    & predictors % co_sun(6,:,iprof)**3                                      + &
                    & raytracing_tl%patheff(:,iprof)        * cor(:) *0.25                   / &
                    & predictors % co_sun(6,:,iprof)**3  


    predictors_tl % co_sun(7,:,iprof)=ABS(dt(:))*(raytracing%patheff(:,iprof)*cor_tl(:)*dt(:)    + &
                    & predictors % co_sun(1,:,iprof)*2*dt_tl(:)                              + &
                    & raytracing_tl%patheff(:,iprof)*cor(:)*dt(:)) 

    predictors_tl % co_sun(8,:,iprof)= (2*predictors % co_sun(1,:,iprof)*cor_tl(:)/cow(:))       - &
                    & predictors % co_sun(8,:,iprof)*cow_tl(:)/cow(:)                        + &
                    & raytracing_tl%patheff(:,iprof) *cor(:)**2/cow(:) 

    predictors_tl % co_sun(9,:,iprof)= 1.5*predictors % co_sun(2,:,iprof)*cor_tl(:)/cow(:)       - &
                    & predictors % co_sun(2,:,iprof)**3*cow_tl(:)/(raytracing%patheff(:,iprof)     * &
                    & cow(:)**2)                                                       + &
                    & 0.5*cor(:)**1.5*raytracing_tl%patheff(:,iprof)                         / &
                    & (raytracing%patheff(:,iprof)**0.5*cow(:)) 

    predictors_tl % co_sun(10,:,iprof)= (2*predictors % co_sun(1,:,iprof)*cor_tl(:)/cow(:)**0.5) - &
                    & 0.5*predictors % co_sun(10,:,iprof)*cow_tl(:)/cow(:) + &
                    & raytracing_tl%patheff(:,iprof) *cor(:)**2/SQRT(cow(:)) 


    predictors_tl % co_sun(11,:,iprof)=raytracing%patheff(:,iprof)*0.4*cowr_tl(:)                * &
                    & (raytracing%patheff(:,iprof)*cowr(:))**(-0.6)                          + &
                    & cowr(:)*0.4*raytracing_tl%patheff(:,iprof)                             * &
                    & (raytracing%patheff(:,iprof)*cowr(:))**(-0.6) 

    predictors_tl % co_sun(12,:,iprof)=raytracing%patheff(:,iprof)*0.25*cowr_tl(:)               * &
                    & (raytracing%patheff(:,iprof)*cowr(:))**(-0.75)                         + &
                    & cowr(:)*0.25*raytracing_tl%patheff(:,iprof)                            * &
                    & (raytracing%patheff(:,iprof)*cowr(:))**(-0.75) 
  Endif


  !5.9 ch4            transmittance based on RTIASI
  !-------------------------------------------------
  !


  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
    predictors_tl % ch4_sun(1,:,iprof)= raytracing%patheff(:,iprof) * ch4r_tl(:)                 + &
                    & raytracing_tl%patheff(:,iprof)       * ch4r(:) 
    predictors_tl % ch4_sun(2,:,iprof)= 0.5*raytracing%patheff(:,iprof) * ch4r_tl(:)             / &
                    & predictors % ch4_sun(2,:,iprof)                                        + &
                    & 0.5*raytracing_tl%patheff(:,iprof) * ch4r(:)/predictors % ch4_sun(2,:,iprof) 
    predictors_tl % ch4_sun(3,:,iprof)= predictors % ch4_sun(1,:,iprof)* dt_tl(:)                + &
                    & raytracing%patheff(:,iprof)   * ch4r_tl(:) * dt(:)                     + &
                    & raytracing_tl%patheff(:,iprof)    *ch4r(:)*dt(:) 
    predictors_tl % ch4_sun(4,:,iprof)= 2         * predictors % ch4_sun(1,:,iprof)              * &
                    & ch4r_tl(:) * raytracing%patheff(:,iprof)                               + &
                    & 2               * predictors % ch4_sun(1,:,iprof)                      * &
                    & ch4r(:) * raytracing_tl%patheff(:,iprof) 
    predictors_tl % ch4_sun(5,:,iprof)= ch4r(:) * dt_tl(:) + ch4r_tl(:)   *dt(:)
    predictors_tl % ch4_sun(6,:,iprof) = raytracing%patheff(:,iprof) * ch4r_tl(:) * 0.25         / &
                    & predictors % ch4_sun(6,:,iprof)**3                                     + &
                    & raytracing_tl%patheff(:,iprof)       * ch4r(:) * 0.25                  / &
                    & predictors % ch4_sun(6,:,iprof)**3 
    predictors_tl % ch4_sun(7,:,iprof)= raytracing%patheff(:,iprof) * ch4wr_tl(:)                + &
                    & raytracing_tl%patheff(:,iprof)       * ch4wr(:) 
    predictors_tl % ch4_sun(8,:,iprof) = ch4wr_tl(:)
    predictors_tl % ch4_sun(9,:,iprof)= 2*predictors % ch4_sun(10,:,iprof)*ch4w_tl(:)            * &
                    & raytracing%patheff(:,iprof)                                            + &
                    & 2*predictors % ch4_sun(10,:,iprof)*ch4w(:)*raytracing_tl%patheff(:,iprof) 
    predictors_tl % ch4_sun(10,:,iprof)= raytracing%patheff(:,iprof)   * ch4w_tl(:)              + &
                    & raytracing_tl%patheff(:,iprof)       * ch4w(:) 
    predictors_tl % ch4_sun(11,:,iprof)= 1.5*predictors % ch4_sun(2,:,iprof)*ch4r_tl(:)          / &
                    & ch4w(:)                                                          - &
                    & predictors % ch4_sun(2,:,iprof)**3                                     * &
                    & ch4w_tl(:)/(raytracing%patheff(:,iprof)*ch4w(:)**2)                    + &
                    & 0.5*ch4r(:)**1.5*raytracing_tl%patheff(:,iprof)                        / &
                    & (raytracing%patheff(:,iprof)**0.5*ch4w(:)) 
  Endif

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_SOLAR_TL',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_setpredictors_9_solar_tl
