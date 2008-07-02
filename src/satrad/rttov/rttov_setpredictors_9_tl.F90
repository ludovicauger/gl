!
Subroutine rttov_setpredictors_9_tl( &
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
  Type(profile_Type),    Intent(in)  :: prof(nprofiles)
  Type(profile_Type),    Intent(in)  :: prof_tl(nprofiles)
  Type(rttov_coef),      Intent(in)  :: coef
  Type(geometry_Type),   Intent(in)  :: geom(nprofiles)
  Type(predictors_Type), Intent(in)  :: predictors
  Type(predictors_Type), Intent(inout) :: predictors_tl ! in because of mem allocation
  Type(raytracing_type), Intent(in)  :: raytracing
  Type(raytracing_type), Intent(in)  :: raytracing_tl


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
  Real(Kind=Jprb) :: sum1,sum2,sum3,sum4
  Real(Kind=Jprb) :: deltac(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sq(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sqrt(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_4(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_wr(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_wrwr(prof(1) % nlevels)
  Real(Kind=jprb) :: sec_or(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr_r,wwr_r_tl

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


IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_TL',0_jpim,ZHOOK_HANDLE)

Do iprof = 1, nprofiles

  t(1) = prof(iprof) % t(1)
  t(2 : prof(1) % nlevels ) = ( prof(iprof) % t(1 : prof(1) % nlevels-1) + &
           & prof(iprof) % t(2 : prof(1) % nlevels  ) ) * 0.5_JPRB  

!-H2O----------------------------------------------------------------------------
  w(1) = prof(iprof) % q(1)
  w(2 : prof(1) % nlevels ) = ( prof(iprof) % q(1 : prof(1) % nlevels-1) + &
           & prof(iprof) % q(2 : prof(1) % nlevels  ) ) * 0.5_JPRB  

!-O3-----------------------------------------------------------------------------
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o(1) = prof(iprof) % o3(1)
     o(2 : prof(1) % nlevels ) = ( prof(iprof) % o3(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % o3(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

!-CO2----------------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2(1) = prof(iprof) % co2(1)
     co2(2 : prof(1) % nlevels ) = ( prof(iprof) % co2(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % co2(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

!-N2O----------------------------------------------------------------------------
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     n2o(1) = prof(iprof) % n2o(1)
     n2o(2 : prof(1) % nlevels ) = ( prof(iprof) % n2o(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % n2o(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

!-CO-----------------------------------------------------------------------------
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     co(1) = prof(iprof) % co(1)
     co(2 : prof(1) % nlevels ) = ( prof(iprof) % co(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % co(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

!-CH4----------------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     ch4(1) = prof(iprof) % ch4(1)
     ch4(2 : prof(1) % nlevels ) = ( prof(iprof) % ch4(1 : prof(1) % nlevels-1) + &
              & prof(iprof) % ch4(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

  ! Direct value of o and co2 NOT needed for TL

  !------------------------------------------------------------------------------
  !2) calculate deviations from reference profile (layers)
  !------------------------------------------------------------------------------
  dt(:)  = t(:) - coef % tstar(:)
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
  sum3 = 0._JPRB
  sum4 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w    ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     sum3 = sum3 + coef % dpp( level ) *      w       ( level )  *  t ( level )
     sum4 = sum4 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     ww ( level ) = sum1 / sum2
     wwr( level ) = sum3 / sum4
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
     sum3 = 0._JPRB
     sum4 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        sum3 = sum3 + coef % dpp( level ) *      n2o       ( level )  *  t ( level ) 
        sum4 = sum4 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level ) 
        n2ow ( level ) = sum1 / sum2
        n2owr ( level ) = sum3 / sum4
     End Do
  Else
     n2ow(:) = 1._JPRB
     n2owr(:) = 1._JPRB
  Endif

!-CO---------------------------------------------------------------------------
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     sum3 = 0._JPRB
     sum4 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        sum3 = sum3 + coef % dpp( level ) *      co       ( level )  *  t ( level ) 
        sum4 = sum4 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level ) 
        cow  ( level ) = sum1 / sum2
        cowr ( level ) = sum3 / sum4
     End Do 
  Else
     cow(:) = 1._JPRB
     cowr(:) = 1._JPRB
  Endif

!-CH4---------------------------------------------------------------------------
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     sum3 = 0._JPRB
     sum4 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     ch4      ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        sum3 = sum3 + coef % dpp( level ) *      ch4       ( level )  *  t ( level ) 
        sum4 = sum4 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level ) 
        ch4w ( level ) = sum1 / sum2
        ch4wr ( level ) = sum3 / sum4
     End Do
  Else
     ch4w(:)  = 1._JPRB
     ch4wr(:) = 1._JPRB
  Endif


  !-------------------------------------------------------------------------------
  ! Now compute TL variables
  !-------------------------------------------------------------------------------
  ! 1) profile layer mean quantities
  !------------------------------------------------------------------------------
  t_tl(1) = prof_tl(iprof) % t(1)
  t_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % t(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % t(2 : prof(1) % nlevels  ) ) * 0.5_JPRB  
  w_tl(1) = prof_tl(iprof) % q(1)
  w_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % q(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % q(2 : prof(1) % nlevels  ) ) * 0.5_JPRB  
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o_tl(1) = prof_tl(iprof) % o3(1)
     o_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % o3(1 : prof(1) % nlevels-1) + &
              & prof_tl(iprof) % o3(2 : prof(1) % nlevels  ) ) * 0.5_JPRB  
  Endif

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    co2_tl(1) = prof_tl(iprof) % co2(1)
    co2_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % co2(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % co2(2 : prof(1) % nlevels  ) ) * 0.5_JPRB  
  Endif

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
    n2o_tl(1) = prof_tl(iprof) % n2o(1) 
    n2o_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % n2o(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % n2o(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
    co_tl(1) = prof_tl(iprof) % co(1)
    co_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % co(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % co(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
  Endif

  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
    ch4_tl(1) = prof_tl(iprof) % ch4(1)
    ch4_tl(2 : prof(1) % nlevels ) = ( prof_tl(iprof) % ch4(1 : prof(1) % nlevels-1) + &
           & prof_tl(iprof) % ch4(2 : prof(1) % nlevels  ) ) * 0.5_JPRB 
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

  !5.1 mixed gases
  !---


  Do level = 1, prof(1) % nlevels
     predictors_tl % mixedgas(1,level,iprof) = raytracing_tl % pathsat(level,iprof) 
     predictors_tl % mixedgas(2,level,iprof) = raytracing_tl % pathsat(level,iprof)*2            * &
                     & raytracing % pathsat(level,iprof) 
     predictors_tl % mixedgas(3,level,iprof) = tr_tl(level)*raytracing % pathsat(level,iprof)        + &
                     & raytracing_tl % pathsat(level,iprof) * tr(level) 
     predictors_tl % mixedgas(4,level,iprof) = 2._JPRB * tr_tl(level)                      * &
                     & predictors % mixedgas(3,level,iprof)                              + &
                     & raytracing_tl % pathsat(level,iprof)                              * &
                     & predictors % mixedgas(5,level,iprof)**2 
     predictors_tl % mixedgas(5,level,iprof) = tr_tl(level)
     predictors_tl % mixedgas(6,level,iprof) = 2._JPRB * tr_tl(level) * tr(level)
     predictors_tl % mixedgas(7,level,iprof) =tuw_tl(level)*raytracing % pathsat(level,iprof)        + &
                                    & tuw(level)*raytracing_tl % pathsat(level,iprof) 
     predictors_tl % mixedgas(8,level,iprof) =tuwr_tl(level)*raytracing % pathsat(level,iprof)       + &
                                    & tuwr(level)*raytracing_tl % pathsat(level,iprof) 

     predictors_tl % mixedgas(9,level,iprof) =raytracing_tl % pathsat(level,iprof)*tr(level)**3      + &
                           & tr_tl(level)*3*raytracing % pathsat(level,iprof)*tr(level)**2 
     predictors_tl % mixedgas(10,level,iprof) =raytracing_tl % pathsat(level,iprof)  *1.5        * &
                     & sqrt(predictors % mixedgas(3,level,iprof))                        + &
                     & tr_tl(level)*0.5*raytracing % pathsat(level,iprof)**1.5/sqrt(tr(level)) 

  !5.2 water vapour lines based on RTIASI
  !--------------------------------------

     sec_wr(level)         = raytracing%pathsat(level,iprof) * wr(level)
     sec_wrwr(level)       = sec_wr(level) * wr(level)
     wwr_r = 1.0_JPRB/wwr(level)

     sec_wr_tl(level)   = raytracing%pathsat(level,iprof) * wr_tl(level)                          + &
      & raytracing_tl%pathsat(level,iprof)*wr(level) 
     sec_wrwr_tl(level) = sec_wr_tl(level)          * wr(level)                             + &
                   &  sec_wr(level) * wr_tl(level) 
     wwr_r_tl = -wwr_tl(level)*wwr_r**2

  predictors_tl % watervapour(1,level,iprof)  = 2 * sec_wr(level)     * &
                  & sec_wr_tl(level) 

  predictors_tl % watervapour(2,level,iprof)  = raytracing%pathsat(level,iprof)    * ww_tl(level)    + &
                  & raytracing_tl%pathsat(level,iprof) * ww(level) 

  predictors_tl % watervapour(3,level,iprof)  =  2 * predictors % watervapour(2,level,iprof)       * &
                  & raytracing%pathsat(level,iprof)    * ww_tl(level)                        + &
                  & 2 * predictors % watervapour(2,level,iprof)*raytracing_tl%pathsat(level,iprof) * &
                  & ww(level) 

  predictors_tl % watervapour(4,level,iprof)  =  sec_wr(level)*dt_tl(level)+ &
                  & sec_wr_tl(level) * dt(level) 

  predictors_tl % watervapour(5,level,iprof)  = 0.5_JPRB * sec_wr_tl(level)                / &
                  & predictors % watervapour(5,level,iprof) 

  predictors_tl % watervapour(6,level,iprof)  = 0.25_JPRB * sec_wr_tl(level)               / &
                  & predictors % watervapour(6,level,iprof)**3 

  predictors_tl % watervapour(7,level,iprof)  =  sec_wr_tl(level)

  predictors_tl % watervapour(8,level,iprof)  = 3 * predictors % watervapour(1,level,iprof)      * &
                  & sec_wr_tl(level) 

  predictors_tl % watervapour(9,level,iprof)  = 4 * predictors % watervapour(8,level,iprof)      * &
                  & sec_wr_tl(level) 

  ! NB can we sort this next one out?
  predictors_tl % watervapour(10,level,iprof)  =abs(dt(level)) *(sec_wr_tl(level) * dt(level)         + &
                  & 2 * sec_wr(level)  * dt_tl(level) )  

!  Do level = 1, prof(1) % nlevels
!     predictors_tl % watervapour(9,level,iprof)  =  &
!       & Abs(dt(level)) * &
!       & (sec_wr_tl(level) * dt(level) + 2 * sec_wr(level)  * dt_tl(level) )
!!$   If ( dt(level) >= 0. )Then
!!$     predictors_tl % watervapour(9,level,iprof)  =  sec_wr_tl(level) * dt(level) * dt(level) + &
!!$            & 2 * sec_wr(level) * dt(level) * dt_tl(level)
!!$   Else
!!$     predictors_tl % watervapour(9,level,iprof)  =  sec_wr_tl(level) * dt(level) * dtabs(level) + &
!!$            & sec_wr(level) * dtabs(level) * dt_tl(level) - &
!!$            & sec_wr(level) * dt(level) * dt_tl(level)
!!$   Endif
!  End Do

  predictors_tl % watervapour(11,level,iprof) = predictors % watervapour(5,level,iprof)*dt_tl(level) + &
                  & 0.5_JPRB * dt(level) * sec_wr_tl(level)/predictors % watervapour(5,level,iprof) 

  predictors_tl % watervapour(12,level,iprof) = sec_wrwr_tl(level)*wwr_r        + &
                  & wwr_r_tl*sec_wrwr(level)


  predictors_tl % watervapour(13,level,iprof) = 0.5*raytracing_tl%pathsat(level,iprof)           / &
                  & Sqrt(raytracing%pathsat(level,iprof))*(wr(level)**1.5_JPRB * wwr_r)     + &
                  & sqrt(raytracing%pathsat(level,iprof))*1.5*wr_tl(level)*wr(level)**0.5* wwr_r + &
                  & sqrt(raytracing%pathsat(level,iprof))* wr(level)**1.5_JPRB *wwr_r_tl

  predictors_tl % watervapour(14,level,iprof) =raytracing_tl%pathsat(level,iprof)*1.5            * &
                  & SQRT(predictors % watervapour(2,level,iprof))* ww(level)                 + &
                  & ww_tl(level)*1.5*SQRT(predictors % watervapour(2,level,iprof))           * &
                  & raytracing%pathsat(level,iprof) 

  predictors_tl % watervapour(15,level,iprof) =raytracing_tl%pathsat(level,iprof)*1.5            * &
                  & SQRT(sec_wr(level)) *wr(level)                 + &
                  & wr_tl(level)*1.5*SQRT(sec_wr(level))           * &
                  & raytracing%pathsat(level,iprof) 

  predictors_tl % watervapour(16,level,iprof) =raytracing_tl%pathsat(level,iprof)*1.25           * &
                  & (predictors % watervapour(2,level,iprof))**0.25*ww(level)                + &
                  & ww_tl(level)*1.25*(predictors % watervapour(2,level,iprof))**0.25        * &
                  & raytracing%pathsat(level,iprof) 

  predictors_tl % watervapour(17,level,iprof) =1.5*predictors % watervapour(5,level,iprof)       * &
                  & wr_tl(level)                                                   + &
                  & raytracing_tl%pathsat(level,iprof)*0.5*wr(level)**1.5                    / &
                  & raytracing%pathsat(level,iprof)**0.5 

  predictors_tl % watervapour(18,level,iprof) =dt_tl(level)                                * &
                  & sec_wr(level)**1.5                         + &
                  & raytracing_tl%pathsat(level,iprof)*1.5* predictors % watervapour(5,level,iprof)* &
                  & wr(level)*dt(level)                                                + &
                  & wr_tl(level)*1.5* predictors % watervapour(5,level,iprof)                * &
                  & raytracing%pathsat(level,iprof)*dt(level) 

  predictors_tl % watervapour(19,level,iprof) =2*sec_wr(level)         * &
                  & wr_tl(level)/ww(level)                                             - &
                  & predictors % watervapour(1,level,iprof)*ww_tl(level)                     / &
                  & (raytracing%pathsat(level,iprof)*ww(level)**2)                           + &
                  & raytracing_tl%pathsat(level,iprof)  *wr(level)**2/ww(level) 

   End Do

  !
  !5.3 water vapour continuum transmittance based on RTIASI
  !--------------------------------------------------------
  !
  If ( coef % nwvcont > 0 ) Then
  Do level = 1, prof(1) % nlevels
    tr_sq(level) = tr(level) * tr(level)
    tr_4(level)  = tr_sq(level) * tr_sq(level)

    predictors_tl % wvcont(1,level,iprof)  = sec_wrwr_tl(level) / tr(level)                    - &
                    & predictors % wvcont(1,level,iprof) * tr_tl(level) / tr(level) 
    predictors_tl % wvcont(2,level,iprof)  = sec_wrwr_tl(level) / tr_4(level)                  - &
                    & 4 * predictors % wvcont(1,level,iprof) * tr_tl(level) /tr_4(level) 
    predictors_tl % wvcont(3,level,iprof)  = sec_wr_tl(level) / tr(level)                      - &
                    & sec_wr(level) * tr_tl(level) / tr_sq(level) 
    predictors_tl % wvcont(4,level,iprof)  = sec_wr_tl(level) / tr_sq(level)                   - &
                    & 2 * sec_wr(level) * tr_tl(level)             / &
                     & (tr_sq(level)*tr(level))  
   End Do

  Endif
  !
  !5.4 ozone
  !---------

  If ( coef % nozone > 0 ) Then
  Do level = 1, prof(1) % nlevels
     sec_or   (level) = raytracing%pathsat(level,iprof)* or(level)

     sec_or_tl(level) = raytracing_tl%pathsat(level,iprof)* or(level)                          + &
                    & or_tl(level)*raytracing%pathsat(level,iprof)  

     predictors_tl % ozone(1,level,iprof)  = sec_or_tl(level)


     predictors_tl % ozone(2,level,iprof)  =0.5_JPRB*sec_or_tl(level)/predictors % ozone(2,level,iprof)

     predictors_tl % ozone(3,level,iprof)  =                                             &
                     & sec_or_tl(level) * predictors % ozone(3,level,iprof)                  / &
                     & predictors % ozone(1,level,iprof)                                 + &
                     & predictors % ozone(1,level,iprof) * dto_tl(level) 

     predictors_tl % ozone(4,level,iprof)  =2 * sec_or_tl(level) * predictors % ozone(1,level,iprof)

!    oz11=predictors % ozone(1,level,iprof)
!    oz22=predictors % ozone(2,level,iprof)

     predictors_tl % ozone(5,level,iprof)  =                                             &
                     & 0.5_JPRB * sec_or_tl(level) * predictors % ozone(3,level,iprof)       / &
                     & ( predictors % ozone(1,level,iprof) *predictors % ozone(2,level,iprof))     + &
                      & predictors % ozone(2,level,iprof) * dto_tl(level) 


     predictors_tl % ozone(6,level,iprof)  = sec_or_tl(level) * or(level) * ow (level)             + &
                     & or_tl(level)*sec_or(level)* ow (level)                              + &
                     & ow_tl(level)*sec_or(level) * or(level) 


     predictors_tl % ozone(7,level,iprof)  =predictors_tl % ozone(2,level,iprof) * or(level) / ow(level) + &
                     & or_tl(level)*predictors % ozone(2,level,iprof) /ow(level)                 - &
                     & ow_tl(level)*predictors % ozone(2,level,iprof) * or(level) /ow(level)**2 


     predictors_tl % ozone(8,level,iprof)  = sec_or_tl(level) * ow(level)                      + &
                     & sec_or(level) * ow_tl(level) 


     predictors_tl % ozone(9,level,iprof)= raytracing%pathsat(level,iprof)*or_tl(level)              * &
                     & Sqrt(predictors % ozone(10,level,iprof))                          + &
                     & predictors % ozone(1,level,iprof)*0.5                             * &
                     & raytracing%pathsat(level,iprof)*ow_tl(level)                          / &
                     & Sqrt(predictors % ozone(10,level,iprof))                          + &
                     & 1.5*raytracing_tl%pathsat(level,iprof)                            * &
                     & or(level)*Sqrt(predictors % ozone(10,level,iprof)) 


     predictors_tl % ozone(10,level,iprof)= raytracing_tl%pathsat(level,iprof)*ow(level) + &
                                       & raytracing%pathsat(level,iprof)*ow_tl(level) 


     predictors_tl % ozone(11,level,iprof)=2*ow_tl(level)*raytracing%pathsat(level,iprof)            * &
                     & predictors % ozone(10,level,iprof)                                + &
                     & 2*raytracing_tl%pathsat(level,iprof)*ow(level)                        * &
                     & predictors % ozone(10,level,iprof) 

     predictors_tl % ozone(12,level,iprof)=raytracing_tl%pathsat(level,iprof)*or(level)/ow(level)        + &
                     & or_tl(level)*raytracing%pathsat(level,iprof)/ow(level)                    - &
                     & or(level)*raytracing%pathsat(level,iprof)*ow_tl(level)                    / &
                     & ow(level)**2 

     predictors_tl % ozone(13,level,iprof)=ow_tl(level)*1.75*raytracing%pathsat(level,iprof)         * &
                     & (raytracing%pathsat(level,iprof)    *ow(level))**0.75                 + &
                     & raytracing_tl%pathsat(level,iprof)  *1.75*ow(level)                   * &
                     & (raytracing%pathsat(level,iprof)    *ow(level))**0.75 

     predictors_tl % ozone(14,level,iprof)=raytracing_tl%pathsat(level,iprof)*0.5                * &
                     & raytracing%pathsat(level,iprof)**(-0.5)*ow(level)**2*dto(level)           + &
                     & ow_tl(level)*2*ow(level)*raytracing%pathsat(level,iprof)**0.5*dto(level)      + &
                     & dto_tl(level)*raytracing%pathsat(level,iprof)**0.5*ow(level)**2 

     predictors_tl % ozone(15,level,iprof)=raytracing_tl%pathsat(level,iprof)     *tro(level)**3      + &
                     & tro_tl(level)*3*tro(level)**2*raytracing%pathsat(level,iprof) 
   End Do

  Endif
  !
  !5.5 cloud
  !---------
  If ( prof(iprof) % clw_Data .And. coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:)                     / &
                 & (4.3429_JPRB * gravity) 

     predictors_tl % clw(:,iprof)    = deltac(:) * prof_tl(iprof)%clw(:) * geom(iprof)%seczen

     predictors_tl % clw(2:prof(1) % nlevels,iprof) =                                &
            & 0.5_JPRB *                                                        &
            & ( predictors_tl % clw(2:prof(1) % nlevels,iprof)                      + &
            & deltac(2:prof(1) % nlevels) * prof_tl(iprof)%clw(1:prof(1) % nlevels-1)* &
            & geom(iprof)%seczen )  
  Else
     predictors_tl % ncloud   = 0
  Endif
  !
  !5.6 carbon dioxide transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
  Do level = 1, prof(1) % nlevels
    tr_sqrt(level) = Sqrt(tr(level))

    predictors_tl % co2(1,level,iprof)= raytracing%pathsat(level,iprof) * co2r_tl(level)            + &
                    & raytracing_tl%pathsat(level,iprof) * co2r(level) 

    predictors_tl % co2(2,level,iprof)= 2 * tr_tl(level) *predictors % co2(5,level,iprof) 

    predictors_tl % co2(3,level,iprof)= raytracing%pathsat(level,iprof) * tr_tl(level)              + &
                    & raytracing_tl%pathsat(level,iprof) * tr(level) 

    predictors_tl % co2(4,level,iprof)= 2* tr_tl(level) * predictors % co2(3,level,iprof)           + &
                    & raytracing_tl%pathsat(level,iprof)      *tr(level)**2 

    predictors_tl % co2(5,level,iprof)= tr_tl(level)

    predictors_tl % co2(6,level,iprof)= raytracing_tl%pathsat(level,iprof) 

    predictors_tl % co2(7,level,iprof)= raytracing%pathsat(level,iprof)*twr_tl(level)               + &
                    & raytracing_tl%pathsat(level,iprof)*twr(level) 

    predictors_tl % co2(8,level,iprof)= 2*raytracing%pathsat(level,iprof)                       * &
                    & SQRT(predictors % co2(8,level,iprof))*co2w_tl(level)                  + &
                    & 2*co2w(level)*SQRT(predictors % co2(8,level,iprof))                   * &
                    & raytracing_tl%pathsat(level,iprof) 

    predictors_tl % co2(9,level,iprof)= 3*twr(level)**2*twr_tl(level)
 

    predictors_tl % co2(10,level,iprof)= raytracing%pathsat(level,iprof)                        * &
                    & SQRT(predictors % co2(5,level,iprof))*twr_tl(level)                   + &
                    & 0.5*predictors % co2(7,level,iprof)*tr_tl(level)                      / &
                    & SQRT(predictors % co2(5,level,iprof))                             + &
                    & raytracing_tl%pathsat(level,iprof)*twr(level)*tr(level)**0.5 


    predictors_tl % co2(11,level,iprof)=raytracing_tl%pathsat(level,iprof)*0.5*co2r(level)          / &
                    & SQRT(predictors % co2(1,level,iprof))                             + &
                    & co2r_tl(level)*0.5*raytracing%pathsat(level,iprof)                    / &
                    & SQRT(predictors % co2(1,level,iprof)) 

    predictors_tl % co2(12,level,iprof)=tr_tl(level)*3*tr(level)**2

    predictors_tl % co2(13,level,iprof)=raytracing_tl%pathsat(level,iprof)*tr(level)**3             + &
                    & tr_tl(level)*3*tr(level)**2*raytracing%pathsat(level,iprof) 

    predictors_tl % co2(14,level,iprof)=raytracing_tl%pathsat(level,iprof)*tr(level)**2*twr(level)**3   * &
                    & 0.5/SQRT(raytracing%pathsat(level,iprof))                         + &
                    & tr_tl(level)*2*tr(level)                                        * &
                    & twr(level)**3*SQRT(raytracing%pathsat(level,iprof))                   + &
                    & twr_tl(level)*3*twr(level)**2                                   * &
                    & tr(level)**2*raytracing%pathsat(level,iprof)**0.5 

    predictors_tl % co2(15,level,iprof)=tr_tl(level)*2*SQRT(predictors % co2(15,level,iprof))*twr(level)+ &
                    & twr_tl(level)*2*SQRT(predictors % co2(15,level,iprof))*tr(level) 
   End Do
  Endif


  !5.7 n2o            transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
  Do level = 1, prof(1) % nlevels
    predictors_tl % n2o(1,level,iprof)= raytracing%pathsat(level,iprof)* n2or_tl(level)              + &
                    & raytracing_tl%pathsat(level,iprof)     * n2or(level) 

    predictors_tl % n2o(2,level,iprof)= 0.5 * raytracing%pathsat(level,iprof) * n2or_tl(level)       / &
                    & predictors % n2o(2,level,iprof)                                    + &
                    & 0.5*raytracing_tl%pathsat(level,iprof)*n2or(level)/predictors % n2o(2,level,iprof) 

    predictors_tl % n2o(3,level,iprof)= predictors % n2o(1,level,iprof) * dt_tl(level)               + &
                    & raytracing%pathsat(level,iprof)    * n2or_tl(level) * dt(level)            + &
                    & raytracing_tl%pathsat(level,iprof)     *n2or(level)*dt(level) 

    predictors_tl % n2o(4,level,iprof)= 2 * predictors % n2o(1,level,iprof) * n2or_tl(level)         * &
                    & raytracing%pathsat(level,iprof)                                    + &
                    & 2 * predictors % n2o(1,level,iprof) * n2or(level)                      * &
                    & raytracing_tl%pathsat(level,iprof) 

    predictors_tl % n2o(5,level,iprof)= n2or(level)  * dt_tl(level) + n2or_tl(level)  *dt(level)

    predictors_tl % n2o(6,level,iprof)= raytracing%pathsat(level,iprof) * n2or_tl(level) * 0.25      / &
                    & predictors % n2o(6,level,iprof)**3                                 + &
                    & raytracing_tl%pathsat(level,iprof)*n2or(level)*0.25                    / &
                    & predictors % n2o(6,level,iprof)**3 

    predictors_tl % n2o(7,level,iprof)= raytracing%pathsat(level,iprof) * n2ow_tl(level)             + &
                    & raytracing_tl%pathsat(level,iprof)        * n2ow(level) 

    predictors_tl % n2o(8,level,iprof)= raytracing%pathsat(level,iprof)  * n2owr_tl(level)           + &
                    & raytracing_tl%pathsat(level,iprof)        * n2owr(level) 

    predictors_tl % n2o(9,level,iprof)= n2owr_tl(level)

    predictors_tl % n2o(10,level,iprof)= 1.5_JPRB*predictors % n2o(2,level,iprof)*n2or_tl(level)/n2ow(level) - &
                    & predictors % n2o(2,level,iprof)**3                                 * &
                    & n2ow_tl(level)/(raytracing%pathsat(level,iprof)*n2ow(level)**2)            + &
                    & 0.5_JPRB*n2or(level)**1.5_JPRB*raytracing_tl%pathsat(level,iprof)      / &
                    & (raytracing%pathsat(level,iprof)**0.5_JPRB*n2ow(level)) 


    predictors_tl % n2o(11,level,iprof)=raytracing_tl%pathsat(level,iprof)*2*predictors % n2o(8,level,iprof)*&
                    & n2owr(level)                                                 + &
                    & n2owr_tl(level)*2*predictors % n2o(8,level,iprof)*raytracing%pathsat(level,iprof) 

    predictors_tl % n2o(12,level,iprof)=raytracing_tl%pathsat(level,iprof)*3                     * &
                    & predictors % n2o(8,level,iprof)**2*n2owr(level)                        + &
                    & n2owr_tl(level)*3*predictors % n2o(8,level,iprof)**2*raytracing%pathsat(level,iprof) 

    predictors_tl % n2o(13,level,iprof)=raytracing_tl%pathsat(level,iprof)*2                     * &
                    & raytracing%pathsat(level,iprof)*n2owr(level)*dt(level)                     + &
                    & n2owr_tl(level)*raytracing%pathsat(level,iprof)**2*dt(level)               + &
                    & dt_tl(level)*raytracing%pathsat(level,iprof)**2  *n2owr(level) 
   End Do
  Endif



  !5.8 co             transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
  Do level = 1, prof(1) % nlevels
    predictors_tl % co(1,level,iprof)= raytracing%pathsat(level,iprof) * cor_tl(level)               + &
                    & raytracing_tl%pathsat(level,iprof)        * cor(level) 
    predictors_tl % co(2,level,iprof)= 0.5*raytracing%pathsat(level,iprof)*cor_tl(level)             / &
                    & predictors % co(2,level,iprof)                                     + &
                    & 0.5*raytracing_tl%pathsat(level,iprof)  * cor(level)/predictors % co(2,level,iprof) 
    predictors_tl % co(3,level,iprof)= predictors % co(1,level,iprof)  * dt_tl(level)                + &
                    & dt(level)*raytracing%pathsat(level,iprof)*cor_tl(level)                    + &
                    & raytracing_tl%pathsat(level,iprof) *cor(level)*dt(level) 
    predictors_tl % co(4,level,iprof)= 2*predictors % co(1,level,iprof)* cor_tl(level)               * &
                    & raytracing%pathsat(level,iprof)                                    + &
                    & 2*predictors % co(1,level,iprof)* cor(level)*raytracing_tl%pathsat(level,iprof) 
    predictors_tl % co(5,level,iprof)= predictors % co(2,level,iprof)  * dt_tl(level)                + &
                    & 0.5*dt(level)* raytracing%pathsat(level,iprof)*cor_tl(level)               / &
                    & predictors % co(2,level,iprof)                                     + &
                    & 0.5*dt(level)* raytracing_tl%pathsat(level,iprof)*cor(level)               / &
                    & predictors % co(2,level,iprof)  
    predictors_tl % co(6,level,iprof)= raytracing%pathsat(level,iprof) * cor_tl(level) *0.25         / &
                    & predictors % co(6,level,iprof)**3                                  + &
                    & raytracing_tl%pathsat(level,iprof)        * cor(level) *0.25           / &
                    & predictors % co(6,level,iprof)**3  


    predictors_tl % co(7,level,iprof)=ABS(dt(level))*(raytracing%pathsat(level,iprof)*cor_tl(level)*dt(level)+ &
                    & predictors % co(1,level,iprof)*2*dt_tl(level)                          + &
                    & raytracing_tl%pathsat(level,iprof)*cor(level)*dt(level)) 

    predictors_tl % co(8,level,iprof)= (2*predictors % co(1,level,iprof)*cor_tl(level)/cow(level))       - &
                    & predictors % co(8,level,iprof)*cow_tl(level)/cow(level)                    + &
                    & raytracing_tl%pathsat(level,iprof) *cor(level)**2/cow(level) 
    predictors_tl % co(9,level,iprof)= 1.5*predictors % co(2,level,iprof)*cor_tl(level)/cow(level)       - &
                    & predictors % co(2,level,iprof)**3*cow_tl(level)/(raytracing%pathsat(level,iprof) * &
                    & cow(level)**2)                                               + &
                    & 0.5*cor(level)**1.5*raytracing_tl%pathsat(level,iprof)                 / &
                    & (raytracing%pathsat(level,iprof)**0.5*cow(level)) 
    predictors_tl % co(10,level,iprof)= (2*predictors % co(1,level,iprof)*cor_tl(level)/cow(level)**0.5) - &
                    & 0.5*predictors % co(10,level,iprof)*cow_tl(level)/cow(level) + &
                    & raytracing_tl%pathsat(level,iprof) *cor(level)**2/SQRT(cow(level)) 
    predictors_tl % co(11,level,iprof)= (2*predictors % co(1,level,iprof)*cor_tl(level)/cow(level)**0.25)- &
                    & 0.25*predictors % co(11,level,iprof)*cow_tl(level)/cow(level)              + &
                    & raytracing_tl%pathsat(level,iprof) *cor(level)**2/cow(level)**0.25 

    predictors_tl % co(12,level,iprof)=raytracing%pathsat(level,iprof)*0.4*cowr_tl(level)            * &
                    & (raytracing%pathsat(level,iprof)*cowr(level))**(-0.6)                  + &
                    & cowr(level)*0.4*raytracing_tl%pathsat(level,iprof)                     * &
                    & (raytracing%pathsat(level,iprof)*cowr(level))**(-0.6) 
    predictors_tl % co(13,level,iprof)=raytracing%pathsat(level,iprof)*0.25*cowr_tl(level)           * &
                    & (raytracing%pathsat(level,iprof)*cowr(level))**(-0.75)                 + &
                    & cowr(level)*0.25*raytracing_tl%pathsat(level,iprof)                    * &
                    & (raytracing%pathsat(level,iprof)*cowr(level))**(-0.75) 
    End Do
 Endif


  !5.9 ch4            transmittance based on RTIASI
  !-------------------------------------------------
  !


  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
   Do level = 1, prof(1) % nlevels
   predictors_tl % ch4(1,level,iprof)= raytracing%pathsat(level,iprof) * ch4r_tl(level)             + &
                    & raytracing_tl%pathsat(level,iprof)       * ch4r(level) 
    predictors_tl % ch4(2,level,iprof)= 0.5*raytracing%pathsat(level,iprof) * ch4r_tl(level)         / &
                    & predictors % ch4(2,level,iprof)                                    + &
                    & 0.5*raytracing_tl%pathsat(level,iprof) * ch4r(level)/predictors % ch4(2,level,iprof) 
    predictors_tl % ch4(3,level,iprof)= predictors % ch4(1,level,iprof)* dt_tl(level)                + &
                    & raytracing%pathsat(level,iprof)   * ch4r_tl(level) * dt(level)             + &
                    & raytracing_tl%pathsat(level,iprof)    *ch4r(level)*dt(level) 
    predictors_tl % ch4(4,level,iprof)= 2         * predictors % ch4(1,level,iprof)              * &
                    & ch4r_tl(level) * raytracing%pathsat(level,iprof)                       + &
                    & 2               * predictors % ch4(1,level,iprof)                  * &
                    & ch4r(level) * raytracing_tl%pathsat(level,iprof) 
    predictors_tl % ch4(5,level,iprof)= ch4r(level) * dt_tl(level) + ch4r_tl(level)   *dt(level)
    predictors_tl % ch4(6,level,iprof) = raytracing%pathsat(level,iprof) * ch4r_tl(level) * 0.25     / &
                    & predictors % ch4(6,level,iprof)**3                                 + &
                    & raytracing_tl%pathsat(level,iprof)       * ch4r(level) * 0.25          / &
                    & predictors % ch4(6,level,iprof)**3 
    predictors_tl % ch4(7,level,iprof)= raytracing%pathsat(level,iprof) * ch4wr_tl(level)            + &
                    & raytracing_tl%pathsat(level,iprof)       * ch4wr(level) 
    predictors_tl % ch4(8,level,iprof) = ch4wr_tl(level)
    predictors_tl % ch4(9,level,iprof)= 2*predictors % ch4(10,level,iprof)*ch4w_tl(level)            * &
                    & raytracing%pathsat(level,iprof)                                    + &
                    & 2*predictors % ch4(10,level,iprof)*ch4w(level)*raytracing_tl%pathsat(level,iprof) 
    predictors_tl % ch4(10,level,iprof)= raytracing%pathsat(level,iprof)   * ch4w_tl(level)          + &
                    & raytracing_tl%pathsat(level,iprof)       * ch4w(level) 
    predictors_tl % ch4(11,level,iprof)= 1.5*predictors % ch4(2,level,iprof)*ch4r_tl(level)          / &
                    & ch4w(level)                                                  - &
                    & predictors % ch4(2,level,iprof)**3                                 * &
                    & ch4w_tl(level)/(raytracing%pathsat(level,iprof)*ch4w(level)**2)            + &
                    & 0.5*ch4r(level)**1.5*raytracing_tl%pathsat(level,iprof)                / &
                    & (raytracing%pathsat(level,iprof)**0.5*ch4w(level)) 
   End Do
  Endif

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_TL',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_setpredictors_9_tl
