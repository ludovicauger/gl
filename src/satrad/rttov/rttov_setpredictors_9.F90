!
Subroutine rttov_setpredictors_9( &
     & nprofiles,  &!in
      & prof,       &! in
      & geom,       &! in
      & coef,       &! in
      & predictors, &
      & raytracing ) ! out  
  ! Description
  ! RTTOV-8 Model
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
  !           --       New routine based on rttov_setpredictors.F90.
  !           --       Variable trace gases CO2, N2O,CO and CH4
  !           --       introduced for IASI and AIRS.
  !           --       Altitude dependent local zenith angle also
  !           --       introduced.
  !  1.1   22/08/2007  Optimised (D Salmond)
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
       & gravity        ,&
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
  Integer(Kind=jpim),    intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)    :: prof(nprofiles)       ! profile
  Type(rttov_coef),      Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom(nprofiles)       ! geometry
  Type(predictors_Type), Intent(inout) :: predictors ! predictors
  Type(raytracing_Type), Intent(inout) :: raytracing ! 

!INTF

  !local variables:
  Integer(Kind=jpim) :: level, iprof

  ! user profile
  Real(Kind=jprb) :: t(prof(1) % nlevels)
  Real(Kind=jprb) :: w(prof(1) % nlevels)
  Real(Kind=jprb) :: o(prof(1) % nlevels)
  Real(Kind=jprb) :: co2(prof(1) % nlevels)
  Real(Kind=jprb) :: n2o(prof(1) % nlevels)  
  Real(Kind=jprb) :: co(prof(1) % nlevels)
  Real(Kind=jprb) :: ch4(prof(1) % nlevels)

  ! reference profile
  Real(Kind=Jprb) :: tr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tro(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: or(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2r(prof(1) % nlevels)
  Real(Kind=Jprb) :: cor(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4r(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2or(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuw(prof(1) % nlevels)
  Real(Kind=Jprb) :: tuwr(prof(1) % nlevels)

  ! user - reference
  Real(Kind=Jprb) :: dt(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto(prof(1) % nlevels)

  ! pressure weighted
  Real(Kind=Jprb) :: tw(prof(1) % nlevels)
  Real(Kind=Jprb) :: ww(prof(1) % nlevels)
  Real(Kind=Jprb) :: ow(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2w(prof(1) % nlevels)
  Real(Kind=Jprb) :: cow(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2ow(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4w(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: n2owr(prof(1) % nlevels)
  Real(Kind=Jprb) :: cowr(prof(1) % nlevels)
  Real(Kind=Jprb) :: ch4wr(prof(1) % nlevels)

  ! intermediate variables
  integer :: i,j
  Real(Kind=Jprb) :: sum1,sum2,sum3,sum4
  Real(Kind=Jprb) :: deltac(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_or(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sq(prof(1) % nlevels)
  Real(Kind=Jprb) :: ray_path(prof(1) % nlevels)
  Real(Kind=Jprb) :: ray_path_sqrt(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr_r
  Real(Kind=Jprb) :: ztemp
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !------------------------------------------------------------------------------
  ! 1 profile layer quantities
  !------------------------------------------------------------------------------


!-Temperature--------------------------------------------------------------------


  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9',0_jpim,ZHOOK_HANDLE)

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

  !------------------------------------------------------------------------------
  ! 2 calculate deviations from reference profile (layers)
  ! if no input O3 profile, set to reference value (dto =0)
  !-----------------------------------------------------------------------------
  dt(:)    = t(:) - coef % tstar(:)

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     dto(:) = t(:) - coef % to3star(:)
  Else
     dto(:) = 0._JPRB
  Endif

  !------------------------------------------------------------------------------
  ! 3 calculate (profile / reference profile) ratios; tr wr or co2r
  !------------------------------------------------------------------------------
  tr(:) = t(:) / coef % tstar(:)
  wr(:) = w(:) / coef % wstar(:)


!-Ozone--------------------------------------------------------------------------

  ! if no input O3 profile, set to reference value (or =1)
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     or(:) = o(:) / coef % ostar(:)
     tro(:)= t(:) / coef % to3star(:)
  Else
     or(:) = 1._JPRB
     tro(:)= 1._JPRB
  Endif

!-CO2----------------------------------------------------------------------------

  ! if no input CO2 profile, set to reference value (co2r=1)
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    co2r(:) = co2(:) / coef % co2star(:)
  Else
    co2r(:) = 1._JPRB
  Endif

!-N2O---------------------------------------------------------------------------

  ! if no input N2O profile, set to reference value (n2or=1)
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
    n2or(:) = n2o(:) / coef % n2ostar(:)
  Else
    n2or(:) = 1._JPRB
  Endif

!-CO----------------------------------------------------------------------------

  ! if no input CO profile, set to reference value (cor=1)
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
    cor(:) = co(:) / coef % costar(:)
  Else
    cor(:) = 1._JPRB
  Endif

!-CH4---------------------------------------------------------------------------

  ! if no input CH4 profile, set to reference value (ch4r=1)
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
    ch4r(:) = ch4(:) / coef % ch4star(:)
  Else
    ch4r(:) = 1._JPRB
  Endif

  !------------------------------------------------------------------------------
  ! 4 calculate profile / reference profile sums: tw ww ow co2w twr
  !------------------------------------------------------------------------------

!-Temperature-------------------------------------------------------------------

  tw(1) = 0._JPRB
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

  If (   prof(iprof) % co2_Data .And. coef % nco2 > 0.OR.                               &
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
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     sum3 = sum3 + coef % dpp( level ) *      w       ( level )  *  t ( level )
     sum4 = sum4 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     ww  ( level ) = sum1 / sum2
     wwr ( level ) = sum3 / sum4
  End Do


!-O3-----------------------------------------------------------------------------

  ! if no input O3 profile, set to reference value (ow =1)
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

  ! if no input co2 profile, set to reference value (co2w=1)
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
        co2w ( level ) = sum1 / sum2
     End Do
  Else
    co2w(:) = 1._JPRB
  Endif

!-N2O---------------------------------------------------------------------------

  ! if no input n2o profile, set to reference value (n2ow=1)
  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     sum3 = 0._JPRB
     sum4 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        sum3 = sum3 + coef % dpp( level ) *      n2o       ( level )  *  t ( level ) 
        sum4 = sum4 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level ) 
        n2ow  ( level ) = sum1 / sum2
        n2owr ( level ) = sum3 / sum4
     End Do
  Else
    n2ow (:) = 1._JPRB
    n2owr(:) = 1._JPRB
  Endif

!-CO----------------------------------------------------------------------------

  ! if no input co profile, set to reference value (cow=1 )
  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     sum3 = 0._JPRB
     sum4 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        sum3 = sum3 + coef % dpp( level ) *      co       ( level )  *  t ( level ) 
        sum4 = sum4 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level ) 
        cow  ( level ) = sum1 / sum2
        cowr ( level ) = sum3 / sum4
     End Do
  Else
    cow(:)  = 1._JPRB
    cowr(:) = 1._JPRB
  Endif

!-CH4---------------------------------------------------------------------------

  ! if no input ch4 profile, set to reference value (ch4w=1 )
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     sum3 = 0._JPRB
     sum4 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     ch4        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        sum3 = sum3 + coef % dpp( level ) *      ch4       ( level )  *  t ( level ) 
        sum4 = sum4 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level ) 
        ch4w  ( level ) = sum1 / sum2
        ch4wr ( level ) = sum3 / sum4
     End Do
  Else
    ch4w (:) = 1._JPRB
    ch4wr(:) = 1._JPRB
  Endif

  !5) set predictors for RTTOV-8 options
  !--
  Do level = 1, prof(1) % nlevels
    ray_path (level) = raytracing % pathsat(level,iprof)
    ray_path_sqrt(level) = SQRT(ray_path(level))

  !5.1 mixed gases
  !---
    tr_sq(level) = tr(level) * tr(level)

    predictors % mixedgas(1,level,iprof)  = ray_path(level)
    predictors % mixedgas(2,level,iprof)  = ray_path(level) * ray_path(level)
    predictors % mixedgas(3,level,iprof)  = ray_path(level) * tr(level)
    predictors % mixedgas(4,level,iprof)  = ray_path(level) * tr_sq(level)
    predictors % mixedgas(5,level,iprof)  = tr(level)
    predictors % mixedgas(6,level,iprof)  = tr_sq(level)
    predictors % mixedgas(7,level,iprof)  = ray_path(level) *tuw(level)
    predictors % mixedgas(8,level,iprof)  = ray_path(level) *tuwr(level)
    
    predictors % mixedgas(9,level,iprof)  = ray_path(level)*tr(level)**3
    predictors % mixedgas(10,level,iprof) = ray_path(level)*SQRT(ray_path(level)*tr(level))


  !5.2 water vapour line transmittance based on RTIASI but with pred 9 removed
  !----------------

    sec_wr(level)   = ray_path(level)* wr(level)
    sec_wrwr(level) = sec_wr(level)  * wr(level)
    wwr_r = 1.0_JPRB/wwr(level)
  !predictors % watervapour(level,level,iprof) = 0._JPRB

    predictors % watervapour(1,level,iprof)  = sec_wr(level) * sec_wr(level)
    predictors % watervapour(2,level,iprof)  = ray_path(level) * ww(level)
    predictors % watervapour(3,level,iprof)  = ( ray_path(level) * ww(level) )**2
    predictors % watervapour(4,level,iprof)  = sec_wr(level) * dt(level)
    predictors % watervapour(5,level,iprof)  = Sqrt( sec_wr(level) )
    predictors % watervapour(6,level,iprof)  = sec_wr(level)**0.25_JPRB
    predictors % watervapour(7,level,iprof)  = sec_wr(level)
    predictors % watervapour(8,level,iprof)  = sec_wr(level)**3
    predictors % watervapour(9,level,iprof)  = sec_wr(level)**4
    predictors % watervapour(10,level,iprof) = sec_wr(level) * dt(level) * abs(dt(level))
    predictors % watervapour(11,level,iprof) = Sqrt(sec_wr(level)) * dt(level)
    predictors % watervapour(12,level,iprof) = sec_wrwr(level) * wwr_r
    predictors % watervapour(13,level,iprof) = ray_path_sqrt(level) * wr(level)**1.5_JPRB * wwr_r

    predictors % watervapour(14,level,iprof) = (ray_path(level) * ww(level))**1.5
    predictors % watervapour(15,level,iprof) = sec_wr(level)**1.5
    predictors % watervapour(16,level,iprof) = (ray_path(level) * ww(level))**1.25
    predictors % watervapour(17,level,iprof) = SQRT(sec_wr(level))*wr(level)
    predictors % watervapour(18,level,iprof) = sec_wr(level)**1.5*dt(level)
    predictors % watervapour(19,level,iprof) = ray_path(level)  *wr(level)**2 / ww(level)
  End Do


  !5.3 water vapour continuum transmittance based on RTIASI
  !----------------
  !
  If ( coef % nwvcont > 0 ) Then
    !predictors % wvcont(:,:,iprof)  = 0._JPRB
    Do level = 1, prof(1) % nlevels
      ztemp=1.0_JPRB/tr(level)
      predictors % wvcont(1,level,iprof)  = sec_wrwr(level) *ztemp
      predictors % wvcont(3,level,iprof)  = sec_wr(level) *ztemp
      ztemp=1.0_JPRB/tr_sq(level)
      predictors % wvcont(2,level,iprof)  = sec_wrwr(level)  *ztemp*ztemp
      predictors % wvcont(4,level,iprof)  = sec_wr(level) *ztemp
    End Do


  Endif

  !5.4 ozone
  !---------

  ! if no input O3 profile, variables or, ow and dto have been set
  ! to the reference profile values (1, 1, 0)
  If ( coef % nozone > 0 ) Then
     Do level = 1, prof(1) % nlevels
       sec_or(level) = or(level)*ray_path(level)
       predictors % ozone(1,level,iprof)  = sec_or(level)
       predictors % ozone(2,level,iprof)  = Sqrt( sec_or(level) )
       predictors % ozone(3,level,iprof)  = sec_or(level) * dto(level)
       predictors % ozone(4,level,iprof)  = sec_or(level) * sec_or(level)
       predictors % ozone(5,level,iprof)  = Sqrt(sec_or(level)) * dto(level)
       predictors % ozone(6,level,iprof)  = sec_or(level) * or(level) * ow (level)
       ztemp=1.0_JPRB/ow(level)
       predictors % ozone(7,level,iprof)  = Sqrt( sec_or(level) ) * or(level) *ztemp
       predictors % ozone(8,level,iprof)  = sec_or(level) * ow(level)
       predictors % ozone(9,level,iprof)  = sec_or(level) * Sqrt( ray_path(level) * ow(level) )
       predictors % ozone(10,level,iprof) = ray_path(level) * ow(level)
       predictors % ozone(11,level,iprof) = ray_path(level) * ow(level) * ray_path(level) * ow(level)
       
       predictors % ozone(12,level,iprof) = sec_or(level)*ztemp
       predictors % ozone(13,level,iprof) = (ray_path(level)    *ow(level))**1.75
       predictors % ozone(14,level,iprof) = ray_path_sqrt(level)*ow(level)**2*dto(level)
       predictors % ozone(15,level,iprof) = ray_path(level)     *tro(level)**3
     End Do
  Endif


  !5.5 cloud
  !---------
  If ( prof(iprof) % clw_Data .And. coef % id_sensor == sensor_id_mw ) Then
     ztemp=1.0_JPRB/(4.3429_JPRB * gravity)
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:) *ztemp
     predictors % clw(:,iprof)         = deltac(:) * prof(iprof)%clw(:) * geom(iprof)%seczen
     predictors % clw(2:prof(1) % nlevels,iprof) =          &
             & 0.5_JPRB *                                 &
            & ( predictors % clw(2:prof(1) % nlevels,iprof) + &
             & deltac(2:prof(1) % nlevels) * prof(iprof)%clw(1:prof(1) % nlevels-1) * &
             & geom(iprof)%seczen )
     predictors % ncloud   = 1
  Endif

  !5.6 carbon diooxide transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( coef % nco2 > 0 ) Then
     Do level = 1, prof(1) % nlevels
       predictors % co2(1,level,iprof)    = ray_path(level) * co2r(level)
       predictors % co2(2,level,iprof)    = tr_sq(level)
       predictors % co2(3,level,iprof)    = ray_path(level) * tr(level)
       predictors % co2(4,level,iprof)    = ray_path(level) * tr_sq(level)
       predictors % co2(5,level,iprof)    = tr(level)
       predictors % co2(6,level,iprof)    = ray_path(level) 
       predictors % co2(7,level,iprof)    = ray_path(level) * twr(level)
       predictors % co2(8,level,iprof)    = (ray_path(level) * co2w(level))**2
       predictors % co2(9,level,iprof)    = twr(level) * twr(level) * twr(level)
       predictors % co2(10,level,iprof)   = ray_path(level) * twr(level) * Sqrt(tr(level))
       
       predictors % co2(11,level,iprof)   = SQRT(ray_path(level)     *co2r(level))
       predictors % co2(12,level,iprof)   = tr(level)**3
       predictors % co2(13,level,iprof)   = ray_path(level)*tr(level)**3 
       predictors % co2(14,level,iprof)   = ray_path_sqrt(level) *tr(level)**2*twr(level)**3
       predictors % co2(15,level,iprof)   = tr(level)**2*twr(level)**2
     End Do
  Endif


  !5.7 n2o             transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( coef % nn2o > 0 ) Then
     Do level = 1, prof(1) % nlevels

       predictors % n2o(1,level,iprof) =ray_path(level)     *n2or(level)
       predictors % n2o(2,level,iprof) =SQRT(ray_path(level)    *n2or(level))
       predictors % n2o(3,level,iprof) =ray_path(level)     *n2or(level)*dt(level)
       predictors % n2o(4,level,iprof) =(ray_path(level)    *n2or(level))**2
       predictors % n2o(5,level,iprof) =n2or(level) *dt(level)
       predictors % n2o(6,level,iprof) =(ray_path(level)    *n2or(level))**0.25_JPRB
       predictors % n2o(7,level,iprof) =ray_path(level)     *n2ow(level)
       predictors % n2o(8,level,iprof) =ray_path(level)     *n2owr(level)
       predictors % n2o(9,level,iprof) =n2owr(level)
       predictors % n2o(10,level,iprof) =SQRT(ray_path(level)    *n2or(level)) *n2or(level)/  &
        & n2ow(level) 

       predictors % n2o(11,level,iprof)=(ray_path(level)    *n2owr(level))**2
       predictors % n2o(12,level,iprof)=(ray_path(level)    *n2owr(level))**3
       predictors % n2o(13,level,iprof)=ray_path(level)**2  *n2owr(level)*dt(level)
     End Do
  
  endif

  !5.8 co              transmittance based on RTIASI
  !-------------------------------------------------

  If ( coef % nco > 0 ) Then
     Do level = 1, prof(1) % nlevels
       predictors % co(1,level,iprof)=ray_path(level) *cor(level)
       predictors % co(2,level,iprof)=SQRT(ray_path(level)*cor(level))
       predictors % co(3,level,iprof)=ray_path(level) *cor(level)*dt(level)
       predictors % co(4,level,iprof)=(ray_path(level)*cor(level))**2
       predictors % co(5,level,iprof)=SQRT(ray_path(level)*cor(level))*dt(level)
       predictors % co(6,level,iprof)=(ray_path(level)*cor(level))**0.25
       predictors % co(7,level,iprof)=ray_path(level) *cor(level)*dt(level)*ABS(dt(level))
       ztemp=1.0_JPRB/cow(level)
       predictors % co(8,level,iprof)=ray_path(level) *cor(level)**2*ztemp
       predictors % co(9,level,iprof)=SQRT(ray_path(level)*cor(level))*cor(level)*ztemp
       predictors % co(10,level,iprof)=ray_path(level) *cor(level)**2/SQRT(cow(level))
       predictors % co(11,level,iprof)=ray_path(level) *cor(level)**2/cow(level)**0.25
       predictors % co(12,level,iprof)=(ray_path(level)*cowr(level))**0.4
       predictors % co(13,level,iprof)=(ray_path(level)*cowr(level))**0.25
     End Do
  endif

  !

  !5.9 ch4             transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( coef % nch4 > 0 ) Then
     Do level = 1, prof(1) % nlevels
       predictors % ch4(1,level,iprof)=ray_path(level)    *ch4r(level)
       predictors % ch4(2,level,iprof)=SQRT(ray_path(level)   *ch4r(level))
       predictors % ch4(3,level,iprof)=ray_path(level)    *ch4r(level)*dt(level)
       predictors % ch4(4,level,iprof)=(ray_path(level)   *ch4r(level))**2
       predictors % ch4(5,level,iprof)=ch4r(level)*dt(level)
       predictors % ch4(6,level,iprof)=(ray_path(level)   *ch4r(level))**0.25
       predictors % ch4(7,level,iprof)=ray_path(level)    *ch4wr(level)
       predictors % ch4(8,level,iprof)=ch4wr(level)
       predictors % ch4(9,level,iprof)=(ray_path(level)   *ch4w(level))**2
       predictors % ch4(10,level,iprof)=ray_path(level)    *ch4w(level)
       predictors % ch4(11,level,iprof)=SQRT(ray_path(level)   *ch4r(level))*ch4r(level)/   &
                            & ch4w(level) 
     End Do
  endif

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_setpredictors_9
