!
Subroutine rttov_setpredictors_9_solar( &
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
USE PARKIND1  ,ONLY : JPRB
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
  Real(Kind=Jprb) :: dtabs(prof(1) % nlevels)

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
  integer :: i
  Real(Kind=Jprb) :: sum1,sum2
  Real(Kind=Jprb) :: deltac(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_or(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sq(prof(1) % nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !------------------------------------------------------------------------------
  ! 1 profile layer quantities
  !------------------------------------------------------------------------------


!-Temperature--------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_SOLAR',0_jpim,ZHOOK_HANDLE)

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

  !------------------------------------------------------------------------------
  ! 2 calculate deviations from reference profile (layers)
  ! if no input O3 profile, set to reference value (dto =0)
  !-----------------------------------------------------------------------------
  dt(:)    = t(:) - coef % tstar(:)
  dtabs(:) = Abs(dt(:))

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
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )
     ww ( level ) = sum1 / sum2
  End Do
  sum1 = 0._JPRB
  sum2 = 0._JPRB
  Do level = 1, prof(1) % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )  *  t ( level )
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     wwr ( level ) = sum1 / sum2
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
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     n2o        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )
        n2ow ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      n2o       ( level )  *  t ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % n2ostar ( level )  * coef % tstar ( level ) 
        n2owr ( level ) = sum1 / sum2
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
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )
        cow ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      co       ( level )  *  t ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % costar ( level )  * coef % tstar ( level ) 
        cowr ( level ) = sum1 / sum2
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
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     ch4        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )
        ch4w ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *      ch4       ( level )  *  t ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % ch4star ( level )  * coef % tstar ( level ) 
        ch4wr ( level ) = sum1 / sum2
     End Do
  Else
    ch4w (:) = 1._JPRB
    ch4wr(:) = 1._JPRB
  Endif

  !5) set predictors for RTTOV-8 options
  !--

  raytracing%patheff(:,iprof)=raytracing%pathsat(:,iprof)+raytracing%pathsun(:,iprof)

  !5.1 mixed gases
  !---
  tr_sq(:) = tr(:) * tr(:)


  predictors % mixedgas_sun(1,:,iprof)  = raytracing % patheff(:,iprof)
  predictors % mixedgas_sun(2,:,iprof)  = raytracing % patheff(:,iprof) * raytracing % patheff(:,iprof)
  predictors % mixedgas_sun(3,:,iprof)  = raytracing % patheff(:,iprof) * tr(:)
  predictors % mixedgas_sun(4,:,iprof)  = raytracing % patheff(:,iprof) * tr_sq(:)
  predictors % mixedgas_sun(5,:,iprof)  = tr(:)
  predictors % mixedgas_sun(6,:,iprof)  = tr_sq(:)
  predictors % mixedgas_sun(7,:,iprof)  = raytracing % patheff(:,iprof)*tuw(:)
  predictors % mixedgas_sun(8,:,iprof)  = raytracing % patheff(:,iprof)*tuwr(:)

  predictors % mixedgas_sun(9,:,iprof)  = raytracing % patheff(:,iprof)*tr(:)**3
  predictors % mixedgas_sun(10,:,iprof) = raytracing % patheff(:,iprof)*(raytracing % patheff(:,iprof)*tr(:))**0.5


  !5.2 water vapour line transmittance based on RTIASI but with pred 9 removed
  !----------------

  sec_wr(:)   = raytracing%patheff(:,iprof)* wr(:)
  sec_wrwr(:) = sec_wr(:)            * wr(:)

  !predictors % watervapour_sun(:,:,iprof) = 0._JPRB

  predictors % watervapour_sun(1,:,iprof)  = sec_wr(:) * sec_wr(:)
  predictors % watervapour_sun(2,:,iprof)  = raytracing%patheff(:,iprof) * ww(:)
  predictors % watervapour_sun(3,:,iprof)  = ( raytracing%patheff(:,iprof) * ww(:) )**2
  predictors % watervapour_sun(4,:,iprof)  = sec_wr(:) * dt(:)
  predictors % watervapour_sun(5,:,iprof)  = Sqrt( sec_wr(:) )
  predictors % watervapour_sun(6,:,iprof)  = sec_wr(:)**0.25_JPRB
  predictors % watervapour_sun(7,:,iprof)  = sec_wr(:)
  predictors % watervapour_sun(8,:,iprof)  = (raytracing%patheff(:,iprof) * ww(:))**1.5
  predictors % watervapour_sun(9,:,iprof)  = sec_wr(:)**1.5
  predictors % watervapour_sun(10,:,iprof) = sec_wr(:) * dt(:) * dtabs(:)
  predictors % watervapour_sun(11,:,iprof) = Sqrt(sec_wr(:)) * dt(:)
  predictors % watervapour_sun(12,:,iprof) = (raytracing%patheff(:,iprof) * ww(:))**1.25
  predictors % watervapour_sun(13,:,iprof) = sec_wr(:)**0.5*wr(:)
  predictors % watervapour_sun(14,:,iprof) = sec_wr(:)**1.5*dt(:)
  predictors % watervapour_sun(15,:,iprof) = raytracing%patheff(:,iprof)  *wr(:)**2 / ww(:)

 




  !5.3 water vapour continuum transmittance based on RTIASI
  !----------------
  !
  If ( coef % nwvcont > 0 ) Then
    !predictors % wvcont_sun(:,:,iprof)  = 0._JPRB

    predictors % wvcont_sun(1,:,iprof)  = sec_wrwr(:) / tr(:)
    predictors % wvcont_sun(2,:,iprof)  = sec_wrwr(:)  / (tr_sq(:)*tr_sq(:))
    predictors % wvcont_sun(3,:,iprof)  = sec_wr(:) / tr(:)
    predictors % wvcont_sun(4,:,iprof)  = sec_wr(:) / tr_sq(:)


  Endif

  !5.4 ozone
  !---------

  ! if no input O3 profile, variables or, ow and dto have been set
  ! to the reference profile values (1, 1, 0)
  If ( coef % nozone > 0 ) Then
     sec_or(:) = or(:)*raytracing%patheff(:,iprof)
     predictors % ozone_sun(1,:,iprof)  = sec_or(:)
     predictors % ozone_sun(2,:,iprof)  = Sqrt( sec_or(:) )
     predictors % ozone_sun(3,:,iprof)  = sec_or(:)/ow (:)
     predictors % ozone_sun(4,:,iprof)  = sec_or(:) * sec_or(:)
     predictors % ozone_sun(5,:,iprof)  = Sqrt(sec_or(:)) * dto(:)
     predictors % ozone_sun(6,:,iprof)  = sec_or(:) * or(:) * ow (:)
     predictors % ozone_sun(7,:,iprof)  = Sqrt( sec_or(:) ) * or(:) / ow(:)
     predictors % ozone_sun(8,:,iprof)  = (raytracing%patheff(:,iprof)    *ow(:))**1.75
     predictors % ozone_sun(9,:,iprof)  = sec_or(:) * Sqrt( raytracing%patheff(:,iprof) * ow(:) )
     predictors % ozone_sun(10,:,iprof) = raytracing%patheff(:,iprof) * ow(:)
     predictors % ozone_sun(11,:,iprof) = raytracing%patheff(:,iprof) * ow(:) * raytracing%patheff(:,iprof) * ow(:)
     predictors % ozone_sun(12,:,iprof) = raytracing%patheff(:,iprof)**0.5*ow(:)**2*dto(:)
     predictors % ozone_sun(13,:,iprof) = raytracing%patheff(:,iprof)     *tro(:)**3


  Endif



  !5.5 carbon diooxide transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     predictors % co2_sun(1,:,iprof)    = raytracing%patheff(:,iprof) * co2r(:)
     predictors % co2_sun(2,:,iprof)    = tr_sq(:)
     predictors % co2_sun(3,:,iprof)    = raytracing%patheff(:,iprof) * tr(:)
     predictors % co2_sun(4,:,iprof)    = raytracing%patheff(:,iprof) * tr_sq(:)
     predictors % co2_sun(5,:,iprof)    = tr(:)
     predictors % co2_sun(6,:,iprof)    = raytracing%patheff(:,iprof) * twr(:)
     predictors % co2_sun(7,:,iprof)    = (raytracing%patheff(:,iprof) * co2w(:))**2
     predictors % co2_sun(8,:,iprof)    = raytracing%patheff(:,iprof) * cor(:) 
     predictors % co2_sun(9,:,iprof)    = raytracing%patheff(:,iprof) * twr(:) * Sqrt(tr(:))

     predictors % co2_sun(10,:,iprof)   = (raytracing%patheff(:,iprof)     *co2r(:))**0.5
     predictors % co2_sun(11,:,iprof)   = tr(:)**3
     predictors % co2_sun(12,:,iprof)   = raytracing%patheff(:,iprof)*tr(:)**3 
     predictors % co2_sun(13,:,iprof)   = raytracing%patheff(:,iprof)**0.5 *tr(:)**2*twr(:)**3
     predictors % co2_sun(14,:,iprof)   = tr(:)**2*twr(:)**2
  Endif


  !5.6 n2o             transmittance based on RTIASI
  !-------------------------------------------------
  !

  If ( prof(iprof) % n2o_Data .And. coef % nn2o > 0 ) Then

     predictors % n2o_sun(1,:,iprof) =raytracing%patheff(:,iprof)   *n2or(:)
     predictors % n2o_sun(2,:,iprof) =(raytracing%patheff(:,iprof)  *n2or(:))**0.5_JPRB
     predictors % n2o_sun(3,:,iprof) =raytracing%patheff(:,iprof)   *n2or(:)*dt(:)
     predictors % n2o_sun(4,:,iprof) =(raytracing%patheff(:,iprof)  *n2or(:))**2
     predictors % n2o_sun(5,:,iprof) =n2or(:) *dt(:)
     predictors % n2o_sun(6,:,iprof) =(raytracing%patheff(:,iprof)  *n2or(:))**0.25_JPRB
     predictors % n2o_sun(7,:,iprof) =raytracing%patheff(:,iprof)   *n2ow(:)
     predictors % n2o_sun(8,:,iprof) =raytracing%patheff(:,iprof)   *n2owr(:)
     predictors % n2o_sun(9,:,iprof) =(raytracing%patheff(:,iprof)  *n2owr(:))**2
     predictors % n2o_sun(10,:,iprof)=(raytracing%patheff(:,iprof)  *n2or(:))**0.5_JPRB*n2or(:)/&
                                & n2ow(:) 
     predictors % n2o_sun(11,:,iprof)=(raytracing%patheff(:,iprof)  *n2owr(:))**3
     predictors % n2o_sun(12,:,iprof)=raytracing%patheff(:,iprof)**2*n2owr(:)*dt(:)
  
  endif

  !5.7 co              transmittance based on RTIASI
  !-------------------------------------------------

  If ( prof(iprof) % co_Data .And. coef % nco > 0 ) Then
     predictors % co_sun(1,:,iprof) =raytracing%patheff(:,iprof) *cor(:)
     predictors % co_sun(2,:,iprof) =(raytracing%patheff(:,iprof)*cor(:))**0.5
     predictors % co_sun(3,:,iprof) =raytracing%patheff(:,iprof) *cor(:)*dt(:)
     predictors % co_sun(4,:,iprof) =(raytracing%patheff(:,iprof)*cor(:))**2
     predictors % co_sun(5,:,iprof) =(raytracing%patheff(:,iprof)*cor(:))**0.5*dt(:)
     predictors % co_sun(6,:,iprof) =(raytracing%patheff(:,iprof)*cor(:))**0.25
     predictors % co_sun(7,:,iprof) =raytracing%patheff(:,iprof) *cor(:)*dt(:)*ABS(dt(:))
     predictors % co_sun(8,:,iprof) =raytracing%patheff(:,iprof) *cor(:)**2/cow(:)
     predictors % co_sun(9,:,iprof) =(raytracing%patheff(:,iprof)*cor(:))**0.5*cor(:)/          &
                               & cow(:) 
     predictors % co_sun(10,:,iprof)=raytracing%patheff(:,iprof) *cor(:)**2/SQRT(cow(:))
     predictors % co_sun(11,:,iprof)=(raytracing%patheff(:,iprof)*cowr(:))**0.4
     predictors % co_sun(12,:,iprof)=(raytracing%patheff(:,iprof)*cowr(:))**0.25
  endif

  !

  !5.8 ch4             transmittance based on RTIASI
  !-------------------------------------------------
  !
  If ( prof(iprof) % ch4_Data .And. coef % nch4 > 0 ) Then
      predictors % ch4_sun(1,:,iprof) =raytracing%patheff(:,iprof)    *ch4r(:)
      predictors % ch4_sun(2,:,iprof) =(raytracing%patheff(:,iprof)   *ch4r(:))**0.5
      predictors % ch4_sun(3,:,iprof) =raytracing%patheff(:,iprof)    *ch4r(:)*dt(:)
      predictors % ch4_sun(4,:,iprof) =(raytracing%patheff(:,iprof)   *ch4r(:))**2
      predictors % ch4_sun(5,:,iprof) =ch4r(:)*dt(:)
      predictors % ch4_sun(6,:,iprof) =(raytracing%patheff(:,iprof)   *ch4r(:))**0.25
      predictors % ch4_sun(7,:,iprof) =raytracing%patheff(:,iprof)    *ch4wr(:)
      predictors % ch4_sun(8,:,iprof) =ch4wr(:)
      predictors % ch4_sun(9,:,iprof) =(raytracing%patheff(:,iprof)   *ch4w(:))**2
      predictors % ch4_sun(10,:,iprof)=raytracing%patheff(:,iprof)    *ch4w(:)
      predictors % ch4_sun(11,:,iprof)=(raytracing%patheff(:,iprof)   *ch4r(:))**0.5*ch4r(:)/   &
                                 & ch4w(:) 
  endif

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_9_SOLAR',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_setpredictors_9_solar
