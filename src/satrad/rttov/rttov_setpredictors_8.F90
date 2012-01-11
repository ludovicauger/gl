!
Subroutine rttov_setpredictors_8( &
     & nprofiles,  &!in
     & prof,       &! in
     & geom,       &! in
     & coef,       &! in
     & aux,        &! in
     & predictors, &! out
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
  !  1.0   29/01/2003  Original - copy of RTTOV7 model (P Brunel)
  !  1.1   11/09/2003  Added predictors for wv line and continuum and CO2 (R Saunders)
  !  1.2   03/06/2004  Parkind parametrisation (P. Brunel)
  !  1.3   23/02/2005  Correction of Twr definition (P. Brunel)
  !  1.4   29/03/2005  Add end of header comment (J. Cameron)
  !  1.5   07/12/2005  Add surface humidity (R. Saunders)
  !  1.6   17/01/2006  Marco Matricardi (ECMWF):
  !           --       Introduced altitude dependent local zenith angle
  !  1.7   14/03/2007  Corrected CO2 profile logic+added raytracing  (R Saunders)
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
      & sensor_id_mw   ,&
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
  Type(profile_Type),    Intent(in)    :: prof(nprofiles)       ! profile
  Type(rttov_coef),      Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom(nprofiles)       ! geometry
  Type(predictors_Type), Intent(inout) :: predictors ! predictors
  Type(profile_aux) ,    Intent(in)    :: aux(nprofiles)        ! auxillary profiles info.
  Type(raytracing_Type), Intent(inout) :: raytracing ! 

!INTF

  !local variables:
  Integer(Kind=jpim) :: level, iprof
  Integer(Kind=jpim) :: iv2, iv3

  ! user profile
  Real(Kind=jprb) :: t(prof(1) % nlevels)
  Real(Kind=jprb) :: w(prof(1) % nlevels)
  Real(Kind=jprb) :: o(prof(1) % nlevels)
  Real(Kind=jprb) :: co2(prof(1) % nlevels)

  ! reference profile
  Real(Kind=Jprb) :: tr(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: or(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2r(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr(prof(1) % nlevels)

  ! user - reference
  Real(Kind=Jprb) :: dt(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto(prof(1) % nlevels)
  Real(Kind=Jprb) :: dtabs(prof(1) % nlevels)

  ! pressure weighted
  Real(Kind=Jprb) :: tw(prof(1) % nlevels)
  Real(Kind=Jprb) :: ww(prof(1) % nlevels)
  Real(Kind=Jprb) :: ow(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2w(prof(1) % nlevels)

  ! intermediate variables
  Real(Kind=Jprb) :: sum1,sum2
  Real(Kind=Jprb) :: deltac(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_or(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: tr_sq(prof(1) % nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !-------------------------------------------------------------------------------
  ! 1 profile layer quantities
  !-------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8',0_jpim,ZHOOK_HANDLE)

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

  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2(1) = prof(iprof) % co2(1)
     co2(2 : prof(1) % nlevels ) = ( prof(iprof) % co2(1 : prof(1) % nlevels-1) + &
             & prof(iprof) % co2(2 : prof(1) % nlevels  ) ) / 2._JPRB 
  Endif

  !------------------------------------------------------------------------------
  ! 2 calculate deviations from reference profile (layers)
  ! if no input O3 profile, set to reference value (dto =0)
  !-----------------------------------------------------------------------------
  dt(:)  = t(:) - coef % tstar(:)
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
  ! if no input O3 profile, set to reference value (or =1)
  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     or(:) = o(:) / coef % ostar(:)
  Else
     or(:) = 1._JPRB
  Endif
  ! if no input CO2 profile, set to reference value (co2r=1)
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
    co2r(:) = co2(:) / coef % co2star(:)
  Else
    co2r(:) = 1._JPRB
  Endif
  !------------------------------------------------------------------------------
  ! 4 calculate profile / reference profile sums: tw ww ow co2w twr
  !------------------------------------------------------------------------------
  tw(1) = 0._JPRB
  Do level = 2 , prof(1) % nlevels
     tw( level ) = tw( level-1 ) + coef % dpp( level ) * tr ( level -1 )
  End Do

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

  ! if no input co2 profile, set to reference value (co2w=1 and twr=1)
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     Do level = 1, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2        ( level )
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level )
        co2w ( level ) = sum1 / sum2
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     twr ( 1 ) = 1._JPRB
     Do level = 2, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t        ( level-1 )
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level-1 )
        twr ( level ) = sum1 / sum2
     End Do
  Else
    co2w(:) = 1._JPRB
    twr(:) = 1._JPRB
  Endif

  !5) set predictors for RTTOV-8 options
  !--

  !5.1 mixed gases
  !---
  tr_sq(:) = tr(:) * tr(:)
  predictors % mixedgas(1,:,iprof)  = raytracing % pathsat(:,iprof)
  predictors % mixedgas(2,:,iprof)  = raytracing % pathsat(:,iprof) * raytracing % pathsat(:,iprof)
  predictors % mixedgas(3,:,iprof)  = raytracing % pathsat(:,iprof) * tr(:)
  predictors % mixedgas(4,:,iprof)  = raytracing % pathsat(:,iprof) * tr_sq(:)
  predictors % mixedgas(5,:,iprof)  = tr(:)
  predictors % mixedgas(6,:,iprof)  = tr_sq(:)
  predictors % mixedgas(7,:,iprof)  = raytracing % pathsat(:,iprof) * tw(:)
  predictors % mixedgas(8,:,iprof)  = raytracing % pathsat(:,iprof) * tw(:) / tr(:)
  predictors % mixedgas(9,:,iprof)  = raytracing % pathsat(:,iprof)**0.5_JPRB
  predictors % mixedgas(10,:,iprof) = raytracing % pathsat(:,iprof)**0.5_JPRB * tw(:)**0.25_JPRB

  !5.2 water vapour line transmittance based on RTIASI but with pred 9 removed
  !----------------

  sec_wr(:)   = raytracing%pathsat(:,iprof)* wr(:)
  sec_wrwr(:) = sec_wr(:)            * wr(:)

  !predictors % watervapour(:,:,iprof) = 0._JPRB

  predictors % watervapour(1,:,iprof)  = sec_wr(:) * sec_wr(:)
  predictors % watervapour(2,:,iprof)  = raytracing%pathsat(:,iprof) * ww(:)
  predictors % watervapour(3,:,iprof)  = ( raytracing%pathsat(:,iprof) * ww(:) )**2
  predictors % watervapour(4,:,iprof)  = sec_wr(:) * dt(:)
  predictors % watervapour(5,:,iprof)  = Sqrt( sec_wr(:) )
  predictors % watervapour(6,:,iprof)  = sec_wr(:)**0.25_JPRB
  predictors % watervapour(7,:,iprof)  = sec_wr(:)
  predictors % watervapour(8,:,iprof)  = sec_wr(:)**3
  predictors % watervapour(9,:,iprof)  = sec_wr(:) * dt(:) * dtabs(:)
  predictors % watervapour(10,:,iprof) = Sqrt(sec_wr(:)) * dt(:)
  predictors % watervapour(11,:,iprof) = sec_wrwr(:) / wwr(:)
  predictors % watervapour(12,:,iprof) = Sqrt(raytracing%pathsat(:,iprof)) * wr(:)**1.5_JPRB / wwr(:)

  !5.3 water vapour continuum transmittance based on RTIASI
  !----------------
  !
  If ( coef % nwvcont > 0 ) Then
    !predictors % wvcont(:,:,iprof)  = 0._JPRB
    predictors % wvcont(1,:,iprof)  = sec_wrwr(:) / tr(:)
    predictors % wvcont(2,:,iprof)  = sec_wrwr(:)  / (tr_sq(:)*tr_sq(:))
    predictors % wvcont(3,:,iprof)  = sec_wr(:) / tr(:)
    predictors % wvcont(4,:,iprof)  = sec_wr(:) / tr_sq(:)
  Endif

  !5.4 ozone
  !---------

  ! if no input O3 profile, variables or, ow and dto have been set
  ! to the reference profile values (1, 1, 0)
  If ( coef % nozone > 0 ) Then
     sec_or(:) = or(:)*raytracing%pathsat(:,iprof)
     predictors % ozone(1,:,iprof)  = sec_or(:)
     predictors % ozone(2,:,iprof)  = Sqrt( sec_or(:) )
     predictors % ozone(3,:,iprof)  = sec_or(:) * dto(:)
     predictors % ozone(4,:,iprof)  = sec_or(:) * sec_or(:)
     predictors % ozone(5,:,iprof)  = Sqrt(sec_or(:)) * dto(:)
     predictors % ozone(6,:,iprof)  = sec_or(:) * or(:) * ow (:)
     predictors % ozone(7,:,iprof)  = Sqrt( sec_or(:) ) * or(:) / ow(:)
     predictors % ozone(8,:,iprof)  = sec_or(:) * ow(:)
     predictors % ozone(9,:,iprof)  = sec_or(:) * Sqrt( raytracing%pathsat(:,iprof) * ow(:) )
     predictors % ozone(10,:,iprof) = raytracing%pathsat(:,iprof) * ow(:)
     predictors % ozone(11,:,iprof) = raytracing%pathsat(:,iprof) * ow(:) * raytracing%pathsat(:,iprof) * ow(:)
 Endif


  !5.5 cloud
  !---------
  If ( prof(iprof) % clw_Data .And. coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820_JPRB * 100.0_JPRB * coef % dp(:) / (4.3429_JPRB * gravity)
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
  If (  coef % nco2 > 0 ) Then
     predictors % co2(1,:,iprof)    = raytracing%pathsat(:,iprof) * co2r(:)
     predictors % co2(2,:,iprof)    = tr_sq(:)
     predictors % co2(3,:,iprof)    = raytracing%pathsat(:,iprof) * tr(:)
     predictors % co2(4,:,iprof)    = raytracing%pathsat(:,iprof) * tr_sq(:)
     predictors % co2(5,:,iprof)    = tr(:)
     predictors % co2(6,:,iprof)    = raytracing%pathsat(:,iprof)
     predictors % co2(7,:,iprof)    = raytracing%pathsat(:,iprof) * twr(:)
     predictors % co2(8,:,iprof)    = (raytracing%pathsat(:,iprof) * co2w(:))**2
     predictors % co2(9,:,iprof)    = twr(:) * twr(:) * twr(:)
     predictors % co2(10,:,iprof)   = raytracing%pathsat(:,iprof) * twr(:) * Sqrt(tr(:))
  Endif

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_setpredictors_8
