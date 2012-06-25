!
Subroutine rttov_setpredictors_8_ad( &
     & nprofiles,  &!in
     & prof,        &! in
     & prof_ad,     &! inout
     & geom,        &! in
     & coef,        &! in
     & aux,        &! in
     & predictors,  &! in
     & predictors_ad,  &! inout
     & raytracing,    &
     & raytracing_ad ) ! inout 
  ! 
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
  !  1.0   29/01/2003  Original - copy of RTTOV7 model (P Brunel)
  !                               as a template for RTTOV-8
  !  1.1   30/09/2003  Added predictors for wv line and continuum and CO2 (R Saunders)
  !  1.2   03/06/2004  Parkind parametrisation, correction of w_ad, t_ad calculation
  !                    simplify AD relatted to predictor 9 for WVL (P. Brunel)
  !  1.3   23/02/2005  Correction of Twr definition (P. Brunel)
  !  1.4   29/03/2005  Add end of header comment (J. Cameron)
  !  1.5   07/12/2005  Add surface humidity (R. Saunders)
  !  1.6   03/03/2006  Marco Matricardi (ECMWF):
  !           --       Introduced altitude dependent local zenith angle
  !  1.7   14/03/2007  Corrected CO2 profile logic (R Saunders)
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
  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(inout)  :: prof_ad(nprofiles)
  Type(rttov_coef),      Intent(in)     :: coef
  Type(geometry_Type),   Intent(in)     :: geom(nprofiles)
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_ad
  Type(raytracing_type), Intent(in)     :: raytracing
  Type(raytracing_type), Intent(inout)  :: raytracing_ad
  Type(profile_aux) ,    Intent(in)     :: aux(nprofiles)        ! auxillary profiles info.

!INTF

  !local variables:
  Integer(Kind=jpim) :: level, iprof
  Integer(Kind=jpim) :: iv2, iv3

  ! user profile
  Real(Kind=Jprb) :: t(prof(1) % nlevels)
  Real(Kind=Jprb) :: w(prof(1) % nlevels)
  Real(Kind=Jprb) :: o(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2(prof(1) % nlevels)

  ! reference profile
  Real(Kind=Jprb) :: tr(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr(prof(1) % nlevels)
  Real(Kind=Jprb) :: or(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr(prof(1) % nlevels)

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
  Real(Kind=Jprb) :: sum2_ww(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_wwr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_ow(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_twr(prof(1) % nlevels)
  Real(Kind=Jprb) :: sum2_co2w(prof(1) % nlevels)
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

  Real(Kind=Jprb) :: tr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: wr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: or_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: wwr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2r_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: twr_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: dt_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: dto_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: tw_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ww_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: ow_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: co2w_ad(prof(1) % nlevels)

  Real(Kind=Jprb) :: sec_or_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wr_ad(prof(1) % nlevels)
  Real(Kind=Jprb) :: sec_wrwr_ad(prof(1) % nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !- End of header --------------------------------------------------------

  !-------------------------------------------------------------------------------
  ! Recompute Direct variables
  !-------------------------------------------------------------------------------
  !1) Profile layer quantities
  !-------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_AD',0_jpim,ZHOOK_HANDLE)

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
      w(iv2) = (prof(iprof) % s2m % q  + prof(iprof) % q(iv3)) / 2._jprb  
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
    or(:) = o(:) / coef % ostar(:)
  else
    or(:) = 1._JPRB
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
     End Do
     sum1 = 0._JPRB
     sum2 = 0._JPRB
     sum2_twr ( 1 ) =  0._JPRB
     Do level = 2, prof(1) % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t        ( level-1 )
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level-1 )
        sum2_twr ( level ) =  sum2
     End Do
  Else
    sum2_co2w( :) =  0._JPRB
    sum2_twr( :)  =  0._JPRB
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
  t_ad(:)       = 0._JPRB
  tr_ad(:)      = 0._JPRB
  tw_ad(:)      = 0._JPRB

  !5.6 CO2
  !-------
  If (  coef % nco2 > 0 ) Then
    co2r_ad(:)    = 0._JPRB
    co2w_ad(:)    = 0._JPRB
    twr_ad(:)     = 0._JPRB
    co2_ad(:)     = 0._JPRB
  !
    twr_ad(:) = twr_ad(:) + predictors_ad % co2(10,:,iprof) * raytracing%pathsat(:,iprof) * tr_sqrt(:)
    tr_ad(:) = tr_ad(:) + predictors_ad % co2(10,:,iprof) * 0.5_JPRB *  predictors % co2(7,:,iprof) / tr_sqrt(:)
    twr_ad(:) = twr_ad(:) + predictors_ad % co2(9,:,iprof) * 3 * raytracing%pathsat(:,iprof) * predictors % co2(9,:,iprof) &
           & /  predictors % co2(7,:,iprof) 
    co2w_ad(:) = co2w_ad(:) + 2 * raytracing%pathsat(:,iprof) * predictors_ad % co2(8,:,iprof) &
               & * Sqrt(predictors % co2(8,:,iprof))
    twr_ad(:) = twr_ad(:) + predictors_ad % co2(7,:,iprof) * raytracing%pathsat(:,iprof)
    predictors_ad % co2(6,:,iprof) = 0._JPRB
    tr_ad(:) = tr_ad(:) + predictors_ad % co2(5,:,iprof)
    tr_ad(:) = tr_ad(:) + 2 * predictors_ad % co2(4,:,iprof) * predictors % co2(3,:,iprof)
    tr_ad(:) = tr_ad(:) + predictors_ad % co2(3,:,iprof) * raytracing%pathsat(:,iprof)
    tr_ad(:) = tr_ad(:) + 2 * predictors_ad % co2(2,:,iprof) * predictors % co2(5,:,iprof)
    co2r_ad(:) = co2r_ad(:) + predictors_ad % co2(1,:,iprof) * raytracing%pathsat(:,iprof)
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
    tr_ad(:) = tr_ad(:) - 2._JPRB * predictors_ad % wvcont(4,:,iprof)* &
           & predictors % watervapour(7,:,iprof) / (tr_sq(:) * tr(:)) 
    sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % wvcont(3,:,iprof) / tr(:)
    tr_ad(:) = tr_ad(:) - predictors_ad % wvcont(3,:,iprof) * &
           & predictors % watervapour(7,:,iprof) / tr_sq(:) 
    sec_wrwr_ad(:) = sec_wrwr_ad(:) + predictors_ad % wvcont(2,:,iprof) / tr_4(:)
    tr_ad(:) = tr_ad(:) - 4._JPRB * predictors_ad % wvcont(2,:,iprof) * &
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
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(12,:,iprof)*  &
                 & 0.5_JPRB/Sqrt(raytracing%pathsat(:,iprof))*(wr(:)**1.5_JPRB / wwr(:)) 
  wr_ad(:)=wr_ad(:)+predictors_ad % watervapour(12,:,iprof)*sqrt(raytracing%pathsat(:,iprof))*1.5_JPRB*wr(:)**0.5/ wwr(:)
  wwr_ad(:)=wwr_ad(:)-predictors_ad % watervapour(12,:,iprof)*sqrt(raytracing%pathsat(:,iprof))*wr(:)**1.5_JPRB / wwr(:)**2
  sec_wrwr_ad(:)=sec_wrwr_ad(:)+predictors_ad % watervapour(11,:,iprof)/wwr(:)
  wwr_ad(:)=wwr_ad(:)-predictors_ad % watervapour(11,:,iprof)*sec_wrwr(:)/wwr(:)**2
  dt_ad(:) = dt_ad(:) + predictors_ad % watervapour(10,:,iprof) *&
      & predictors % watervapour(5,:,iprof)  
  sec_wr_ad(:) = sec_wr_ad(:) + 0.5_JPRB * predictors_ad % watervapour(10,:,iprof) *&
         & dt(:) / predictors % watervapour(5,:,iprof)  
  sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % watervapour(9,:,iprof) * dtabs(:) * dt(:)
  dt_ad(:) = dt_ad(:) + 2 * predictors_ad % watervapour(9,:,iprof) *&
                            & predictors % watervapour(7,:,iprof) * dtabs(:)  
  sec_wr_ad(:) = sec_wr_ad(:) + 3._JPRB * predictors_ad % watervapour(8,:,iprof) *&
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
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(3,:,iprof)*2 &
                                 &* predictors % watervapour(2,:,iprof) *ww(:)
  ww_ad(:)=ww_ad(:)+predictors_ad % watervapour(2,:,iprof)*raytracing%pathsat(:,iprof)
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+predictors_ad % watervapour(2,:,iprof)*ww(:)
  sec_wr_ad(:) = sec_wr_ad(:) + 2._JPRB * predictors_ad % watervapour(1,:,iprof) * &
          & predictors % watervapour(7,:,iprof)  
  sec_wr_ad(:)=sec_wr_ad(:)+sec_wrwr_ad(:)*wr(:)
  wr_ad(:)=wr_ad(:)+sec_wrwr_ad(:)*predictors%watervapour(7,:,iprof)
  wr_ad(:)=wr_ad(:)+ sec_wr_ad(:)*raytracing%pathsat(:,iprof)
  raytracing_ad%pathsat(:,iprof)=raytracing_ad%pathsat(:,iprof)+sec_wr_ad(:)*wr(:)

  !5.1 mixed gases
  !---------------
 ! X10
  raytracing_ad % pathsat(2:prof(1) % nlevels, iprof)=raytracing_ad % pathsat(2:prof(1) % nlevels, iprof)+ &
               & predictors_ad % mixedgas(10,2:prof(1) % nlevels,iprof)*0.5_JPRB   *tw(2:prof(1) % nlevels)**0.25_JPRB        / &
                                           & predictors % mixedgas(9,2:prof(1) % nlevels,iprof) 
  tw_ad(2:prof(1) % nlevels)=tw_ad(2:prof(1) % nlevels)+predictors_ad % mixedgas(10,2:prof(1) % nlevels,iprof)  * &
                  & 0.25_JPRB*predictors % mixedgas(9,2:prof(1) % nlevels,iprof)            / &
                                           & tw(2:prof(1) % nlevels)**0.75 
  ! X9
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(9,:,iprof)&
                                   &*0.5_JPRB   /predictors % mixedgas(9,:,iprof)
  ! X8
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(8,:,iprof)*tw(:)/tr(:)
  tw_ad(:)=tw_ad(:)+predictors_ad % mixedgas(8,:,iprof)*raytracing % pathsat(:,iprof)  /tr(:)
  tr_ad(:)=tr_ad(:)-predictors_ad % mixedgas(8,:,iprof)*tw(:)*raytracing % pathsat(:,iprof)/tr(:)**2._JPRB

  ! X7
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(7,:,iprof)*tw(:)
  tw_ad(:)=tw_ad(:)+predictors_ad % mixedgas(7,:,iprof)*raytracing % pathsat(:,iprof)
  ! X6
  tr_ad(:) = tr_ad(:)   + predictors_ad % mixedgas(6,:,iprof)*2*predictors % mixedgas(5,:,iprof)

  ! X5
  tr_ad(:) = tr_ad(:)     + predictors_ad % mixedgas(5,:,iprof) 
  ! X4
  tr_ad(:) = tr_ad(:)   + predictors_ad % mixedgas(4,:,iprof)*2*predictors % mixedgas(3,:,iprof) 
  raytracing_ad % pathsat(:,iprof)= raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(4,:,iprof)&
                                   &*predictors % mixedgas(5,:,iprof)**2
  ! X3
  tr_ad(:) = tr_ad(:)    + predictors_ad % mixedgas(3,:,iprof)*raytracing % pathsat(:,iprof)
  raytracing_ad % pathsat(:,iprof) = raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(3,:,iprof)*tr(:)
  ! X2
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+&
                                   &predictors_ad % mixedgas(2,:,iprof)*2*raytracing % pathsat(:,iprof)
  ! X1
  raytracing_ad % pathsat(:,iprof)=raytracing_ad % pathsat(:,iprof)+predictors_ad % mixedgas(1,:,iprof)

  !-------------------------------------------------------------------
  !   calc adjoint of profile/reference sums
  !-------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels, 1 , -1
        sum1 = sum1 + co2w_ad(level) / sum2_co2w(level)
        co2_ad( level ) = co2_ad( level ) + sum1 * coef % dpp( level )
     End Do
     sum1 = 0._JPRB
     Do level = prof(1) % nlevels , 2, -1
        sum1 = sum1 + twr_ad(level) / sum2_twr(level)
        t_ad( level-1 ) = t_ad( level-1 ) + sum1 * coef % dpp( level )
     End Do
  Else
    t_ad(:) = 0._JPRB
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

  Do level = prof(1) % nlevels, 2, -1
     tw_ad( level-1 ) = tw_ad( level-1 ) + tw_ad( level )
     tr_ad( level-1 ) = tr_ad( level-1 ) + tw_ad( level ) *&
           & coef % dpp( level ) 
  End Do
  !-------------------------------------------------------------------
  !   calc adjoint of profile deviations
  !-------------------------------------------------------------------
  If ( prof(iprof) % co2_Data .And. coef % nco2 > 0 ) Then
     co2_ad(:) = co2_ad(:) + co2r_ad(:) / coef % co2star(:)
  Endif

  If ( prof(iprof) % ozone_Data .And. coef % nozone > 0 ) Then
     o_ad(:) = o_ad(:) + or_ad(:) / coef % ostar(:)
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

  ! include adjoint surface humidity
  If ( use_q2m )Then
    prof_ad(iprof) % s2m % q = prof_ad(iprof) % s2m % q + 0.5_JPRB *w_ad(iv2)
    prof_ad(iprof) % q(iv3) = prof_ad(iprof) % q(iv3) + 0.5_JPRB *w_ad(iv2)
    prof_ad(iprof) % q(1 : iv3-1) = prof_ad(iprof) % q(1 : iv3-1) +&
         & 0.5_JPRB *w_ad(2 : iv3 ) 
    prof_ad(iprof) % q(2 : iv3)   = prof_ad(iprof) % q(2 : iv3) +&
         & 0.5_JPRB *w_ad(2 : iv3 ) 
  Else
    prof_ad(iprof) % q(1 : prof(1) % nlevels-1) = prof_ad(iprof) % q(1 : prof(1) % nlevels-1) +&
         & 0.5_JPRB *w_ad(2 : prof(1) % nlevels ) 
    prof_ad(iprof) % q(2 : prof(1) % nlevels)   = prof_ad(iprof) % q(2 : prof(1) % nlevels) +&
         & 0.5_JPRB *w_ad(2 : prof(1) % nlevels ) 
  Endif
  prof_ad(iprof) % q(1) = prof_ad(iprof) % q(1) + w_ad(1)

  prof_ad(iprof) % t(1 : prof(1) % nlevels-1) = prof_ad(iprof) % t(1 : prof(1) % nlevels-1) +&
        & 0.5_JPRB *t_ad(2 : prof(1) % nlevels ) 
  prof_ad(iprof) % t(2 : prof(1) % nlevels)   = prof_ad(iprof) % t(2 : prof(1) % nlevels) +&
        & 0.5_JPRB *t_ad(2 : prof(1) % nlevels ) 
  prof_ad(iprof) % t(1) = prof_ad(iprof) % t(1) + t_ad(1)

End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_AD',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_setpredictors_8_ad
