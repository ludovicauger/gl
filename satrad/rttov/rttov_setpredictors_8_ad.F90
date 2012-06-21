!
Subroutine rttov_setpredictors_8_ad( &
     & prof,        &! in
     & prof_ad,     &! inout
     & geom,        &! in
     & coef,        &! in
     & predictors,  &! in
     & predictors_ad ) ! inout 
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
       & predictors_Type 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Type(profile_Type),    Intent(in)     :: prof
  Type(profile_Type),    Intent(inout)  :: prof_ad
  Type(rttov_coef),      Intent(in)     :: coef
  Type(geometry_Type),   Intent(in)     :: geom
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_ad 

  !local variables:
  Integer(Kind=jpim) :: level
  ! user profile
  Real(Kind=jprb) :: t(prof % nlevels)
  Real(Kind=jprb) :: w(prof % nlevels)
  Real(Kind=jprb) :: o(prof % nlevels)
  Real(Kind=jprb) :: co2(prof % nlevels)

  ! reference profile
  Real(Kind=jprb) :: tr(prof % nlevels)
  Real(Kind=jprb) :: wr(prof % nlevels)
  Real(Kind=jprb) :: wwr(prof % nlevels)
  Real(Kind=jprb) :: co2r(prof % nlevels)
  Real(Kind=jprb) :: twr(prof % nlevels)

  ! user - reference
  Real(Kind=jprb) :: dt(prof % nlevels)
  Real(Kind=jprb) :: dtabs(prof % nlevels)

  ! pressure weighted
  Real(Kind=jprb) :: tw(prof % nlevels)

  ! intermediate variables
  Real(Kind=jprb) :: sum1,sum2
  Real(Kind=jprb) :: deltac(prof %nlevels)
  Real(Kind=jprb) :: sum2_ww(prof %nlevels)
  Real(Kind=jprb) :: sum2_wwr(prof %nlevels)
  Real(Kind=jprb) :: sum2_ow(prof %nlevels)
  Real(Kind=jprb) :: sum2_twr(prof %nlevels)
  Real(Kind=jprb) :: sum2_co2w(prof %nlevels)
  Real(Kind=jprb) :: tr_sq(prof % nlevels)
  Real(Kind=jprb) :: tr_sqrt(prof % nlevels)
  Real(Kind=jprb) :: tr_4(prof % nlevels)

  ! AD variables
  Real(Kind=jprb) :: t_ad(prof % nlevels)
  Real(Kind=jprb) :: w_ad(prof % nlevels)
  Real(Kind=jprb) :: o_ad(prof % nlevels)
  Real(Kind=jprb) :: co2_ad(prof % nlevels)

  Real(Kind=jprb) :: tr_ad(prof % nlevels)
  Real(Kind=jprb) :: wr_ad(prof % nlevels)
  Real(Kind=jprb) :: or_ad(prof % nlevels)
  Real(Kind=jprb) :: wwr_ad(prof % nlevels)
  Real(Kind=jprb) :: co2r_ad(prof % nlevels)
  Real(Kind=jprb) :: twr_ad(prof % nlevels)

  Real(Kind=jprb) :: dt_ad(prof % nlevels)
  Real(Kind=jprb) :: dto_ad(prof % nlevels)

  Real(Kind=jprb) :: tw_ad(prof % nlevels)
  Real(Kind=jprb) :: ww_ad(prof % nlevels)
  Real(Kind=jprb) :: ow_ad(prof % nlevels)
  Real(Kind=jprb) :: co2w_ad(prof % nlevels)

  Real(Kind=jprb) :: sec_or_ad(prof %nlevels)
  Real(Kind=jprb) :: sec_wr_ad(prof %nlevels)
  Real(Kind=jprb) :: sec_wrwr_ad(prof %nlevels)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !-------------------------------------------------------------------------------
  ! Recompute Direct variables 
  !-------------------------------------------------------------------------------
  !1) Profile layer quantities
  !-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_AD',0,ZHOOK_HANDLE)
  t(1) = prof % t(1)
  t(2 : prof % nlevels ) = ( prof % t(1 : prof % nlevels-1) + &
          & prof % t(2 : prof % nlevels  ) ) / 2 

  w(1) = prof % q(1)
  w(2 : prof % nlevels ) = ( prof % q(1 : prof % nlevels-1) + &
          & prof % q(2 : prof % nlevels  ) ) / 2 

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     o(1) = prof % o3(1)
     o(2 : prof % nlevels ) = ( prof % o3(1 : prof % nlevels-1) + &
             & prof % o3(2 : prof % nlevels  ) ) / 2 
  Endif

  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
     co2(1) = prof % co2(1)
     co2(2 : prof % nlevels ) = ( prof % co2(1 : prof % nlevels-1) + &
             & prof % co2(2 : prof % nlevels  ) ) / 2  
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
  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
   co2r(:) = co2(:) / coef % co2star(:)
  Else
   co2r(:) = 1.
  Endif
  !-------------------------------------------------------------------
  ! 4. calculate profile / reference profile sums: tw wwr twr
  !--------------------------------------------------------------------
  tw(1) = 0.
  Do level = 2 , prof % nlevels
     tw( level ) = tw( level-1 ) + coef % dpp( level ) * tr ( level -1 )
  End Do
  sum1 = 0.
  sum2 = 0.
  Do level = 1, prof % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level )  *  t ( level ) 
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level )  * coef % tstar ( level )
     sum2_wwr ( level ) = sum2
     wwr(level) = sum1 / sum2
  End Do
  sum1 = 0.
  sum2 = 0.
  Do level = 1, prof % nlevels
     sum1 = sum1 + coef % dpp( level ) *      w       ( level ) 
     sum2 = sum2 + coef % dpp( level ) * coef % wstar ( level ) 
     sum2_ww( level ) = sum2
  End Do

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     sum1 = 0.
     sum2 = 0.
     Do level = 1, prof % nlevels
        sum1 = sum1 + coef % dpp( level ) *      o       ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % ostar ( level ) 
        sum2_ow( level ) = sum2
     End Do
  Endif

  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0.
     sum2 = 0.
     Do level = 1, prof % nlevels
        sum1 = sum1 + coef % dpp( level ) *     co2        ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % co2star ( level ) 
        sum2_co2w ( level ) = sum2
     End Do
     sum1 = 0.
     sum2 = 0.
     Do level = 1, prof % nlevels
        sum1 = sum1 + coef % dpp( level ) *     t        ( level ) 
        sum2 = sum2 + coef % dpp( level ) * coef % tstar ( level ) 
        sum2_twr ( level ) =  sum2
        twr( level ) = sum1 / sum2
     End Do
  Else
    twr(:) = 1.
  Endif
  !-------------------------------------------------------------------------
  ! Ajoint code
  !-------------------------------------------------------------------------
  w_ad(:)       = 0.
  wr_ad(:)      = 0.
  ww_ad(:)      = 0.
  wwr_ad(:)     = 0.
  sec_wr_ad(:)  = 0.
  sec_wrwr_ad(:)= 0.
  dt_ad(:)      = 0.
  t_ad(:)       = 0.
  tr_ad(:)      = 0.
  tw_ad(:)      = 0.
 
  !5.6 CO2
  !-------
  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
    co2r_ad(:)    = 0.
    co2w_ad(:)    = 0.
    twr_ad(:)     = 0.
    co2_ad(:)     = 0.
  !
    twr_ad(:) = twr_ad(:) + predictors_ad % co2(10,:) * geom%seczen * tr_sqrt(:)
    tr_ad(:) = tr_ad(:) + predictors_ad % co2(10,:) * 0.5 *  predictors % co2(7,:) / tr_sqrt(:)
    twr_ad(:) = twr_ad(:) + predictors_ad % co2(9,:) * 3 * geom%seczen * predictors % co2(9,:)  &
           & /  predictors % co2(7,:) 
    co2w_ad(:) = co2w_ad(:) + 2 * geom%seczen * predictors_ad % co2(8,:) * Sqrt(predictors % co2(8,:))
    twr_ad(:) = twr_ad(:) + predictors_ad % co2(7,:) * geom%seczen
    predictors_ad % co2(6,:) = 0.
    tr_ad(:) = tr_ad(:) + predictors_ad % co2(5,:)
    tr_ad(:) = tr_ad(:) + 2 * predictors_ad % co2(4,:) * predictors % co2(3,:)
    tr_ad(:) = tr_ad(:) + predictors_ad % co2(3,:) * geom%seczen
    tr_ad(:) = tr_ad(:) + 2 * predictors_ad % co2(2,:) * predictors % co2(5,:)
    co2r_ad(:) = co2r_ad(:) + predictors_ad % co2(1,:) * geom%seczen
  Endif
 
  !5.5 cloud
  !---------
  If ( prof % clw_Data .And. coef % id_sensor == sensor_id_mw ) Then
     deltac(:) = 0.1820 * 100.0 * coef % dp(:) / (4.3429 * gravity)

     prof_ad%clw(1:prof_ad % nlevels-1) = prof_ad%clw(1:prof_ad % nlevels-1) +&
           & 0.5 * predictors_ad % clw(2:prof_ad % nlevels) *&
           & deltac(2:prof_ad % nlevels) * geom%seczen 

     predictors_ad % clw(2:prof_ad % nlevels) = 0.5 *  predictors_ad % clw(2:prof_ad % nlevels) 

     prof_ad%clw(:) = prof_ad%clw(:)  + predictors_ad % clw(:) *&
           & deltac(:) * geom%seczen 

  Endif

  !5.4 ozone
  !---------
  If ( coef % nozone > 0 ) Then
     o_ad(:)      = 0.
     or_ad(:)     = 0.
     wr_ad(:)     = 0.
     ow_ad(:)     = 0.
     dto_ad(:)    = 0.
     sec_or_ad(:) = 0.

     ! One can pack all ow_ad lines in one longer statement
     ! same for sec_or_ad and dto_ad
     ow_ad(:) = ow_ad(:) + predictors_ad % ozone(11,:) *&
            & 2 * geom%seczen * predictors % ozone(10,:) 

     ow_ad(:) = ow_ad(:) + predictors_ad % ozone(10,:) * geom%seczen

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(9,:) *&
           & Sqrt(predictors % ozone(10,:)) 
     ow_ad(:)    = ow_ad(:)      + predictors_ad % ozone(9,:) *&
           & 0.5 * geom%seczen * predictors % ozone(1,:) &
              & / Sqrt(predictors % ozone(10,:)) 

     ow_ad(:) = ow_ad(:) + predictors_ad % ozone(8,:) *&
           & predictors % ozone(1,:)  
     or_ad(:) = or_ad(:) + predictors_ad % ozone(8,:) *&
           & predictors % ozone(10,:)  

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(7,:) *&
           & 1.5 * predictors % ozone(2,:) / predictors % ozone(10,:) 
     ow_ad(:)     = ow_ad(:)     - predictors_ad % ozone(7,:) *&
           & geom%seczen * predictors % ozone(2,:)**3 / predictors % ozone(10,:)**2 


     or_ad(:) =  or_ad(:) + predictors_ad % ozone(6,:) *&
           & 2 * predictors % ozone(8,:) 
     ow_ad(:) = ow_ad(:)  + predictors_ad % ozone(6,:) *&
           & predictors % ozone(4,:) / geom%seczen 

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(5,:) *&
           & 0.5 * predictors % ozone(3,:) /&
               & ( predictors % ozone(1,:) *predictors % ozone(2,:)) 
     dto_ad(:) = dto_ad(:)       + predictors_ad % ozone(5,:) *&
           & predictors % ozone(2,:)  

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(4,:) *&
           & 2 * predictors % ozone(1,:)  

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(3,:) *&
           & predictors % ozone(3,:) / predictors % ozone(1,:) 
     dto_ad(:)    = dto_ad(:)    + predictors_ad % ozone(3,:) *&
           & predictors % ozone(1,:)  

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(2,:) *&
           & 0.5 / predictors % ozone(2,:)   

     sec_or_ad(:) = sec_or_ad(:) + predictors_ad % ozone(1,:)

     or_ad(:) = or_ad(:) + sec_or_ad(:) * geom%seczen

  Endif

  !5.3 Water Vapour Continuum based on RTIASI
  !------------------------------------------
  If ( coef % nwvcont > 0 ) Then
    sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % wvcont(4,:) / tr_sq(:)
    tr_ad(:) = tr_ad(:) - 2 * predictors_ad % wvcont(4,:)* &
           & predictors % watervapour(7,:) / (tr_sq(:) * tr(:)) 
    sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % wvcont(3,:) / tr(:)
    tr_ad(:) = tr_ad(:) - predictors_ad % wvcont(3,:) * &
           & predictors % watervapour(7,:) / tr_sq(:) 
    sec_wrwr_ad(:) = sec_wrwr_ad(:) + predictors_ad % wvcont(2,:) / tr_4(:)
    tr_ad(:) = tr_ad(:) - 4 * predictors_ad % wvcont(2,:) * &
           & predictors % wvcont(1,:) / tr_4(:) 
    sec_wrwr_ad(:) = sec_wrwr_ad(:) + predictors_ad % wvcont(1,:) / tr(:)
    tr_ad(:) = tr_ad(:) - predictors_ad % wvcont(1,:) * &
           & predictors % wvcont(1,:) / tr(:) 
  Endif
  !
  !5.2 water vapour based on RTIASI
  !--------------------------------
  wr_ad(:) = wr_ad(:) + 1.5 * predictors_ad % watervapour(12,:) *&
        & predictors % watervapour(5,:) / wwr(:) 

  wwr_ad(:) = wwr_ad(:) - predictors_ad % watervapour(12,:) *&
     & predictors % watervapour(5,:) * wr / (wwr(:) * wwr(:)) 

  wr_ad(:) = wr_ad(:) + 2 * predictors_ad % watervapour(11,:) *&
        & predictors % watervapour(7,:) / wwr(:) 

  wwr_ad(:) = wwr_ad(:) - predictors_ad % watervapour(11,:) *&
     & predictors % watervapour(1,:) / (geom%seczen * wwr(:) * wwr(:)) 

  dt_ad(:) = dt_ad(:) + predictors_ad % watervapour(10,:) *&
     & predictors % watervapour(5,:) 
     
  sec_wr_ad(:) = sec_wr_ad(:) + 0.5 * predictors_ad % watervapour(10,:) *&
        & dt(:) / predictors % watervapour(5,:)  
  ! NB can we sort this next one out?
  Do level = prof_ad % nlevels, 1 , -1
    If ( dt(level) >= 0. )Then
     sec_wr_ad(level) = sec_wr_ad(level) + predictors_ad % watervapour(9,level) *&
        & dt(level) * dt(level) 
     dt_ad(level) = dt_ad(level) + 2 * predictors_ad % watervapour(9,level) *&
        & predictors % watervapour(7,level) * dt(level) 
   Else
     sec_wr_ad(level) = sec_wr_ad(level) + predictors_ad % watervapour(9,level) *&
         & dt(level) * dtabs(level) 
     dt_ad(level) = dt_ad(level) + predictors_ad % watervapour(9,level) *&
        & predictors % watervapour(7,level) * dtabs(level) 
     dt_ad(level) = dt_ad(level) - predictors_ad % watervapour(9,level) *&
        & predictors % watervapour(7,level) * dt(level) 
   Endif  
  End Do
 
  sec_wr_ad(:) = sec_wr_ad(:) + 3 * predictors_ad % watervapour(8,:) *&
         & predictors % watervapour(1,:) 

  sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % watervapour(7,:)

  sec_wr_ad(:) = sec_wr_ad(:) + 0.25 * predictors_ad % watervapour(6,:) /&
        & predictors % watervapour(6,:)**3 
 
  sec_wr_ad(:) = sec_wr_ad(:) + 0.5 * predictors_ad % watervapour(5,:) /&
        & predictors % watervapour(5,:) 

  dt_ad(:) = dt_ad(:) + predictors_ad % watervapour(4,:) *&
     & predictors % watervapour(7,:) 
   
  sec_wr_ad(:) = sec_wr_ad(:) + predictors_ad % watervapour(4,:) * dt(:)

  ww_ad(:) = ww_ad(:) + 2 * predictors_ad % watervapour(3,:) * &
        & geom%seczen * predictors % watervapour(2,:) 

  ww_ad(:) = ww_ad(:) + predictors_ad % watervapour(2,:) * geom%seczen 

  sec_wr_ad(:) = sec_wr_ad(:) + 2 * predictors_ad % watervapour(1,:) * &
         & predictors % watervapour(7,:) 

  sec_wr_ad(:) = sec_wr_ad(:) + sec_wrwr_ad(:)* wr(:) 
  wr_ad(:) = wr_ad(:) + sec_wrwr_ad(:) * predictors % watervapour(7,:)
  wr_ad(:) = wr_ad(:) + sec_wr_ad(:) * geom % seczen

  !5.1 mixed gases 
  !---------------
 
  
  ! X10
  tw_ad(2:prof_ad % nlevels) = tw_ad(2:prof_ad % nlevels) +&
        & predictors_ad % mixedgas(10,2:prof_ad % nlevels) *&
         & 0.25 * geom % seczen_sq &
        & / predictors % mixedgas(10,2:prof_ad % nlevels)**3 
  ! X9
  ! X8
  tw_ad(:) = tw_ad(:) + predictors_ad % mixedgas(8,:) *&
        & geom % seczen / predictors % mixedgas(5,:) 
  tr_ad(:) = tr_ad(:) - predictors_ad % mixedgas(8,:) *&
        & predictors % mixedgas(7,:) / predictors % mixedgas(6,:) 
  ! X7
  tw_ad(:) = tw_ad(:) + predictors_ad % mixedgas(7,:) *&
         & geom % seczen 
  ! X6
  tr_ad(:) = tr_ad(:) + predictors_ad % mixedgas(6,:) *&
         & 2. * tr(:) 
  ! X5
  tr_ad(:) = tr_ad(:) + predictors_ad % mixedgas(5,:)
  ! X4
  tr_ad(:) = tr_ad(:) + predictors_ad % mixedgas(4,:) *&
        & 2. * predictors % mixedgas(3,:) 
  ! X3
  tr_ad(:) = tr_ad(:) + predictors_ad % mixedgas(3,:) *&
        & geom % seczen 
  ! X2
  ! X1
  !-------------------------------------------------------------------
  !   calc adjoint of profile/reference sums
  !-------------------------------------------------------------------
  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
     sum1 = 0.
     Do level = prof_ad % nlevels, 1 , -1
        sum1 = sum1 + co2w_ad(level) / sum2_co2w(level)
        co2_ad( level ) = co2_ad( level ) + sum1 * coef % dpp( level ) 
     End Do
     sum1 = 0.
     Do level = prof_ad % nlevels , 1, -1
        sum1 = sum1 + twr_ad(level) / sum2_twr(level)
        t_ad( level ) = t_ad( level ) + sum1 * coef % dpp( level ) 
     End Do
  Else
    t_ad(:) = 0.
    co2_ad(:) = 0.
  Endif
 !
  sum1 = 0.
  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     Do level = prof_ad % nlevels, 1, -1        
        sum1 = sum1 + ow_ad ( level ) / sum2_ow(level)
        o_ad( level ) = o_ad( level ) + sum1 * coef % dpp( level )
     End Do
  Else
     o_ad(:) = 0.
  Endif
 ! 
  sum1 = 0.
  Do level = prof_ad % nlevels, 1, -1
     sum1 = sum1 + wwr_ad ( level ) / sum2_wwr(level)
     w_ad( level ) = w_ad( level ) + sum1 * coef % dpp( level ) 
     t_ad( level ) = t_ad( level ) + sum1 * coef % dpp( level ) 
  End Do
 !
  sum1 = 0.
  Do level = prof_ad % nlevels, 1, -1
     sum1 = sum1 + ww_ad ( level ) / sum2_ww(level)
     w_ad( level ) = w_ad( level ) + sum1 * coef % dpp( level )
  End Do

  Do level = prof_ad % nlevels, 2, -1
     tw_ad( level-1 ) = tw_ad( level-1 ) + tw_ad( level ) 
     tr_ad( level-1 ) = tr_ad( level-1 ) + tw_ad( level ) *&
           & coef % dpp( level ) 
  End Do
  !-------------------------------------------------------------------
  !   calc adjoint of profile deviations
  !-------------------------------------------------------------------
  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
     co2_ad(:) = co2_ad(:) + co2r_ad(:) / coef % co2star(:)
  Endif

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     o_ad(:) = o_ad(:) + or_ad(:) / coef % ostar(:)
  Endif

  w_ad(:) = w_ad(:) + wr_ad(:) / coef % wstar(:)

  t_ad(:) = t_ad(:) + tr_ad(:) / coef % tstar(:)


  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     t_ad(:) = t_ad(:) + dto_ad(:)
  Endif

  t_ad(:) = t_ad(:) + dt_ad(:)
  !-------------------------------------------------------------------
  !   calc adjoint of profile layer means
  !-------------------------------------------------------------------
  If ( prof % co2_Data .And. coef % nco2 > 0 ) Then
     prof_ad % co2(1 : prof_ad % nlevels-1) = prof_ad % co2(1 : prof_ad % nlevels-1) +&
           & 0.5 *co2_ad(2 : prof_ad % nlevels ) 
     prof_ad % co2(2 : prof_ad % nlevels)   = prof_ad % co2(2 : prof_ad % nlevels) +&
           & 0.5 *co2_ad(2 : prof_ad % nlevels ) 
     prof_ad % co2(1) = prof_ad % co2(1) + co2_ad(1)
  Endif

  If ( prof % ozone_Data .And. coef % nozone > 0 ) Then
     prof_ad % o3(1 : prof_ad % nlevels-1) = prof_ad % o3(1 : prof_ad % nlevels-1) +&
           & 0.5 *o_ad(2 : prof_ad % nlevels ) 
     prof_ad % o3(2 : prof_ad % nlevels)   = prof_ad % o3(2 : prof_ad % nlevels) +&
           & 0.5 *o_ad(2 : prof_ad % nlevels ) 
     prof_ad % o3(1) = prof_ad % o3(1) + o_ad(1)
  Endif

  prof_ad % q(1 : prof_ad % nlevels-1) = prof_ad % q(1 : prof_ad % nlevels-1) +&
        & 0.5 *w_ad(2 : prof_ad % nlevels ) 
  prof_ad % q(2 : prof_ad % nlevels)   = prof_ad % q(2 : prof_ad % nlevels) +&
        & 0.5 *w_ad(2 : prof_ad % nlevels ) 
  prof_ad % q(1) = prof_ad % q(1) + w_ad(1)
   
  prof_ad % t(1 : prof_ad % nlevels-1) = prof_ad % t(1 : prof_ad % nlevels-1) +&
        & 0.5 *t_ad(2 : prof_ad % nlevels ) 
  prof_ad % t(2 : prof_ad % nlevels)   = prof_ad % t(2 : prof_ad % nlevels) +&
        & 0.5 *t_ad(2 : prof_ad % nlevels ) 
  prof_ad % t(1) = prof_ad % t(1) + t_ad(1)
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETPREDICTORS_8_AD',1,ZHOOK_HANDLE)

End Subroutine rttov_setpredictors_8_ad
