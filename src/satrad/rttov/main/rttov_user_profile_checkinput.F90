!
Subroutine rttov_user_profile_checkinput( &
       & err,                &
       & opts,               &
       & coefs,              &
       & prof,               &
       & aer_opt_param,      &
       & cld_opt_param,      &
       & reg_limits_exceeded )
  ! Description:
  ! Check input profile/angles
  ! (i)  Are physically realistic
  ! (ii) Profile values are within the basis set used to
  !      generate the coefficients
  ! Unphysical values return a fatal error status
  ! Profile values outside the basis set return a warning status
  !
  ! Valid for one profile on any pressure levels
  ! profile levels are tested against the nearest higher pressure coefficient level
  !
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
  ! Method: Check input profiles with fixed limits specified
  !         in constants and coeff file.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       16/07/2010  P Brunel
  !  1.1       07/05/2013  Add warning for input ice cloud properties
  !                        outside limits (J. Vidot)   
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

!INTF_OFF
#include "throw.h"
!INTF_ON

  ! Imported Type Definitions:
  Use rttov_types, Only :      &
         & rttov_coefs       , &
         & rttov_options     , &
         & profile_Type      , &
         & rttov_opt_param

  Use parkind1, Only : jpim, jplm

!INTF_OFF
Use rttov_const, Only : &
    nsurftype,&
    surftype_sea,&
    surftype_land,&
    surftype_seaice,&
    nwatertype,&
    wcl_id_stco,&
    wcl_id_cucc,&
    wcl_id_cucp,&
    gas_id_watervapour,&
    gas_id_ozone,&
    gas_id_co2,&
    gas_id_co,&
    gas_id_ch4,&
    gas_id_n2o,&
    tmax,&
    tmin,&
    qmax,&
    qmin,&
    o3max,&
    o3min,&
    co2max,&
    co2min,&
    comax,&
    comin,&
    n2omax,&
    n2omin,&
    ch4max,&
    ch4min,&
    clwmax,&
    clwmin,&
    pmax,&
    pmin,&
    wmax,&
    zenmax,&
    zenmaxv9,&
    max_sol_zen,&
    ctpmax,&
    ctpmin,&
    bemax,&
    bemin,&
    dgmin_hex,&
    dgmax_hex,&
    dgmin_agg,&
    dgmax_agg,&
    iwcmin_hex,&
    iwcmax_hex,&
    iwcmin_agg,&
    iwcmax_agg,&
    nish,&
    nidg
Use yomhook, Only : &
    LHOOK,&
    DR_HOOK
Use parkind1, Only : &
    jprb
use mod_rttov_baran_icldata, Only : &
    baran_iwc_min,&
    baran_iwc_max,&
    baran_temp_min,&
    baran_temp_max
!INTF_ON

  Implicit None

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Type(rttov_options),             Intent(in) :: opts                  ! rttov options
  Type(rttov_coefs),               Intent(in) :: coefs                 ! coefficients
  Type(profile_Type),              Intent(in) :: prof                  ! input profiles
  Type(rttov_opt_param), Optional, Intent(in) :: aer_opt_param         ! aerosol optical parameters
  Type(rttov_opt_param), Optional, Intent(in) :: cld_opt_param         ! cloud optical parameters

  ! scalar arguments with intent(out):
  Integer(Kind=jpim),              Intent(out) :: err                  ! return code
  Logical(Kind=jplm),    Optional, Intent(out) :: reg_limits_exceeded  ! flag to indicate profile exceeds reg limits

!INTF_END

#include "rttov_errorreport.intfb.h"


  !local variables:


  Real(Kind=jprb)    :: wind, zmax
  Real(Kind=jprb)    :: iwcmin, iwcmax
  Real(Kind=jprb)    :: dgmin, dgmax
  Integer(Kind=jpim) :: firstlevel, ilev, jlev
  Integer(Kind=jpim) :: ilay
  Integer(Kind=jpim) :: ig
  Logical(Kind=jplm) :: OK
  Logical(Kind=jplm) :: reg_limits_warn
  Character(len=256) :: msg
  Logical(Kind=jplm) :: ltest(size(prof%p))
  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------
TRY

  !-------------
  !0. Initialize
  !-------------

IF (LHOOK) CALL DR_HOOK('RTTOV_USER_PROFILE_CHECKINPUT',0_jpim,ZHOOK_HANDLE)

  reg_limits_warn = .false._jplm

  !determine first pressure level above the surface (note levels are top down)
  Do firstlevel = prof % nlevels, 1, -1
     If ( prof % p(firstlevel) <= prof % s2m % p ) Exit
  End Do
 

  !------------------------------
  !1. Check for unphysical values
  !------------------------------
  ! zenith angle
  If ( coefs % coef % fmv_model_ver == 9 ) Then
    zmax = zenmaxv9
  Else
    zmax = zenmax
  End If
  If ( prof % zenangle > zmax .Or. &
     & prof % zenangle < 0._JPRB          ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid zenith angle")
  End If

  ! Solar zenith angle
  If (opts%rt_ir%addsolar) Then
    If ( prof % sunzenangle > max_sol_zen .Or. &
       & prof % sunzenangle < 0._JPRB          ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid solar zenith angle")
    End If
  End If

  ! Cloud Top Pressure
  If ( prof % ctp > ctpmax .Or. &
     & prof % ctp < ctpmin      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid cloud top pressure")
  End If

  ! Cloud Fraction
  If ( prof % cfraction > 1._JPRB .Or. &
     & prof % cfraction < 0._JPRB      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid cloud fraction")
  End If
  
  ! Zeeman variables
  If (coefs%coef % inczeeman) Then
    ! Magnetic field strength
    If ( prof % be > bemax .Or. &
       & prof % be < bemin      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid magnetic field strength")
    End If

    ! Cosine of angle between path and mag. field
    If ( prof % cosbk > 1._JPRB  .Or. &
       & prof % cosbk < -1._JPRB      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid cosbk")
    End If    
  End If

  !1.1 surface variables
  !---------------------

  ! Pressure
  If ( prof % s2m % p > pmax .Or. &
     & prof % s2m % p < pmin      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid surface pressure")
  End If

  ! 2m air temperature
  If ( prof % s2m % t    > tmax .Or. &
     & prof % s2m % t    < tmin ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid 2m air temperature")
  End If

  ! 2m water vapour - only used if opts%rt_all%use_q2m is TRUE
  If ( opts%rt_all%use_q2m ) Then
    If ( prof % s2m % q > qmax .Or. &
       & prof % s2m % q < qmin      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid 2m water vapour")
    End If
  End If

  !  surface wind speed
  wind = sqrt(&
          & prof % s2m % u * prof % s2m % u + &
          & prof % s2m % v * prof % s2m % v   )
  If ( wind > wmax .Or. &
     & wind < 0._JPRB      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid 10m wind speed")
  End If

  If (opts%rt_ir%addsolar) Then
    If ( prof % s2m % wfetc <= 0._JPRB .And. &
         prof % skin % surftype == surftype_sea ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid wfetc")
    End If
  End If

  ! surface skin temperature
  If ( prof % skin % t > tmax .Or. &
     & prof % skin % t < tmin      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid skin surface temperature")
  End If

  ! surface type
  If ( prof % skin % surftype < 0 .Or. &
     & prof % skin % surftype > nsurftype ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid surface type")
  End If

  ! water type
  If ( prof % skin % watertype < 0 .Or. &
     & prof % skin % watertype > nwatertype ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid water type")
  End If

  ! snow fraction
  If ( prof % snow_frac < 0._jprb .Or. &
     & prof % snow_frac > 1._jprb ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid snow fraction")
  End If


  !1.2 atmospheric variables
  !-------------------------

  ! Predictors are calculated on *all* levels so check
  ! the hard limits on every level to avoid errors.


  ! temperature
  ltest = (prof % t(:) > tmax)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input temperature profile exceeds allowed maximum:", &
      (/tmax/), pack(prof % p(:), mask=ltest), pack(prof % t(:), mask=ltest))
  End If

  ltest = (prof % t(:) < tmin)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input temperature profile exceeds allowed minimum:", &
      (/tmin/), pack(prof % p(:), mask=ltest), pack(prof % t(:), mask=ltest))
  End If
  THROWM( ERR .NE. 0 , "some invalid atmospheric temperature")

  ! water vapour
  ltest = (prof % q(:) > qmax)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input water vapour profile exceeds allowed maximum:", &
      (/qmax/), pack(prof % p(:), mask=ltest), pack(prof % q(:), mask=ltest))
  End If

  ltest = (prof % q(:) < qmin)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input water vapour profile exceeds allowed minimum:", &
      (/qmin/), pack(prof % p(:), mask=ltest), pack(prof % q(:), mask=ltest))
  End If
  THROWM( ERR .NE. 0 , "some invalid atmospheric water vapour")

  ! ozone
  If ( opts%rt_ir%ozone_Data .And. coefs % coef % nozone > 0) Then
    ltest = (prof % o3(:) > o3max)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input ozone profile exceeds allowed maximum:", &
        (/o3max/), pack(prof % p(:), mask=ltest), pack(prof % o3(:), mask=ltest))
    End If

    ltest = (prof % o3(:) < o3min)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input ozone profile exceeds allowed minimum:", &
        (/o3min/), pack(prof % p(:), mask=ltest), pack(prof % o3(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric ozone")
  End If

  ! CO2
  If ( opts%rt_ir%co2_Data .And. coefs % coef % nco2 > 0) Then
    ltest = (prof % co2(:) > co2max)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO2 profile exceeds allowed maximum:", &
        (/co2max/), pack(prof % p(:), mask=ltest), pack(prof % co2(:), mask=ltest))
    End If

    ltest = (prof % co2(:) < co2min)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO2 profile exceeds allowed minimum:", &
        (/co2min/), pack(prof % p(:), mask=ltest), pack(prof % co2(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric CO2")
  End If

  ! CO
  If ( opts%rt_ir%co_Data .And. coefs % coef % nco > 0) Then
    ltest = (prof % co(:) > comax)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO profile exceeds allowed maximum:", &
        (/comax/), pack(prof % p(:), mask=ltest), pack(prof % co(:), mask=ltest))
    End If

    ltest = (prof % co(:) < comin)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO profile exceeds allowed minimum:", &
        (/comin/), pack(prof % p(:), mask=ltest), pack(prof % co(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric CO")
  End If

  ! N2O
  If ( opts%rt_ir%n2o_Data .And. coefs % coef % nn2o > 0) Then
    ltest = (prof % n2o(:) > n2omax)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input N2O profile exceeds allowed maximum:", &
        (/n2omax/), pack(prof % p(:), mask=ltest), pack(prof % n2o(:), mask=ltest))
    End If

    ltest = (prof % n2o(:) < n2omin)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input N2O profile exceeds allowed minimum:", &
        (/n2omin/), pack(prof % p(:), mask=ltest), pack(prof % n2o(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric N2O")
  End If

  ! CH4
  If ( opts%rt_ir%ch4_Data .And. coefs % coef % nch4 > 0) Then
    ltest = (prof % ch4(:) > ch4max)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CH4 profile exceeds allowed maximum:", &
        (/ch4max/), pack(prof % p(:), mask=ltest), pack(prof % ch4(:), mask=ltest))
    End If

    ltest = (prof % ch4(:) < ch4min)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CH4 profile exceeds allowed minimum:", &
        (/ch4min/), pack(prof % p(:), mask=ltest), pack(prof % ch4(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric CH4")
  End If

  ! cloud liquid water
  If ( opts%rt_mw%clw_Data ) Then
    ltest = (prof % clw(:) > clwmax)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input cloud liquid water profile exceeds allowed maximum:", &
        (/clwmax/), pack(prof % p(:), mask=ltest), pack(prof % clw(:), mask=ltest))
    End If

    ltest = (prof % clw(:) < clwmin)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input cloud liquid water profile exceeds allowed minimum:", &
        (/clwmin/), pack(prof % p(:), mask=ltest), pack(prof % clw(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric cloud liquid water")
  Endif

  ! Cloud input profile
  If ( opts%rt_ir%addclouds ) Then
     If ( Any( prof % cfrac(:) > 1._JPRB ) .Or. &
        & Any( prof % cfrac(:) < 0._JPRB )      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "some invalid cloud profile fraction (cfrac) (must be in [0,1])")
    End If

    If ( .Not. opts%rt_ir%user_cld_opt_param ) Then

      If ( prof % ish < 1_jpim .Or. prof % ish > nish ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "invalid ice particle shape (ish)")
      End If

      If ( prof % ish < nish ) Then ! Not Baran scheme
        If ( prof % idg < 1_jpim .Or. prof % idg > nidg ) Then
          ERR = ERRORSTATUS_FATAL
          THROWM( ERR .NE. 0 , "invalid ice particle parameterisation (idg)")
        End If
      End If

      If ( Any( prof % cloud(:,:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid cloud concentration (must be >=0)")
      End If

      If ( Any( prof % icede(:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid ice effective diameter (must be >=0)")
      End If

      If ( opts%rt_ir%pc%addpc ) Then
        If ( Any( prof % cloud(wcl_id_stco,:) > 0._JPRB ) .Or. &
             Any( prof % cloud(wcl_id_cucc,:) > 0._JPRB ) .Or. &
             Any( prof % cloud(wcl_id_cucp,:) > 0._JPRB ) ) Then
          ERR = ERRORSTATUS_FATAL
          THROWM( ERR .NE. 0 , "only maritime water cloud types are allowed for cloudy PC-RTTOV")
        End If
      End If

    Else If ( Present(cld_opt_param) ) Then

      If ( Any( cld_opt_param % abs(:,:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid cloud absorption coefficient (must be >=0)")
      End If

      If ( Any( cld_opt_param % sca(:,:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid cloud scattering coefficient (must be >=0)")
      End If

      If ( Any( cld_opt_param % bpr(:,:) < 0._JPRB ) .Or. &
           Any( cld_opt_param % bpr(:,:) > 1._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid cloud bpr coefficient (must be in [0,1])")
      End If

    End If

  End If

  ! Aerosol input profile
  If ( opts%rt_ir%addaerosl ) Then

    If ( .Not. opts%rt_ir%user_aer_opt_param ) Then

      If ( Any( prof % aerosols(:,:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid aerosol concentration (must be >=0)")
      End If

    Else If ( Present(aer_opt_param) ) Then

      If ( Any( aer_opt_param % abs(:,:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid aerosol absorption coefficient (must be >=0)")
      End If

      If ( Any( aer_opt_param % sca(:,:) < 0._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid aerosol scattering coefficient (must be >=0)")
      End If

      If ( Any( aer_opt_param % bpr(:,:) < 0._JPRB ) .Or. &
           Any( aer_opt_param % bpr(:,:) > 1._JPRB ) ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "some invalid aerosol bpr coefficient (must be in [0,1])")
      End If

    End If

  End If


  !-----------------------------
  !2. Check against basis values
  !-----------------------------

  ! Check cloud values for both PC and non-PC simulations

  If ( opts%config%verbose .or. PRESENT(reg_limits_exceeded) ) Then

    If ( opts%rt_ir%addclouds .and. .not. opts%rt_ir%user_cld_opt_param ) Then
      Do ilay = 1, firstlevel-1

        If ( prof % cloud(6_JPIM,ilay) > 0._JPRB) Then

          If ( prof % ish == 1_JPIM ) Then
            iwcmin = iwcmin_hex
            iwcmax = iwcmax_hex
          ElseIf ( prof % ish == 2_JPIM ) Then
            iwcmin = iwcmin_agg
            iwcmax = iwcmax_agg
          ElseIf ( prof % ish == 3_JPIM ) Then
            iwcmin = baran_iwc_min
            iwcmax = baran_iwc_max
          Else
            cycle
          End If

          If ( prof % cloud(6_JPIM,ilay) < iwcmin )  Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input ice water content profile exceeds lower coef limit", ilay, &
               &  iwcmin, prof % p(ilay), prof % cloud(6_JPIM,ilay), .false., .true.)
            End If
          End If

          If ( prof % cloud(6_JPIM,ilay) > iwcmax )  Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input ice water content profile exceeds upper coef limit", ilay, &
               &  iwcmax, prof % p(ilay), prof % cloud(6_JPIM,ilay), .false., .true.)
            End If
          End If

          If ( prof % ish == 3_JPIM ) Then
            If ( prof % t(ilay) < baran_temp_min ) Then
              reg_limits_warn = .true.
              If ( opts%config%verbose ) Then
                Call print_info_lev("Temperature profile exceeds lower coef limit for Baran parameterization", ilay, &
                  &  baran_temp_min, prof % p(ilay), prof % t(ilay), .false., .false.)
              End If
            End If
            If ( prof % t(ilay) > baran_temp_max ) Then
              reg_limits_warn = .true.
              If ( opts%config%verbose ) Then
                Call print_info_lev("Temperature profile exceeds upper coef limit for Baran parameterization", ilay, &
                  &  baran_temp_max, prof % p(ilay), prof % t(ilay), .false., .false.)
              End If
            End If
          End If

          If ( prof % icede(ilay) > 0._JPRB) Then
            If ( prof % ish == 1_JPIM ) Then
              dgmin = dgmin_hex
              dgmax = dgmax_hex
            ElseIf ( prof % ish == 2_JPIM ) Then
              dgmin = dgmin_agg
              dgmax = dgmax_agg
            Else
              cycle
            End If

            If ( prof % icede(ilay) < dgmin ) Then
              reg_limits_warn = .true.
              If ( opts%config%verbose ) Then
                Call print_info_lev("input effective diameter profile exceeds lower coef limit", ilay, &
                  &  dgmin, prof % p(ilay), prof % icede(ilay), .false., .false.)
              End If
            End If
            If ( prof % icede(ilay) > dgmax ) Then
              reg_limits_warn = .true.
              If ( opts%config%verbose ) Then
                Call print_info_lev("input effective diameter profile exceeds upper coef limit", ilay, &
                  &  dgmax, prof % p(ilay), prof % icede(ilay), .false., .false.)
              End If
            End If

          End If
        End If

      End Do
    End If ! clouds

  End If ! verbose or warn reg limits

  ! Check profiles against non-PC or PC limits

  if(.not.opts%rt_ir%pc%addpc)then

    If ( opts%config%verbose .or. PRESENT(reg_limits_exceeded) ) Then

      jlev = 1
      Do ilev = 1, firstlevel
        ! recherche des niveaux RTTOV qui encadrent le niveau user, les pressions sont
        ! arondies à 0.1Pa
        If (jlev < coefs%coef % nlevels) Then
          OK =  nint(prof % p(ilev)*1000) >= nint(coefs%coef % lim_prfl_p(jlev)*1000)   .and. &
             &  nint(prof % p(ilev)*1000) <  nint(coefs%coef % lim_prfl_p(jlev+1)*1000)
        End If

        Do while (  .not. OK .and. jlev < coefs%coef % nlevels)
          jlev = jlev+1
          If ( jlev < coefs%coef % nlevels ) Then
            OK =  nint(prof % p(ilev)*1000) >= nint(coefs%coef % lim_prfl_p(jlev)*1000)   .and. &
               &  nint(prof % p(ilev)*1000) <  nint(coefs%coef % lim_prfl_p(jlev+1)*1000)
          Else
            ! on est sur le dernier niveau des fichiers de coefs
            OK =  .true.
          End If
        End Do

        If  ( prof % t(ilev) > coefs%coef % lim_prfl_tmax(jlev) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("Input temperature profile exceeds upper coef limit", ilev, &
              coefs%coef % lim_prfl_tmax(jlev), prof % p(ilev), prof % t(ilev), .true., .false.)
          End If
        End If

        If  ( prof % t(ilev) < coefs%coef % lim_prfl_tmin(jlev) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("Input temperature profile exceeds lower coef limit", ilev, &
              coefs%coef % lim_prfl_tmin(jlev), prof % p(ilev), prof % t(ilev), .true., .false.)
          End If
        End If

        ig = coefs%coef % fmv_gas_pos( gas_id_watervapour )
        If  ( prof % q(ilev) > coefs%coef % lim_prfl_gmax(jlev, ig) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("Input water vapour profile exceeds upper coef limit", ilev, &
              coefs%coef % lim_prfl_gmax(jlev, ig), prof % p(ilev), prof % q(ilev), .true., .false.)
          End If
        End If

        If  ( prof % q(ilev) < coefs%coef % lim_prfl_gmin(jlev, ig) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("Input water vapour profile exceeds lower coef limit", ilev, &
              coefs%coef % lim_prfl_gmin(jlev, ig), prof % p(ilev), prof % q(ilev), .true., .false.)
          End If
        End If

        If ( opts%rt_ir%ozone_Data .And. coefs%coef % nozone > 0) Then
          ig = coefs%coef % fmv_gas_pos( gas_id_ozone )
          If  ( prof % o3(ilev) > coefs%coef % lim_prfl_gmax(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input ozone profile exceeds upper coef limit", ilev, &
                coefs%coef % lim_prfl_gmax(jlev, ig), prof % p(ilev), prof % o3(ilev), .true., .false.)
            End If
          End If

          If  ( prof % o3(ilev) < coefs%coef % lim_prfl_gmin(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input ozone profile exceeds lower coef limit", ilev, &
                coefs%coef % lim_prfl_gmin(jlev, ig), prof % p(ilev), prof % o3(ilev), .true., .false.)
            End If
          End If
        End If

        If ( opts%rt_ir%co2_Data .And. coefs%coef % nco2 > 0) Then
          ig = coefs%coef % fmv_gas_pos( gas_id_co2 )
          If  ( prof % co2(ilev) > coefs%coef % lim_prfl_gmax(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input CO2 profile exceeds upper coef limit", ilev, &
                coefs%coef % lim_prfl_gmax(jlev, ig), prof % p(ilev), prof % co2(ilev), .true., .false.)
            End If
          End If

          If  ( prof % co2(ilev) < coefs%coef % lim_prfl_gmin(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input CO2 profile exceeds lower coef limit", ilev, &
                coefs%coef % lim_prfl_gmin(jlev, ig), prof % p(ilev), prof % co2(ilev), .true., .false.)
            End If
          End If
        End If

        If ( opts%rt_ir%co_Data .And. coefs%coef % nco > 0) Then
          ig = coefs%coef % fmv_gas_pos( gas_id_co )
          If  ( prof % co(ilev) > coefs%coef % lim_prfl_gmax(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input CO profile exceeds upper coef limit", ilev, &
                coefs%coef % lim_prfl_gmax(jlev, ig), prof % p(ilev), prof % co(ilev), .true., .false.)
            End If
          End If

          If  ( prof % co(ilev) < coefs%coef % lim_prfl_gmin(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input CO profile exceeds lower coef limit", ilev, &
                coefs%coef % lim_prfl_gmin(jlev, ig), prof % p(ilev), prof % co(ilev), .true., .false.)
            End If
          End If
        End If

        If ( opts%rt_ir%n2o_Data .And. coefs%coef % nn2o > 0) Then
          ig = coefs%coef % fmv_gas_pos( gas_id_n2o )
          If  ( prof % n2o(ilev) > coefs%coef % lim_prfl_gmax(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input N2O profile exceeds upper coef limit", ilev, &
                coefs%coef % lim_prfl_gmax(jlev, ig), prof % p(ilev), prof % n2o(ilev), .true., .false.)
            End If
          End If

          If  ( prof % n2o(ilev) < coefs%coef % lim_prfl_gmin(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input N2O profile exceeds lower coef limit", ilev, &
                coefs%coef % lim_prfl_gmin(jlev, ig), prof % p(ilev), prof % n2o(ilev), .true., .false.)
            End If
          End If
        End If

        If ( opts%rt_ir%ch4_Data .And. coefs%coef % nch4 > 0) Then
          ig = coefs%coef % fmv_gas_pos( gas_id_ch4 )
          If  ( prof % ch4(ilev) > coefs%coef % lim_prfl_gmax(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input CH4 profile exceeds upper coef limit", ilev, &
                coefs%coef % lim_prfl_gmax(jlev, ig), prof % p(ilev), prof % ch4(ilev), .true., .false.)
            End If
          End If

          If  ( prof % ch4(ilev) < coefs%coef % lim_prfl_gmin(jlev, ig) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("Input CH4 profile exceeds lower coef limit", ilev, &
                coefs%coef % lim_prfl_gmin(jlev, ig), prof % p(ilev), prof % ch4(ilev), .true., .false.)
            End If
          End If
        End If
      End Do
    End If ! verbose or warn reg limits

  ELSE IF(opts%rt_ir%pc%addpc)then

    if (prof % skin % surftype == surftype_land .or. &
        prof % skin % surftype == surftype_seaice) then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "PC-RTTOV: surface type must be sea")
    endif

    If ( opts%config%verbose .or. PRESENT(reg_limits_exceeded) ) Then

      if( (prof % s2m % p < coefs%coef_pccomp % lim_pc_prfl_pmin).or. &
        & (prof % s2m % p > coefs%coef_pccomp % lim_pc_prfl_pmax)) Then
        reg_limits_warn = .true.
        If ( opts%config%verbose ) Then
          msg = "PC-RTTOV: surface pressure outside limits"
          WARN(msg)
        End If
      endif

      if( (prof % s2m % t < coefs%coef_pccomp % lim_pc_prfl_tsmin).or. &
        & (prof % s2m % t > coefs%coef_pccomp % lim_pc_prfl_tsmax)) Then
        reg_limits_warn = .true.
        If ( opts%config%verbose ) Then
          msg = "PC-RTTOV: surface temperature outside limits"
          WARN(msg)
        End If
      endif

      if( (prof % skin % t < coefs%coef_pccomp % lim_pc_prfl_skmin).or.   &
        & (prof % skin % t > coefs%coef_pccomp % lim_pc_prfl_skmax)) Then
        reg_limits_warn = .true.
        If ( opts%config%verbose ) Then
          msg = "PC-RTTOV: skin temperature outside limits"
          WARN(msg)
        End If
      endif

      wind = sqrt(&
         & prof % s2m % u * prof % s2m % u + &
         & prof % s2m % v * prof % s2m % v   )

      if( (wind < coefs%coef_pccomp % lim_pc_prfl_wsmin).or.  &
        & (wind > coefs%coef_pccomp % lim_pc_prfl_wsmax)) Then
        reg_limits_warn = .true.
        If ( opts%config%verbose ) Then
          msg = "PC-RTTOV: 10m wind speed outside limits"
          WARN(msg)
        End If
      endif


      jlev = 1
      Do ilev = 1, firstlevel
        ! recherche des niveaux RTTOV qui encadrent le niveau user, les pressions sont
        ! arondies à 0.1Pa
        OK =  nint(prof % p(ilev)*1000) >= nint(coefs%coef % lim_prfl_p(jlev)*1000)   .and. &
           &  nint(prof % p(ilev)*1000) <  nint(coefs%coef % lim_prfl_p(jlev+1)*1000)

        Do while (  .not. OK .and. jlev < coefs%coef % nlevels)
          jlev = jlev+1
          If ( jlev < coefs%coef % nlevels ) Then
            OK =  nint(prof % p(ilev)*1000) >= nint(coefs%coef % lim_prfl_p(jlev)*1000)   .and. &
               &  nint(prof % p(ilev)*1000) <  nint(coefs%coef % lim_prfl_p(jlev+1)*1000)
          Else
            ! on est sur le dernier niveau des fichiers de coefs
            OK =  .true.
          End If
        End Do

        If  ( prof % t(ilev) > coefs%coef_pccomp % lim_pc_prfl_tmax(jlev) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("PC-RTTOV: Input temperature profile exceeds upper coef limit", ilev, &
              coefs%coef_pccomp % lim_pc_prfl_tmax(jlev), prof % p(ilev), prof % t(ilev), .true., .false.)
          End If
        End If

        If  ( prof % t(ilev) < coefs%coef_pccomp % lim_pc_prfl_tmin(jlev) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("PC-RTTOV: Input temperature profile exceeds lower coef limit", ilev, &
              coefs%coef_pccomp % lim_pc_prfl_tmin(jlev), prof % p(ilev), prof % t(ilev), .true., .false.)
          End If
        End If

        ig = coefs%coef % fmv_gas_pos( gas_id_watervapour )
        If  ( prof % q(ilev) > coefs%coef_pccomp % lim_pc_prfl_qmax(jlev) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("PC-RTTOV: Input water vapour profile exceeds upper coef limit", ilev, &
              coefs%coef_pccomp % lim_pc_prfl_qmax(jlev), prof % p(ilev), prof % q(ilev), .true., .false.)
          End If
        End If

        If  ( prof % q(ilev) < coefs%coef_pccomp % lim_pc_prfl_qmin(jlev) ) Then
          reg_limits_warn = .true.
          If ( opts%config%verbose ) Then
            Call print_info_lev("PC-RTTOV: Input water vapour profile exceeds lower coef limit", ilev, &
              coefs%coef_pccomp % lim_pc_prfl_qmin(jlev), prof % p(ilev), prof % q(ilev), .true., .false.)
          End If
        End If

        If ( opts%rt_ir%ozone_Data .And. coefs%coef % nozone > 0) Then
          ig = coefs%coef % fmv_gas_pos( gas_id_ozone )
          If  ( prof % o3(ilev) > coefs%coef_pccomp % lim_pc_prfl_ozmax(jlev) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("PC-RTTOV: Input ozone profile exceeds upper coef limit", ilev, &
                coefs%coef_pccomp % lim_pc_prfl_ozmax(jlev), prof % p(ilev), prof % o3(ilev), .true., .false.)
            End If
          End If

          If  ( prof % o3(ilev) < coefs%coef_pccomp % lim_pc_prfl_ozmin(jlev) ) Then
            reg_limits_warn = .true.
            If ( opts%config%verbose ) Then
              Call print_info_lev("PC-RTTOV: Input ozone profile exceeds lower coef limit", ilev, &
                coefs%coef_pccomp % lim_pc_prfl_ozmin(jlev), prof % p(ilev), prof % o3(ilev), .true., .false.)
            End If
          End If
        End If

      End Do

    End If ! verbose or warn reg limits

  Endif

  If ( Present(reg_limits_exceeded) ) reg_limits_exceeded = reg_limits_warn

IF (LHOOK) CALL DR_HOOK('RTTOV_USER_PROFILE_CHECKINPUT',1_jpim,ZHOOK_HANDLE)

CATCH

IF (LHOOK) CALL DR_HOOK('RTTOV_USER_PROFILE_CHECKINPUT',1_jpim,ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE print_info(msg1, limits, levels, values)
    CHARACTER(LEN=*), INTENT(IN) :: msg1
    REAL(KIND=jprb),  INTENT(IN) :: limits(:)
    REAL(KIND=jprb),  INTENT(IN) :: levels(:)
    REAL(KIND=jprb),  INTENT(IN) :: values(:)

    CHARACTER(LEN=256) :: msg2
    INTEGER(KIND=jpim) :: imax, lmax

    ! Print a maximum of 10 elements of the input arrays. Note limits(:) may be a
    ! single element array for hard limits so check size of this separately
    imax = MIN(10, SIZE(levels))
    lmax = MIN(imax, SIZE(limits))
    WARN(msg1)
    WRITE(msg2, '(a,10f10.4)') 'Limit   = ',limits(1:lmax)
    INFO(TRIM(msg2))
    WRITE(msg2, '(a,10f10.4)') 'p (hPa) = ',levels(1:imax)
    INFO(TRIM(msg2))
    WRITE(msg2, '(a,10f10.4)') 'Value   = ',values(1:imax)
    INFO(TRIM(msg2))
  END SUBROUTINE print_info

  SUBROUTINE print_info_lev(msg1, ilevel, limit, p, value, llevel, small)
    CHARACTER(LEN=*),   INTENT(IN) :: msg1    ! General warning message to print out
    INTEGER(KIND=jpim), INTENT(IN) :: ilevel  ! Level or layer index
    REAL(KIND=jprb),    INTENT(IN) :: limit   ! Limit value
    REAL(KIND=jprb),    INTENT(IN) :: p       ! Pressure of level
    REAL(KIND=jprb),    INTENT(IN) :: value   ! Input profile value
    LOGICAL(KIND=jplm), INTENT(IN) :: llevel  ! True/false for level/layer quantities resp.
    LOGICAL(KIND=jplm), INTENT(IN) :: small   ! True if profile values are small numbers

    CHARACTER(LEN=32)  :: s
    CHARACTER(LEN=256) :: msg2

    ! Append level/layer number to input message
    IF (llevel) THEN
      Write(s, '(" (level number = ",I4,")")') ilevel
    ELSE
      Write(s, '(" (layer number = ",I4,")")') ilevel
    ENDIF
    WARN(msg1//TRIM(s))

    ! Format the limit/pressure/value according to input logical small
    IF (small) THEN
      WRITE(msg2, '((a,e12.5,", "),(a,f10.4,", "),(a,e12.5,", "))') &
        'Limit   = ', limit, 'p (hPa) = ', p, 'Value   = ',value
    ELSE
      WRITE(msg2, '(3(a,f10.4,", "))') &
        'Limit   = ', limit, 'p (hPa) = ', p, 'Value   = ',value
    ENDIF
    INFO(TRIM(msg2))
  END SUBROUTINE print_info_lev

End Subroutine rttov_user_profile_checkinput
