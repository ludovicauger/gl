!
Subroutine rttov_checkinput_ad( &
      & prof,        &! in
      & prof_ad,     &! inout
      & coef) ! out 
  ! Description:
  !    TL of resetting profile variables to regression limits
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
  !  1.0       01/12/2002 New code (N. Bormann)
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
        & gas_id_watervapour  ,&
        & gas_id_ozone        ,&
        & gas_id_co2          ,&
        & gas_id_co           ,&
        & gas_id_n2o          ,&
        & gas_id_ch4          ,&
        & apply_reg_limits

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type 

  Use parkind1, Only : jpim     ,jprb

  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(in):
  Type(profile_Type), Intent (in) :: prof    ! input profiles
  Type(profile_Type), Intent (inout) :: prof_ad    ! input profiles
  Type( rttov_coef ), Intent (in) :: coef    ! coefficients

!INTF

  !local variables:
  Character (len=80) :: errMessage
  Character (len=19) :: NameOfRoutine = 'rttov_checkinput_ad'
  Integer(Kind=jpim) :: firstlevel,ilev
  Integer(Kind=jpim) :: ig          ! gas number

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !-------------
  !0. Initialize
  !-------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT_AD',0_jpim,ZHOOK_HANDLE)

  !determine first pressure level above the surface (note levels are top down)
  Do firstlevel = coef % nlevels, 1, -1
     If ( coef % ref_prfl_p(firstlevel) <= prof % s2m % p ) Exit
  End Do

  !-----------------------------
  !2. Check against basis values
  !-----------------------------

  If ( apply_reg_limits ) Then
    Do ilev = 1, firstlevel 
      If ( prof % t(ilev) > coef % lim_prfl_tmax(ilev) ) Then
        prof_ad % t(ilev) = 0.0_JPRB
      Else If ( prof % t(ilev) < coef % lim_prfl_tmin(ilev) ) Then
        prof_ad % t(ilev) = 0.0_JPRB
      End If

      ig = coef % fmv_gas_pos( gas_id_watervapour )
      If ( prof % q(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
        prof_ad % q(ilev) = 0.0_JPRB
      Else If ( prof % q(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
        prof_ad % q(ilev) = 0.0_JPRB
      End If
    End Do

    If ( prof % ozone_Data .And. coef % nozone > 0) Then
      ig = coef % fmv_gas_pos( gas_id_ozone )
      Do ilev = 1, firstlevel 
        If ( prof % o3(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
          prof_ad % o3(ilev) = 0.0_JPRB
        Else If ( prof % o3(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
          prof_ad % o3(ilev) =  0.0_JPRB
        End If
      End Do
    End If

    If ( prof % co2_Data .And. coef % nco2 > 0) Then
      ig = coef % fmv_gas_pos( gas_id_co2 )
      Do ilev = 1, firstlevel 
        If ( prof % co2(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
          prof_ad % co2(ilev) =  0.0_JPRB
        Else If ( prof % co2(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
          prof_ad % co2(ilev) =  0.0_JPRB
        End If
      End Do
    End If

    If ( prof % co_Data .And. coef % nco > 0) Then
      ig = coef % fmv_gas_pos( gas_id_co )
      Do ilev = 1, firstlevel 
        If ( prof % co(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
          prof_ad % co(ilev) =  0.0_JPRB
        Else If ( prof % co(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
          prof_ad % co(ilev) =  0.0_JPRB
        End If
      End Do
    End If

    If ( prof % n2o_Data .And. coef % nn2o > 0) Then
      ig = coef % fmv_gas_pos( gas_id_n2o )
      Do ilev = 1, firstlevel 
        If ( prof % n2o(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
          prof_ad % n2o(ilev) =  0.0_JPRB
        Else If ( prof % n2o(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
          prof_ad % n2o(ilev) =  0.0_JPRB
        End If
      End Do
    End If

    If ( prof % ch4_Data .And. coef % nch4 > 0) Then
      ig = coef % fmv_gas_pos( gas_id_ch4 )
      Do ilev = 1, firstlevel 
        If ( prof % ch4(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
          prof_ad % ch4(ilev) = 0.0_JPRB
        Else If ( prof % ch4(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
          prof_ad % ch4(ilev) = 0.0_JPRB
        End If
      End Do
    End If

  End If

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT_AD',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_checkinput_ad
