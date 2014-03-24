!
Subroutine rttov_checkinput_k( &
       & opts,        &
       & chanprof,    &
       & prof,        &
       & prof_k,      &
       & coef,        &
       & coef_pccomp) ! out
  ! Description:
  !    K of resetting profile variables to regression limits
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
  ! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:




  ! Imported Type Definitions:
  Use rttov_types, Only :     &
         & rttov_chanprof,    &
         & rttov_coef,        &
         & rttov_coef_pccomp, &
         & rttov_options,     &
         & profile_Type

!INTF_OFF
Use rttov_const, Only : &
    gas_id_watervapour,&
    gas_id_ozone,&
    gas_id_co2,&
    gas_id_co,&
    gas_id_n2o,&
    gas_id_ch4
Use yomhook, Only : &
    LHOOK,&
    DR_HOOK
Use parkind1, Only : &
    jpim,&
    jprb
!INTF_ON





  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(in):
  Type(rttov_options),     Intent(in)     :: opts
  Type(rttov_chanprof),    Intent(in)     :: chanprof(:)
  Type(profile_Type),      Intent (in)    :: prof(:)      ! input profiles
  Type(profile_Type),      Intent (inout) :: prof_k(:)    ! input profiles
  Type(rttov_coef),        Intent (in)    :: coef         ! coefficients
  Type(rttov_coef_pccomp), Intent (in)    :: coef_pccomp

!INTF_END

  !local variables:
  Integer(Kind=jpim) :: firstlevel,ilev
  Integer(Kind=jpim) :: ig          ! gas number
  Real   (kind=jprb) :: wind
  Integer(kind=jpim) :: nchannels, ichan, iprof
REAL(KIND=JPRB) :: ZHOOK_HANDLE


  !- End of header --------------------------------------------------------

  !-------------
  !0. Initialize
  !-------------


  !determine first pressure level above the surface (note levels are top down)
IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT_K',0_jpim,ZHOOK_HANDLE)
nchannels = size(chanprof)

Do ichan = 1, nchannels
  iprof = chanprof(ichan)%prof

  Do firstlevel = coef % nlevels, 1, -1
     If ( coef % ref_prfl_p(firstlevel) <= prof(iprof) % s2m % p ) Exit
  End Do

  !-----------------------------
  !2. Check against basis values
  !-----------------------------

  If(.not.opts%rt_ir%pc%addpc)then
    If ( opts%config%apply_reg_limits ) Then
  
      Do ilev = 1, firstlevel
        If ( prof(iprof) % t(ilev) > coef % lim_prfl_tmax(ilev) ) Then
          prof_k(ichan) % t(ilev) = 0.0_JPRB
        Else If ( prof(iprof) % t(ilev) < coef % lim_prfl_tmin(ilev) ) Then
          prof_k(ichan) % t(ilev) = 0.0_JPRB
        End If

        ig = coef % fmv_gas_pos( gas_id_watervapour )
        If ( prof(iprof) % q(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
          prof_k(ichan) % q(ilev) = 0.0_JPRB
        Else If ( prof(iprof) % q(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
          prof_k(ichan) % q(ilev) = 0.0_JPRB
        End If
      End Do

      If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
        ig = coef % fmv_gas_pos( gas_id_ozone )
        Do ilev = 1, firstlevel
          If ( prof(iprof) % o3(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
            prof_k(ichan) % o3(ilev) = 0.0_JPRB
          Else If ( prof(iprof) % o3(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
            prof_k(ichan) % o3(ilev) =  0.0_JPRB
          End If
        End Do
      End If

      If ( opts%rt_ir%co2_Data .And. coef % nco2 > 0) Then
        ig = coef % fmv_gas_pos( gas_id_co2 )
        Do ilev = 1, firstlevel
          If ( prof(iprof) % co2(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
            prof_k(ichan) % co2(ilev) =  0.0_JPRB
          Else If ( prof(iprof) % co2(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
            prof_k(ichan) % co2(ilev) =  0.0_JPRB
          End If
        End Do
      End If

      If ( opts%rt_ir%co_Data .And. coef % nco > 0) Then
        ig = coef % fmv_gas_pos( gas_id_co )
        Do ilev = 1, firstlevel
          If ( prof(iprof) % co(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
            prof_k(ichan) % co(ilev) =  0.0_JPRB
          Else If ( prof(iprof) % co(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
            prof_k(ichan) % co(ilev) =  0.0_JPRB
          End If
        End Do
      End If

      If ( opts%rt_ir%n2o_Data .And. coef % nn2o > 0) Then
        ig = coef % fmv_gas_pos( gas_id_n2o )
        Do ilev = 1, firstlevel
          If ( prof(iprof) % n2o(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
            prof_k(ichan) % n2o(ilev) =  0.0_JPRB
          Else If ( prof(iprof) % n2o(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
            prof_k(ichan) % n2o(ilev) =  0.0_JPRB
          End If
        End Do
      End If

      If ( opts%rt_ir%ch4_Data .And. coef % nch4 > 0) Then
        ig = coef % fmv_gas_pos( gas_id_ch4 )
        Do ilev = 1, firstlevel
          If ( prof(iprof) % ch4(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
            prof_k(ichan) % ch4(ilev) = 0.0_JPRB
          Else If ( prof(iprof) % ch4(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
            prof_k(ichan) % ch4(ilev) = 0.0_JPRB
          End If
        End Do
      End If
    
    End If
    
  Else ! addpc
    If ( opts%config%apply_reg_limits ) Then
    
      Do ilev = 1, firstlevel
        If ( prof(iprof) % t(ilev) > coef_pccomp % lim_pc_prfl_tmax(ilev) ) Then
          prof_k(ichan) % t(ilev) = 0.0_JPRB
        Else If ( prof(iprof) % t(ilev) < coef_pccomp % lim_pc_prfl_tmin(ilev) ) Then
          prof_k(ichan) % t(ilev) = 0.0_JPRB
        End If

        If ( prof(iprof) % q(ilev) > coef_pccomp % lim_pc_prfl_qmax(ilev) ) Then
          prof_k(ichan) % q(ilev) = 0.0_JPRB
        Else If ( prof(iprof) % q(ilev) < coef_pccomp % lim_pc_prfl_qmin(ilev) ) Then
          prof_k(ichan) % q(ilev) = 0.0_JPRB
        End If
      End Do

      If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
        Do ilev = 1, firstlevel
          If ( prof(iprof) % o3(ilev) > coef_pccomp % lim_pc_prfl_ozmax(ilev) ) Then
            prof_k(ichan) % o3(ilev) = 0.0_JPRB
          Else If ( prof(iprof) % o3(ilev) < coef_pccomp % lim_pc_prfl_ozmin(ilev) ) Then
            prof_k(ichan) % o3(ilev) =  0.0_JPRB
          End If
        End Do
      End If

      if( prof(iprof) % s2m % p < coef_pccomp % lim_pc_prfl_pmin) Then
        prof_k(ichan) % s2m % p=0.0_JPRB
      else if(prof(iprof) % s2m % p > coef_pccomp % lim_pc_prfl_pmax) Then
        prof_k(ichan) % s2m % p=0.0_JPRB
      endif

      if( prof(iprof) % s2m % t < coef_pccomp % lim_pc_prfl_tsmin) Then
        prof_k(ichan) % s2m % t=0.0_JPRB
      else if(prof(iprof) % s2m % t > coef_pccomp % lim_pc_prfl_tsmax) Then
        prof_k(ichan) % s2m % t=0.0_JPRB
      endif

      if( prof(iprof) % skin % t < coef_pccomp % lim_pc_prfl_skmin) Then
        prof_k(ichan) % skin % t=0.0_JPRB
      else if(prof(iprof) % skin % t > coef_pccomp % lim_pc_prfl_skmax) Then
        prof_k(ichan) % skin % t=0.0_JPRB
      endif

      wind = sqrt(&
        & prof(iprof) % s2m % u * prof(iprof) % s2m % u + &
        & prof(iprof) % s2m % v * prof(iprof) % s2m % v   )

      if( wind < coef_pccomp % lim_pc_prfl_wsmin) Then
        prof_k(ichan) % s2m % u=0.0_JPRB
        prof_k(ichan) % s2m % v=0.0_JPRB
      else if(wind > coef_pccomp % lim_pc_prfl_wsmax) Then
        prof_k(ichan) % s2m % u=0.0_JPRB
        prof_k(ichan) % s2m % v=0.0_JPRB
      endif
      
    End If
  End If
enddo

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT_K',1_jpim,ZHOOK_HANDLE)



End Subroutine rttov_checkinput_k
