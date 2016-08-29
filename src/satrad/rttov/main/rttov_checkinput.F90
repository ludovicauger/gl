!
Subroutine rttov_checkinput( &
       & opts,        &
       & prof,        &
       & coef,        &! in
       & coef_pccomp, &
       & ERR          ) ! out
  ! Description:
  ! Check input profile/angles
  ! (i)  Are physically realistic
  ! (ii) Profile values are within the basis set used to
  !      generate the coefficients
  ! Unphysical values return a fatal error status
  ! Profile values outside the basis set return a warning status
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
  !  1.0       01/12/2002  New F90 code with structures (P Brunel A Smith)
  !  1.1       02/01/2003  More comments added (R Saunders)
  !  1.2       29/01/2003  More tests and add CO2 (P Brunel)
  !  1.3       27/06/2005  Uncommented water vapor and ozone profile checks  (R Saunders)
  !  1.4       23/01/2006  Changes from Marco (R Saunders)
  !  1.5       25/09/2007  Introduce a maximum number of warning messages (P Brunel)
  !  1.6       07/12/2007  Remove above; replace with a logical global variable... P.B.
  !  1.7       12/12/2007  Added limit checking for CH4, N2O, CO (R Saunders)
  !  1.8       16/01/2008  Added facility to apply regression limits (N Bormann)
  !  1.9       02/12/2009  Marco Matricardi: Added principal components
  ! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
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

  ! Imported Parameters:




  ! Imported Type Definitions:
  Use rttov_types, Only : &
         & rttov_coef     ,&
         & rttov_options,  &
         & rttov_coef_pccomp,   &
         & profile_Type


  Use parkind1, Only : jpim

!INTF_OFF
Use rttov_const, Only : &
    nsurftype,&
    nwatertype,&
    surftype_sea,&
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
    nish,&
    nidg
Use yomhook, Only : &
    LHOOK,&
    DR_HOOK
Use parkind1, Only : &
    jprb, jplm
!INTF_ON



  Implicit None


  ! subroutine arguments
  Type(rttov_options),     Intent(in)     :: opts
  Type(profile_Type),      Intent (inout) :: prof(:)
  Type(rttov_coef),        Intent (in)    :: coef
  Type(rttov_coef_pccomp), Intent (in)    :: coef_pccomp
  Integer(Kind=jpim),      Intent (out)   :: ERR

!INTF_END

#include "rttov_errorreport.intfb.h"


  !local variables:
  Real(Kind=jprb)    :: wind, zmax
  Real(Kind=jprb)    :: dp( coef % nlevels )
  Integer(Kind=jpim) :: firstlevel,ilev
  Integer(Kind=jpim) :: ig          ! gas number
  Integer(kind=jpim) :: nprofiles, iprof
  character(32)      :: sprof
  character(128)     :: msg
  Logical(Kind=jplm) :: ltest(size(prof(1)%p))
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------
TRY

  !-------------
  !0. Initialize
  !-------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT',0_jpim,ZHOOK_HANDLE)

nprofiles = size(prof)

Do iprof = 1, nprofiles
! For OpenMP only: Fortran I/O is not thread-safe
!$OMP CRITICAL
  write(sprof,'(" (profile number = ",I8,")")') iprof
!$OMP END CRITICAL

  !determine first pressure level above the surface (note levels are top down)
  Do firstlevel = coef % nlevels, 1, -1
     If ( coef % ref_prfl_p(firstlevel) <= prof(iprof) % s2m % p ) Exit
  End Do

  ! Compare Profile Levels and Model Levels
  If ( prof(iprof) % nlevels /= coef % nlevels ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid profile number of levels"//sprof)
  End If
  
  dp(:) = abs ( coef % ref_prfl_p(:) - prof(iprof) % p(:) ) / coef % ref_prfl_p(:)
  If ( Any( dp > 0.01_JPRB ) ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid profile pressure levels"//sprof)
  End If
  

  !------------------------------
  !1. Check for unphysical values
  !------------------------------
  ! zenith angle
  If ( coef % fmv_model_ver == 9 ) Then
    zmax = zenmaxv9
  Else
    zmax = zenmax
  End If
  If ( prof(iprof) % zenangle > zmax .Or. &
     & prof(iprof) % zenangle < 0._JPRB          ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid zenith angle"//sprof)
  End If

  ! Solar zenith angle
  If (opts%rt_ir%addsolar) Then
    If ( prof(iprof) % sunzenangle > max_sol_zen .Or. &
       & prof(iprof) % sunzenangle < 0._JPRB          ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid solar zenith angle"//sprof)
    End If
  End If

  ! Cloud Fraction
  If ( prof(iprof) % cfraction > 1._JPRB .Or. &
     & prof(iprof) % cfraction < 0._JPRB      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid cloud fraction"//sprof)
  End If

  ! Cloud Top Pressure
  If ( prof(iprof) % cfraction .ne. 0 ) Then
    If ( prof(iprof) % ctp > ctpmax .Or. &
       & prof(iprof) % ctp < ctpmin      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid cloud top pressure"//sprof)
    End If
  End If
  
  ! Zeeman variables
  If (coef % inczeeman) Then
    ! Magnetic field strength
    If ( prof(iprof) % be > bemax .Or. &
       & prof(iprof) % be < bemin      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid magnetic field strength"//sprof)
    End If

    ! Cosine of angle between path and mag. field
    If ( prof(iprof) % cosbk > 1._JPRB  .Or. &
       & prof(iprof) % cosbk < -1._JPRB      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid cosbk"//sprof)
    End If
  End If

  !1.1 surface variables
  !---------------------

  ! Pressure
  If ( prof(iprof) % s2m % p > pmax .Or. &
     & prof(iprof) % s2m % p < pmin      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid surface pressure"//sprof)
  End If

  ! 2m air temperature
  If ( prof(iprof) % s2m % t > tmax .Or. &
     & prof(iprof) % s2m % t < tmin ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid 2m air temperature"//sprof)
  End If

  ! 2m water vapour - only used if opts%rt_all%use_q2m is TRUE
  If ( opts%rt_all%use_q2m ) Then
    If ( prof(iprof) % s2m % q > qmax .Or. &
       & prof(iprof) % s2m % q < qmin      ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid 2m water vapour"//sprof)
    End If
  End If

  !  surface wind speed
  wind = sqrt(&
          & prof(iprof) % s2m % u * prof(iprof) % s2m % u + &
          & prof(iprof) % s2m % v * prof(iprof) % s2m % v   )
  If ( wind > wmax .Or. &
     & wind < 0._JPRB      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid 10m wind speed"//sprof)
  End If

  If (opts%rt_ir%addsolar) Then
    If ( prof(iprof) % s2m % wfetc <= 0._JPRB .And. &
         prof(iprof) % skin % surftype == surftype_sea ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid wfetc"//sprof)
    End If
  End If

  ! surface skin temperature
  If ( prof(iprof) % skin % t > tmax .Or. &
     & prof(iprof) % skin % t < tmin      ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid skin surface temperature"//sprof)
  End If

  ! surface type
  If ( prof(iprof) % skin % surftype < 0 .Or. &
     & prof(iprof) % skin % surftype > nsurftype ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid surface type"//sprof)
  End If

  ! water type
  If ( prof(iprof) % skin % watertype < 0 .Or. &
     & prof(iprof) % skin % watertype > nwatertype ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid water type"//sprof)
  End If

 ! snow fraction
  If ( prof(iprof) % snow_frac < 0._jprb .Or. &
     & prof(iprof) % snow_frac > 1._jprb ) Then
    ERR = ERRORSTATUS_FATAL
    THROWM( ERR .NE. 0 , "invalid snow fraction"//sprof)
  End If

  !1.2 atmospheric variables
  !-------------------------

  ! Predictors are calculated on *all* levels so check
  ! the hard limits on every level to avoid errors.

  ! temperature
  ltest = (prof(iprof) % t(:) > tmax)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input temperature profile exceeds allowed maximum:", &
      (/tmax/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % t(:), mask=ltest))
  End If

  ltest = (prof(iprof) % t(:) < tmin)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input temperature profile exceeds allowed minimum:", &
      (/tmin/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % t(:), mask=ltest))
  End If
  THROWM( ERR .NE. 0 , "some invalid atmospheric temperature"//sprof)

  ! water vapour
  ltest = (prof(iprof) % q(:) > qmax)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input water vapour profile exceeds allowed maximum:", &
      (/qmax/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % q(:), mask=ltest))
  End If

  ltest = (prof(iprof) % q(:) < qmin)
  If (Any(ltest)) Then
    ERR = ERRORSTATUS_FATAL
    Call print_info("Input water vapour profile exceeds allowed minimum:", &
      (/qmin/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % q(:), mask=ltest))
  End If
  THROWM( ERR .NE. 0 , "some invalid atmospheric water vapour"//sprof)

  ! ozone
  If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
    ltest = (prof(iprof) % o3(:) > o3max)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input ozone profile exceeds allowed maximum:", &
        (/o3max/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % o3(:), mask=ltest))
    End If

    ltest = (prof(iprof) % o3(:) < o3min)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input ozone profile exceeds allowed minimum:", &
        (/o3min/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % o3(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric ozone"//sprof)
  End If

  ! CO2
  If ( opts%rt_ir%co2_Data .And. coef % nco2 > 0) Then
    ltest = (prof(iprof) % co2(:) > co2max)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO2 profile exceeds allowed maximum:", &
        (/co2max/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co2(:), mask=ltest))
    End If

    ltest = (prof(iprof) % co2(:) < co2min)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO2 profile exceeds allowed minimum:", &
        (/co2min/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co2(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric CO2"//sprof)
  End If

  ! CO
  If ( opts%rt_ir%co_Data .And. coef % nco > 0) Then
    ltest = (prof(iprof) % co(:) > comax)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO profile exceeds allowed maximum:", &
        (/comax/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co(:), mask=ltest))
    End If

    ltest = (prof(iprof) % co(:) < comin)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CO profile exceeds allowed minimum:", &
        (/comin/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric CO"//sprof)
  End If

  ! N2O
  If ( opts%rt_ir%n2o_Data .And. coef % nn2o > 0) Then
    ltest = (prof(iprof) % n2o(:) > n2omax)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input N2O profile exceeds allowed maximum:", &
        (/n2omax/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % n2o(:), mask=ltest))
    End If

    ltest = (prof(iprof) % n2o(:) < n2omin)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input N2O profile exceeds allowed minimum:", &
        (/n2omin/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % n2o(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric N2O"//sprof)
  End If

  ! CH4
  If ( opts%rt_ir%ch4_Data .And. coef % nch4 > 0) Then
    ltest = (prof(iprof) % ch4(:) > ch4max)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CH4 profile exceeds allowed maximum:", &
        (/ch4max/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % ch4(:), mask=ltest))
    End If

    ltest = (prof(iprof) % ch4(:) < ch4min)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input CH4 profile exceeds allowed minimum:", &
        (/ch4min/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % ch4(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric CH4"//sprof)
  End If

  ! cloud liquid water
  If ( opts%rt_mw%clw_Data ) Then
    ltest = (prof(iprof) % clw(:) > clwmax)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input cloud liquid water profile exceeds allowed maximum:", &
        (/clwmax/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % clw(:), mask=ltest))
    End If

    ltest = (prof(iprof) % clw(:) < clwmin)
    If (Any(ltest)) Then
      ERR = ERRORSTATUS_FATAL
      Call print_info("Input cloud liquid water profile exceeds allowed minimum:", &
        (/clwmin/), pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % clw(:), mask=ltest))
    End If
    THROWM( ERR .NE. 0 , "some invalid atmospheric cloud liquid water"//sprof)
  Endif


  ! Cloud parameterisations
  ! Cannot check cloud/cfrac/aerosol profiles as they are not interpolated onto coef levels
  If ( opts%rt_ir%addclouds .And. .Not. opts%rt_ir%user_cld_opt_param ) Then
    If ( prof(iprof) % ish < 1_jpim .Or. prof(iprof) % ish > nish ) Then
      ERR = ERRORSTATUS_FATAL
      THROWM( ERR .NE. 0 , "invalid ice particle shape (ish)"//sprof)
    End If

    If ( prof(iprof) % ish < nish ) Then ! Not Baran scheme
      If ( prof(iprof) % idg < 1_jpim .Or. prof(iprof) % idg > nidg ) Then
        ERR = ERRORSTATUS_FATAL
        THROWM( ERR .NE. 0 , "invalid ice particle parameterisation (idg)"//sprof)
      End If
    End If
  End If

  !-----------------------------
  !2. Check against basis values
  !-----------------------------


    if(.not.opts%rt_ir%pc%addpc)then

      If ( opts%config%apply_reg_limits ) Then
        Do ilev = 1, firstlevel
          If ( prof(iprof) % t(ilev) > coef % lim_prfl_tmax(ilev) ) Then
            prof(iprof) % t(ilev) = coef % lim_prfl_tmax(ilev)
          Else If ( prof(iprof) % t(ilev) < coef % lim_prfl_tmin(ilev) ) Then
            prof(iprof) % t(ilev) = coef % lim_prfl_tmin(ilev)
          End If

          ig = coef % fmv_gas_pos( gas_id_watervapour )
          If ( prof(iprof) % q(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
            prof(iprof) % q(ilev) = coef % lim_prfl_gmax(ilev, ig)
          Else If ( prof(iprof) % q(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
            prof(iprof) % q(ilev) = coef % lim_prfl_gmin(ilev, ig)
          End If
        End Do

        If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
          ig = coef % fmv_gas_pos( gas_id_ozone )
          Do ilev = 1, firstlevel
            If ( prof(iprof) % o3(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
              prof(iprof) % o3(ilev) = coef % lim_prfl_gmax(ilev, ig)
            Else If ( prof(iprof) % o3(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
              prof(iprof) % o3(ilev) = coef % lim_prfl_gmin(ilev, ig)
            End If
          End Do
        End If

        If ( opts%rt_ir%co2_Data .And. coef % nco2 > 0) Then
          ig = coef % fmv_gas_pos( gas_id_co2 )
          Do ilev = 1, firstlevel
            If ( prof(iprof) % co2(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
              prof(iprof) % co2(ilev) = coef % lim_prfl_gmax(ilev, ig)
            Else If ( prof(iprof) % co2(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
              prof(iprof) % co2(ilev) = coef % lim_prfl_gmin(ilev, ig)
            End If
          End Do
        End If

        If ( opts%rt_ir%co_Data .And. coef % nco > 0) Then
          ig = coef % fmv_gas_pos( gas_id_co )
          Do ilev = 1, firstlevel
            If ( prof(iprof) % co(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
              prof(iprof) % co(ilev) = coef % lim_prfl_gmax(ilev, ig)
            Else If ( prof(iprof) % co(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
              prof(iprof) % co(ilev) = coef % lim_prfl_gmin(ilev, ig)
            End If
          End Do
        End If

        If ( opts%rt_ir%n2o_Data .And. coef % nn2o > 0) Then
          ig = coef % fmv_gas_pos( gas_id_n2o )
          Do ilev = 1, firstlevel
            If ( prof(iprof) % n2o(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
              prof(iprof) % n2o(ilev) = coef % lim_prfl_gmax(ilev, ig)
            Else If ( prof(iprof) % n2o(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
              prof(iprof) % n2o(ilev) = coef % lim_prfl_gmin(ilev, ig)
            End If
          End Do
        End If

        If ( opts%rt_ir%ch4_Data .And. coef % nch4 > 0) Then
          ig = coef % fmv_gas_pos( gas_id_ch4 )
          Do ilev = 1, firstlevel
            If ( prof(iprof) % ch4(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
              prof(iprof) % ch4(ilev) = coef % lim_prfl_gmax(ilev, ig)
            Else If ( prof(iprof) % ch4(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
              prof(iprof) % ch4(ilev) = coef % lim_prfl_gmin(ilev, ig)
            End If
          End Do
        End If

      Else

        ltest = .false.

        If ( opts%config%verbose ) Then

          ltest(1:firstlevel) = (prof(iprof) % t(1:firstlevel) > coef % lim_prfl_tmax(1:firstlevel))
          If (Any(ltest)) Then
            Call print_info("Input temperature profile exceeds upper coef limit"//sprof, &
              pack(coef % lim_prfl_tmax(:), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % t(:), mask=ltest))
          End If

          ltest(1:firstlevel) = (prof(iprof) % t(1:firstlevel) < coef % lim_prfl_tmin(1:firstlevel))
          If (Any(ltest)) Then
            Call print_info("Input temperature profile exceeds lower coef limit"//sprof, &
              pack(coef % lim_prfl_tmin(:), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % t(:), mask=ltest))
          End If

          ig = coef % fmv_gas_pos( gas_id_watervapour )
          ltest(1:firstlevel) = (prof(iprof) % q(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig))
          If (Any(ltest)) Then
            Call print_info("Input water vapour profile exceeds upper coef limit"//sprof, &
              pack(coef % lim_prfl_gmax(:, ig), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % q(:), mask=ltest))
          End If

          ltest(1:firstlevel) = (prof(iprof) % q(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig))
          If (Any(ltest)) Then
            Call print_info("Input water vapour profile exceeds lower coef limit"//sprof, &
              pack(coef % lim_prfl_gmin(:, ig), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % q(:), mask=ltest))
          End If

          If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
            ig = coef % fmv_gas_pos( gas_id_ozone )
            ltest(1:firstlevel) = (prof(iprof) % o3(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input ozone profile exceeds upper coef limit"//sprof, &
                pack(coef % lim_prfl_gmax(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % o3(:), mask=ltest))
            End If

            ltest(1:firstlevel) = (prof(iprof) % o3(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input ozone profile exceeds lower coef limit"//sprof, &
                pack(coef % lim_prfl_gmin(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % o3(:), mask=ltest))
            End If
          End If

          If ( opts%rt_ir%co2_Data .And. coef % nco2 > 0) Then
            ig = coef % fmv_gas_pos( gas_id_co2 )
            ltest(1:firstlevel) = (prof(iprof) % co2(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input CO2 profile exceeds upper coef limit"//sprof, &
                pack(coef % lim_prfl_gmax(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co2(:), mask=ltest))
            End If

            ltest(1:firstlevel) = (prof(iprof) % co2(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input CO2 profile exceeds lower coef limit"//sprof, &
                pack(coef % lim_prfl_gmin(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co2(:), mask=ltest))
            End If
          End If

          If ( opts%rt_ir%co_Data .And. coef % nco > 0) Then
            ig = coef % fmv_gas_pos( gas_id_co )
            ltest(1:firstlevel) = (prof(iprof) % co(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input CO profile exceeds upper coef limit"//sprof, &
                pack(coef % lim_prfl_gmax(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co(:), mask=ltest))
            End If

            ltest(1:firstlevel) = (prof(iprof) % co(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input CO profile exceeds lower coef limit"//sprof, &
                pack(coef % lim_prfl_gmin(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % co(:), mask=ltest))
            End If
          End If

          If ( opts%rt_ir%n2o_Data .And. coef % nn2o > 0) Then
            ig = coef % fmv_gas_pos( gas_id_n2o )
            ltest(1:firstlevel) = (prof(iprof) % n2o(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input N2O profile exceeds upper coef limit"//sprof, &
                pack(coef % lim_prfl_gmax(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % n2o(:), mask=ltest))
            End If

            ltest(1:firstlevel) = (prof(iprof) % n2o(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input N2O profile exceeds lower coef limit"//sprof, &
                pack(coef % lim_prfl_gmin(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % n2o(:), mask=ltest))
            End If
          End If

          If ( opts%rt_ir%ch4_Data .And. coef % nch4 > 0) Then
            ig = coef % fmv_gas_pos( gas_id_ch4 )
            ltest(1:firstlevel) = (prof(iprof) % ch4(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input CH4 profile exceeds upper coef limit"//sprof, &
                pack(coef % lim_prfl_gmax(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % ch4(:), mask=ltest))
            End If

            ltest(1:firstlevel) = (prof(iprof) % ch4(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig))
            If (Any(ltest)) Then
              Call print_info("Input CH4 profile exceeds lower coef limit"//sprof, &
                pack(coef % lim_prfl_gmin(:, ig), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % ch4(:), mask=ltest))
            End If
          End If

        End If ! verbose
      End If
    else if(opts%rt_ir%pc%addpc)then
      If ( opts%config%apply_reg_limits ) Then
        Do ilev = 1, firstlevel

          If ( prof(iprof) % t(ilev) > coef_pccomp % lim_pc_prfl_tmax(ilev) ) Then
            prof(iprof) % t(ilev) = coef_pccomp % lim_pc_prfl_tmax(ilev)
          Else If ( prof(iprof) % t(ilev) < coef_pccomp % lim_pc_prfl_tmin(ilev) ) Then
            prof(iprof) % t(ilev) = coef_pccomp % lim_pc_prfl_tmin(ilev)
          End If

          If ( prof(iprof) % q(ilev) > coef_pccomp % lim_pc_prfl_qmax(ilev) ) Then
            prof(iprof) % q(ilev) = coef_pccomp % lim_pc_prfl_qmax(ilev)
          Else If ( prof(iprof) % q(ilev) < coef_pccomp % lim_pc_prfl_qmin(ilev) ) Then
            prof(iprof) % q(ilev) = coef_pccomp % lim_pc_prfl_qmin(ilev)
          End If
        End Do

        If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
          Do ilev = 1, firstlevel
            If ( prof(iprof) % o3(ilev) > coef_pccomp % lim_pc_prfl_ozmax(ilev) ) Then
              prof(iprof) % o3(ilev) = coef_pccomp % lim_pc_prfl_ozmax(ilev)
            Else If ( prof(iprof) % o3(ilev) < coef_pccomp % lim_pc_prfl_ozmin(ilev) ) Then
              prof(iprof) % o3(ilev) = coef_pccomp % lim_pc_prfl_ozmin(ilev)
            End If
          End Do
        End If

        if( prof(iprof) % s2m % p < coef_pccomp % lim_pc_prfl_pmin) Then
          prof(iprof) % s2m % p=coef_pccomp % lim_pc_prfl_pmin
        else if(prof(iprof) % s2m % p > coef_pccomp % lim_pc_prfl_pmax) Then
          prof(iprof) % s2m % p=coef_pccomp % lim_pc_prfl_pmax
        endif

        if( prof(iprof) % s2m % t < coef_pccomp % lim_pc_prfl_tsmin) Then
          prof(iprof) % s2m % t=coef_pccomp % lim_pc_prfl_tsmin
        else if(prof(iprof) % s2m % t > coef_pccomp % lim_pc_prfl_tsmax) Then
          prof(iprof) % s2m % t=coef_pccomp % lim_pc_prfl_tsmax
        endif

        if( prof(iprof) % skin % t < coef_pccomp % lim_pc_prfl_skmin) Then
          prof(iprof) % skin % t=coef_pccomp % lim_pc_prfl_skmin
        else if(prof(iprof) % skin % t > coef_pccomp % lim_pc_prfl_skmax) Then
          prof(iprof) % skin % t=coef_pccomp % lim_pc_prfl_skmax
        endif

        wind = sqrt(&
          & prof(iprof) % s2m % u * prof(iprof) % s2m % u + &
          & prof(iprof) % s2m % v * prof(iprof) % s2m % v   )

        if( wind < coef_pccomp % lim_pc_prfl_wsmin) Then
          prof(iprof) % s2m % u=sqrt(coef_pccomp % lim_pc_prfl_wsmin**2/2._jprb)
          prof(iprof) % s2m % v=sqrt(coef_pccomp % lim_pc_prfl_wsmin**2/2._jprb)
        else if(wind > coef_pccomp % lim_pc_prfl_wsmax) Then
          prof(iprof) % s2m % u=sqrt(coef_pccomp % lim_pc_prfl_wsmax**2/2._jprb)
          prof(iprof) % s2m % v=sqrt(coef_pccomp % lim_pc_prfl_wsmax**2/2._jprb)
        endif

      else

        If ( opts%config%verbose ) Then

          ltest = .false.

          ltest(1:firstlevel) = (prof(iprof) % t(1:firstlevel) > coef_pccomp % lim_pc_prfl_tmax(1:firstlevel))
          If (Any(ltest)) Then
            Call print_info("PC-RTTOV: Input temperature profile exceeds upper coef limit"//sprof, &
              pack(coef_pccomp % lim_pc_prfl_tmax(:), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % t(:), mask=ltest))
          End If

          ltest(1:firstlevel) = (prof(iprof) % t(1:firstlevel) < coef_pccomp % lim_pc_prfl_tmin(1:firstlevel))
          If (Any(ltest)) Then
            Call print_info("PC-RTTOV: Input temperature profile exceeds lower coef limit"//sprof, &
              pack(coef_pccomp % lim_pc_prfl_tmin(:), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % t(:), mask=ltest))
          End If

          ig = coef % fmv_gas_pos( gas_id_watervapour )
          ltest(1:firstlevel) = (prof(iprof) % q(1:firstlevel) > coef_pccomp % lim_pc_prfl_qmax(1:firstlevel))
          If (Any(ltest)) Then
            Call print_info("PC-RTTOV: Input water vapour profile exceeds upper coef limit"//sprof, &
              pack(coef_pccomp % lim_pc_prfl_qmax(:), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % q(:), mask=ltest))
          End If

          ltest(1:firstlevel) = (prof(iprof) % q(1:firstlevel) < coef_pccomp % lim_pc_prfl_qmin(1:firstlevel))
          If (Any(ltest)) Then
            Call print_info("PC-RTTOV: Input water vapour profile exceeds lower coef limit"//sprof, &
              pack(coef_pccomp % lim_pc_prfl_qmin(:), mask=ltest), &
              pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % q(:), mask=ltest))
          End If

          If ( opts%rt_ir%ozone_Data .And. coef % nozone > 0) Then
            ig = coef % fmv_gas_pos( gas_id_ozone )
            ltest(1:firstlevel) = (prof(iprof) % o3(1:firstlevel) > coef_pccomp % lim_pc_prfl_ozmax(1:firstlevel))
            If (Any(ltest)) Then
              Call print_info("PC-RTTOV: Input ozone profile exceeds upper coef limit"//sprof, &
                pack(coef_pccomp % lim_pc_prfl_ozmax(:), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % o3(:), mask=ltest))
            End If

            ltest(1:firstlevel) = (prof(iprof) % o3(1:firstlevel) < coef_pccomp % lim_pc_prfl_ozmin(1:firstlevel))
            If (Any(ltest)) Then
              Call print_info("PC-RTTOV: Input ozone profile exceeds lower coef limit"//sprof, &
                pack(coef_pccomp % lim_pc_prfl_ozmin(:), mask=ltest), &
                pack(prof(iprof) % p(:), mask=ltest), pack(prof(iprof) % o3(:), mask=ltest))
            End If
          End If

          if( (prof(iprof) % s2m % p < coef_pccomp % lim_pc_prfl_pmin).or. &
          & (prof(iprof) % s2m % p > coef_pccomp % lim_pc_prfl_pmax)) Then
            msg = "PC-RTTOV: surface pressure outside limits"//sprof
            WARN(msg)
          endif

          if( (prof(iprof) % s2m % t < coef_pccomp % lim_pc_prfl_tsmin).or. &
              & (prof(iprof) % s2m % t > coef_pccomp % lim_pc_prfl_tsmax)) Then
            msg = "PC-RTTOV: surface temperature outside limits"//sprof
            WARN(msg)
          endif

          if( (prof(iprof) % skin % t < coef_pccomp % lim_pc_prfl_skmin).or.   &
              & (prof(iprof) % skin % t > coef_pccomp % lim_pc_prfl_skmax)) Then
            msg = "PC-RTTOV: skin temperature outside limits"//sprof
            WARN(msg)
          endif

          wind = sqrt(&
            & prof(iprof) % s2m % u * prof(iprof) % s2m % u + &
            & prof(iprof) % s2m % v * prof(iprof) % s2m % v   )

          if( (wind < coef_pccomp % lim_pc_prfl_wsmin).or.  &
              & (wind > coef_pccomp % lim_pc_prfl_wsmax)) Then
            msg = "PC-RTTOV: 10m wind speed outside limits"//sprof
            WARN(msg)
          endif

        EndIf ! verbose

      endif

    Endif
enddo

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT',1_jpim,ZHOOK_HANDLE)

CATCH

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT',1_jpim,ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE print_info(msg1, limits, levels, values)
    CHARACTER(LEN=*), INTENT(IN) :: msg1
    REAL(KIND=jprb),  INTENT(IN) :: limits(:)
    REAL(KIND=jprb),  INTENT(IN) :: levels(:)
    REAL(KIND=jprb),  INTENT(IN) :: values(:)

    CHARACTER(LEN=256) :: msg2
    INTEGER(KIND=jpim) :: imax, lmax
TRY
    imax = MIN(10, SIZE(levels))
    lmax = MIN(imax, SIZE(limits))
! For OpenMP only: Fortran I/O is not thread-safe
!$OMP CRITICAL
    WARN(msg1)
    WRITE(msg2, '(a,10f10.4)') 'Limit   = ',limits(1:lmax)
    INFO(TRIM(msg2))
    WRITE(msg2, '(a,10f10.4)') 'p (hPa) = ',levels(1:imax)
    INFO(TRIM(msg2))
    WRITE(msg2, '(a,10f10.4)') 'Value   = ',values(1:imax)
    INFO(TRIM(msg2))
!$OMP END CRITICAL
CATCH
  END SUBROUTINE print_info

End Subroutine rttov_checkinput
