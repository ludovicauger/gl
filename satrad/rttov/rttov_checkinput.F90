!
Subroutine rttov_checkinput( &
      & prof,        &! inout
      & coef,        &! in
      & errorstatus ) ! out 
  ! Description:
  ! Check input profile/angles
  ! (i)  Are physically realistic
  ! (ii) Profile values are within the basis set used to
  !      generate the coefficients
  ! Unphysical values return a fatal error status
  ! Profile values outside the basis set return a warning status
  ! 
  ! The number of warning messages is limited to "check_input_nwarn_max"
  !   in order to prevent excessive logs.
  ! This concerns only warnings not fatal errors.
  ! When the maximum number of warnings is reached, 
  !   the message "....... more warnings remains, last message" is
  !   send and all new "warning profiles" are considered as good 
  !   ones and the return error status is set to success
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
        & errorstatus_success ,&
        & errorstatus_warning ,&
        & errorstatus_fatal   ,&
        & nsurftype           ,&
        & nwatertype          ,&
        & gas_id_watervapour  ,&
        & gas_id_ozone        ,&
        & gas_id_co2          ,&
        & gas_id_co           ,&
        & gas_id_ch4          ,&
        & gas_id_n2o          ,&
        & tmax                ,&
        & tmin                ,&
        & qmax                ,&
        & qmin                ,&
        & o3max               ,&
        & o3min               ,&
        & co2max              ,&
        & co2min              ,&
        & comax              ,&
        & comin              ,&
        & n2omax              ,&
        & n2omin              ,&
        & ch4max              ,&
        & ch4min              ,&
        & clwmax              ,&
        & clwmin              ,&
        & pmax                ,&
        & pmin                ,&
        & wmax                ,&
        & zenmax              ,&
        & ctpmax              ,&
        & ctpmin              ,&
        & apply_reg_limits
 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type 

  Use rttov_global, Only: &
        & verbose_checkinput_warnings


  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB

  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(in):
  Type(profile_Type), Intent (inout) :: prof    ! input profiles
  Type( rttov_coef ), Intent (in) :: coef    ! coefficients

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code

!INTF

#include "rttov_errorreport.h"


  !local variables:
  Real(Kind=jprb)    :: wind
  Real(Kind=jprb)    :: dp( coef % nlevels )
  Character (len=80) :: errMessage
  Character (len=16) :: NameOfRoutine = 'rttov_checkinput'
  Integer(Kind=jpim) :: firstlevel,ilev
  Integer(Kind=jpim) :: ig          ! gas number

REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !- End of header --------------------------------------------------------

  !-------------
  !0. Initialize
  !-------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT',0_jpim,ZHOOK_HANDLE)
  errorstatus = errorstatus_success

  !determine first pressure level above the surface (note levels are top down)
  Do firstlevel = coef % nlevels, 1, -1
     If ( coef % ref_prfl_p(firstlevel) <= prof % s2m % p ) Exit
  End Do

  ! Compare Profile Levels and Model Levels
  If ( prof % nlevels /= coef % nlevels ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid profile number of levels" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  dp(:) = abs ( coef % ref_prfl_p(:) - prof % p(:) ) / coef % ref_prfl_p(:)
  If ( Any( dp > 0.01_JPRB ) ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid profile pressure levels" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  !------------------------------
  !1. Check for unphysical values
  !------------------------------
  ! zenith angle
  If ( prof % zenangle > zenmax .Or. &
        & prof % zenangle < 0._JPRB          ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid zenith angle" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! Cloud Top Pressure
  If ( prof % ctp > ctpmax .Or. &
        & prof % ctp < ctpmin      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid cloud top pressure" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! Cloud Fraction
  If ( prof % cfraction > 100._JPRB .Or. &
        & prof % cfraction < 0._JPRB        ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid cloud fraction" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  !1.1 surface variables
  !---------------------

  ! Pressure
  If ( prof % s2m % p > pmax .Or. &
        & prof % s2m % p < pmin      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid surface pressure" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! 2m air temperature
  If ( prof % s2m % t    > tmax .Or. &
        & prof % s2m % t    < tmin ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid 2m air temperature" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! 2m water vapour
  If ( prof % s2m % q > qmax .Or. &
        & prof % s2m % q < qmin      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid 2m water vapour" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  !  surface wind speed
  wind = sqrt(&
         & prof % s2m % u * prof % s2m % u + &
         & prof % s2m % v * prof % s2m % v   ) 
  If ( wind > wmax .Or. &
        & wind < 0._JPRB      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid 2m wind speed" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! surface skin temperature
  If ( prof % skin % t > tmax .Or. &
        & prof % skin % t < tmin      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid skin surface temperature" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! surface type
  If ( prof % skin % surftype < 0 .Or. prof % skin % surftype > nsurftype ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "some invalid surface type" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If
  ! water type
  If ( prof % skin % watertype < 0 .Or. prof % skin % watertype > nwatertype ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "some invalid water type" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  !1.2 atmospheric variables
  !-------------------------

  ! temperature
  If ( Any( prof % t(1:firstlevel) > tmax ) .Or. &
        & Any( prof % t(1:firstlevel) < tmin )      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "some invalid atmospheric temperature" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! water vapour
  If ( Any( prof % q(1:firstlevel) > qmax ) .Or. &
       & Any( prof % q(1:firstlevel) < qmin )      ) Then 
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "some invalid atmospheric water vapour" )' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! ozone
  If ( prof % ozone_Data .And. coef % nozone > 0) Then
     If ( Any( prof % o3(1:firstlevel) > o3max ) .Or. &
          & Any( prof % o3(1:firstlevel) < o3min )      ) Then 
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric ozone" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  ! CO2
  If ( prof % co2_Data .And. coef % nco2 > 0) Then
     If ( Any( prof % co2(1:firstlevel) > co2max ) .Or. &
           & Any( prof % co2(1:firstlevel) < co2min )      ) Then 
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric CO2" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  ! CO
  If ( prof % co_Data .And. coef % nco > 0) Then
     If ( Any( prof % co(1:firstlevel) > comax ) .Or. &
           & Any( prof % co(1:firstlevel) < comin )      ) Then 
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric CO" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  ! N2O
  If ( prof % n2o_Data .And. coef % nn2o > 0) Then
     If ( Any( prof % n2o(1:firstlevel) > n2omax ) .Or. &
           & Any( prof % n2o(1:firstlevel) < n2omin )      ) Then 
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric N2O" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  ! CH4
  If ( prof % ch4_Data .And. coef % nch4 > 0) Then
     If ( Any( prof % ch4(1:firstlevel) > ch4max ) .Or. &
           & Any( prof % ch4(1:firstlevel) < ch4min )      ) Then 
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric CH4" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  ! cloud liquid water
  If ( prof % clw_Data ) Then
     If ( Any( prof % clw(1:firstlevel) > clwmax ) .Or. &
           & Any( prof % clw(1:firstlevel) < clwmin )      ) Then 
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid cloud liquid water" )' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  !-----------------------------
  !2. Check against basis values
  !-----------------------------


  If ( errorstatus /= errorstatus_fatal ) Then

    If ( apply_reg_limits ) Then
       Do ilev = 1, firstlevel 
         If ( prof % t(ilev) > coef % lim_prfl_tmax(ilev) ) Then
           prof % t(ilev) = coef % lim_prfl_tmax(ilev)
         Else If ( prof % t(ilev) < coef % lim_prfl_tmin(ilev) ) Then
           prof % t(ilev) = coef % lim_prfl_tmin(ilev)
         End If

         ig = coef % fmv_gas_pos( gas_id_watervapour )
         If ( prof % q(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
           prof % q(ilev) = coef % lim_prfl_gmax(ilev, ig)
         Else If ( prof % q(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
           prof % q(ilev) = coef % lim_prfl_gmin(ilev, ig)
         End If
       End Do

       If ( prof % ozone_Data .And. coef % nozone > 0) Then
         ig = coef % fmv_gas_pos( gas_id_ozone )
         Do ilev = 1, firstlevel 
           If ( prof % o3(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
             prof % o3(ilev) = coef % lim_prfl_gmax(ilev, ig)
           Else If ( prof % o3(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
             prof % o3(ilev) = coef % lim_prfl_gmin(ilev, ig)
           End If
         End Do
       End If

       If ( prof % co2_Data .And. coef % nco2 > 0) Then
         ig = coef % fmv_gas_pos( gas_id_co2 )
         Do ilev = 1, firstlevel 
           If ( prof % co2(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
             prof % co2(ilev) = coef % lim_prfl_gmax(ilev, ig)
           Else If ( prof % co2(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
             prof % co2(ilev) = coef % lim_prfl_gmin(ilev, ig)
           End If
         End Do
       End If

       If ( prof % co_Data .And. coef % nco > 0) Then
         ig = coef % fmv_gas_pos( gas_id_co )
         Do ilev = 1, firstlevel 
           If ( prof % co(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
             prof % co(ilev) = coef % lim_prfl_gmax(ilev, ig)
           Else If ( prof % co(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
             prof % co(ilev) = coef % lim_prfl_gmin(ilev, ig)
           End If
         End Do
       End If 

       If ( prof % n2o_Data .And. coef % nn2o > 0) Then
         ig = coef % fmv_gas_pos( gas_id_n2o )
         Do ilev = 1, firstlevel 
           If ( prof % n2o(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
             prof % n2o(ilev) = coef % lim_prfl_gmax(ilev, ig)
           Else If ( prof % n2o(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
             prof % n2o(ilev) = coef % lim_prfl_gmin(ilev, ig)
           End If
         End Do
       End If

       If ( prof % ch4_Data .And. coef % nch4 > 0) Then
         ig = coef % fmv_gas_pos( gas_id_ch4 )
         Do ilev = 1, firstlevel 
           If ( prof % ch4(ilev) > coef % lim_prfl_gmax(ilev, ig) ) Then
             prof % ch4(ilev) = coef % lim_prfl_gmax(ilev, ig)
           Else If ( prof % ch4(ilev) < coef % lim_prfl_gmin(ilev, ig) ) Then
             prof % ch4(ilev) = coef % lim_prfl_gmin(ilev, ig)
           End If
         End Do
       End If

     Else

       If ( Any( prof % t(1:firstlevel) > coef % lim_prfl_tmax(1:firstlevel) ) .Or. &
             & Any( prof % t(1:firstlevel) < coef % lim_prfl_tmin(1:firstlevel) ) ) Then
          errorstatus = errorstatus_warning
          If ( verbose_checkinput_warnings ) Then
            Write( errMessage, '( "some atmospheric temperature outside coef. limits" )' )
            Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
          End If
       End If

       ig = coef % fmv_gas_pos( gas_id_watervapour )
       If ( Any( prof % q(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig) ) .Or. &
            & Any( prof % q(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig) ) ) Then 
          errorstatus = errorstatus_warning
          If ( verbose_checkinput_warnings ) Then
            Write( errMessage, '( "some atmospheric water vapour outside coef. limits" )' )
            Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
          End If
       End If 

       If ( prof % ozone_Data .And. coef % nozone > 0) Then
          ig = coef % fmv_gas_pos( gas_id_ozone )
          If ( Any( prof % o3(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig) ) .Or. &
               & Any( prof % o3(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig) ) ) Then 
             errorstatus = errorstatus_warning
             If ( verbose_checkinput_warnings ) Then
               Write( errMessage, '( "some atmospheric ozone outside coef. limits" )' )
               Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
             End If
          End If
       End If

       If ( prof % co2_Data .And. coef % nco2 > 0) Then
          ig = coef % fmv_gas_pos( gas_id_co2 )
          If ( Any( prof % co2(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig) ) .Or. &
                & Any( prof % co2(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig) ) ) Then
            errorstatus = errorstatus_warning
            If ( verbose_checkinput_warnings ) Then
              Write( errMessage, '( "some atmospheric CO2 outside coef. limits" )' )
              Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
            End If
          End If
       End If

       If ( prof % co_Data .And. coef % nco > 0) Then
          ig = coef % fmv_gas_pos( gas_id_co )
          If ( Any( prof % co(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig) ) .Or. &
                & Any( prof % co(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig) ) ) Then
            errorstatus = errorstatus_warning
            If ( verbose_checkinput_warnings ) Then
              Write( errMessage, '( "some atmospheric CO outside coef. limits" )' )
              Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
            End If
          End If
       End If

       If ( prof % n2o_Data .And. coef % nn2o > 0) Then
          ig = coef % fmv_gas_pos( gas_id_n2o )
          If ( Any( prof % n2o(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig) ) .Or. &
                & Any( prof % n2o(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig) ) ) Then
            errorstatus = errorstatus_warning
            If ( verbose_checkinput_warnings ) Then
              Write( errMessage, '( "some atmospheric N2O outside coef. limits" )' )
              Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
            End If
          End If
       End If

       If ( prof % ch4_Data .And. coef % nch4 > 0) Then
          ig = coef % fmv_gas_pos( gas_id_ch4 )
          If ( Any( prof % ch4(1:firstlevel) > coef % lim_prfl_gmax(1:firstlevel, ig) ) .Or. &
                & Any( prof % ch4(1:firstlevel) < coef % lim_prfl_gmin(1:firstlevel, ig) ) ) Then
            errorstatus = errorstatus_warning
            If ( verbose_checkinput_warnings ) Then
              Write( errMessage, '( "some atmospheric CH4 outside coef. limits" )' )
              Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
            End If
          End If
       End If

     End If

  End If
IF (LHOOK) CALL DR_HOOK('RTTOV_CHECKINPUT',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_checkinput
