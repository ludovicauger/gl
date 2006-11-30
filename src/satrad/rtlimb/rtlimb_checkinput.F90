!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_checkinput( &
     prof,       & ! in
     coef,       & ! in
     lrays,      & ! in
     errorstatus ) ! out
  ! Description:
  ! Check input profile/angles 
  ! (i)  Are physically realistic
  ! (ii) Profile values are within the basis set used to 
  !      generate the coefficients
  ! Unphysical values return a fatal error status
  ! Profile values outside the basis set return a warning status
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !
  ! Method: Check input profiles with fixed limits specified
  !         in constants and coeff file.
  !
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  !  1.0      15/03/2004  Original, based on rttov_checkinput, adapted for RTMIPAS (N Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:
  Use rtlimb_const, Only :  &
       errorstatus_success ,&
       errorstatus_warning ,&
       errorstatus_fatal   ,&
       gas_id_watervapour  ,&
       gas_id_ozone        ,&
       gas_id_co2          ,&
       tmax                ,&
       tmin                ,&
       qmax                ,&
       qmin                ,&
       o3max               ,&
       o3min               ,&
       co2max              ,&
       co2min 

  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       profile_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

#include "rtlimb_errorreport.h"

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Type(profile_Type), Intent (in) :: prof    ! input profiles
  Type( rtlimb_coef ),Intent (in) :: coef    ! coefficients 
  Logical,            Intent (in) :: lrays   ! Switch: T-check as ray, 
                                             !         F-check as profile

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code 


  !local variables:
  Character (len=80) :: errMessage
  Character (len=17) :: NameOfRoutine = 'rtlimb_checkinput'
  Integer(Kind=jpim) :: ig          ! gas number
  Integer(Kind=jpim) :: nlevels     ! number of levels
  Integer(Kind=jpim) :: i

  Real(Kind=jprb)    :: zhook_handle

  !- End of header --------------------------------------------------------

  !-------------
  !0. Initialize
  !-------------

  If (lhook) Call dr_hook('RTLIMB_CHECKINPUT',0,zhook_handle)

  errorstatus = errorstatus_success
  
  If( lrays ) Then
    nlevels  = coef % nlevels
  Else
    nlevels  = coef % nlevels/2 + 1
  End If

  ! Compare Profile Levels and Model Levels
  If ( prof % nlevels /= nlevels .And. prof % nlevels /= nlevels + 1 ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid profile number of levels" )' ) 
     Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  If ( Any( abs ( coef % ref_prfl_p(1:nlevels) - prof % p(1:nlevels) ) &
                    / coef % ref_prfl_p(1:nlevels)  > 0.01_jprb ) ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "invalid profile pressure levels" )' ) 
     Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If
 
  !------------------------------
  !1. Check for unphysical values
  !------------------------------

  !1.2 atmospheric variables
  !-------------------------

  ! temperature
  If ( Any( prof % t(:) > tmax ) .Or. &
       Any( prof % t(:) < tmin )      ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "some invalid atmospheric temperature" )' ) 
     Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! water vapour
  If ( Any( prof % q(:) > qmax ) .Or. &
       Any( prof % q(:) < qmin )      ) Then
     errorstatus = errorstatus_fatal
     Write( errMessage, '( "some invalid atmospheric water vapour" )' ) 
     Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
  End If

  ! ozone
  If ( prof % ozone_Data .And. coef % nozone > 0) Then
     If ( Any( prof % o3(:) > o3max ) .Or. &
          Any( prof % o3(:) < o3min )      ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric ozone" )' ) 
        Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif

  ! CO2
  If ( prof % co2_Data .And. coef % nco2 > 0) Then
     If ( Any( prof % co2(:) > co2max ) .Or. &
          Any( prof % co2(:) < co2min )      ) Then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "some invalid atmospheric CO2" )' ) 
        Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If
  Endif


  !-----------------------------
  !2. Check against basis values
  !-----------------------------

  If ( errorstatus /= errorstatus_fatal ) Then

     If ( Any( prof % t(1:nlevels) > coef % lim_prfl_tmax(1:nlevels) ) .Or. &
          Any( prof % t(1:nlevels) < coef % lim_prfl_tmin(1:nlevels) ) ) Then
        errorstatus = errorstatus_warning
        Write( errMessage, '( "some atmospheric temperature outside coef. limits" )' ) 
        Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If

     ig = coef % fmv_gas_pos( gas_id_watervapour )
     If ( Any( prof % q(1:nlevels) > coef % lim_prfl_gmax(1:nlevels, ig) ) .Or. &
          Any( prof % q(1:nlevels) < coef % lim_prfl_gmin(1:nlevels, ig) ) ) Then
        errorstatus = errorstatus_warning
        Write( errMessage, '( "some atmospheric water vapour outside coef. limits" )' ) 
        Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     End If

     If ( prof % ozone_Data .And. coef % nozone > 0) Then
        ig = coef % fmv_gas_pos( gas_id_ozone )
        If ( Any( prof % o3(1:nlevels) > coef % lim_prfl_gmax(1:nlevels, ig) ) .Or. &
             Any( prof % o3(1:nlevels) < coef % lim_prfl_gmin(1:nlevels, ig) ) ) Then
           errorstatus = errorstatus_warning
           Write( errMessage, '( "some atmospheric ozone outside coef. limits" )' ) 
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        End If
     End If

     If ( prof % co2_Data .And. coef % nco2 > 0) Then
        ig = coef % fmv_gas_pos( gas_id_co2 )
        If ( Any( prof % co2(1:nlevels) > coef % lim_prfl_gmax(1:nlevels, ig) ) .Or. &
             Any( prof % co2(1:nlevels) < coef % lim_prfl_gmin(1:nlevels, ig) ) ) Then
           errorstatus = errorstatus_warning
           Write( errMessage, '( "some atmospheric CO2 outside coef. limits" )' ) 
           Call Rtlimb_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        End If
     End If

  End If

  If (lhook) Call dr_hook('RTLIMB_CHECKINPUT',1,zhook_handle)

  Return

End Subroutine rtlimb_checkinput
