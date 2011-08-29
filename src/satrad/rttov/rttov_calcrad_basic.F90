!
Subroutine rttov_calcrad_basic( &
      & nchannels,      &! in
      & channels,       &! in
      & coeffs,         &! in
      & tb,             &! in
      & rad )            ! out
  ! Description:
  ! To convert an array of atmospheric temperatures
  !   to planck radiances in many channels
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
  ! Method: Uses band correction factors to convert T to radiance
  !         which have been precomputed for each channel and are read from
  !         the RT coefficient file.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:
  Use rttov_const, Only: &
        & tcosmic 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  USE YOMANCS , ONLY : RMDI

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None

  !subroutine arguments:
  Type(rttov_coef),   Intent(in)   :: coeffs   ! coefficients (Planck)
  Integer(Kind=jpim), Intent(in)   :: nchannels  ! Number of processed radiances
  Integer(Kind=jpim), Intent(in)   :: channels(nchannels)  ! Array of channel indices.
  Real(Kind=jprb), Intent(in) :: tb(nchannels)  ! Input brightness temperatures
  Real(Kind=jprb), Intent(out) :: rad(nchannels)  ! Output radiance

!INTF

  ! radiances are expressed in mw/cm-1/ster/sq.m
  ! and temperatures in Kelvin
  !local variables:
  Real(Kind=jprb) :: t_effective    ! effective temperature
  Integer(Kind=jpim) :: chan,i      ! loop indices
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_BASIC',0,ZHOOK_HANDLE)
  Do i = 1, nchannels
     If ( tb(i) /= RMDI .And. tb(i) > 2._JPRB .And. tb(i) < 700._JPRB) Then
       chan = channels(i)
       t_effective = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * tb(i)
       rad(i) = coeffs%planck1(chan) / &
           & ( Exp( coeffs%planck2(chan)/t_effective ) - 1.0_JPRB ) 
     Else
       rad(i) = RMDI
     EndIf
  End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_BASIC',1,ZHOOK_HANDLE)

End Subroutine rttov_calcrad_basic
