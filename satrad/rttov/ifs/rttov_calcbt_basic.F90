!
Subroutine rttov_calcbt_basic( &
      & nchannels,      &! in
      & channels,       &! in
      & coeffs,         &! in
      & rad,            &! in
      & tb            ) ! out 
  ! Description:
  ! To convert an array of radiances in many channels
  ! to equivalent black body brightness temperatures.
  ! Planck function is applied with a "central wave number"
  ! Temperature is corrected by "band corrections" coefficients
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
  ! Method: Uses band correction coefficients for each channel
  !         read in from RT coefficient file.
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
  ! Imported Type Definitions:
  Use rttov_const, Only :     &
        & sensor_id_po        
  Use rttov_types, Only : &
        & rttov_coef   
  USE YOMANCS, ONLY : RMDI
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in) :: nchannels          ! Number of processed radiances
  Integer(Kind=jpim),  Intent(in) :: channels(nchannels)! Array of channel indices.
  Type(rttov_coef),    Intent(in)    :: coeffs          ! Coefficients
  Real(Kind=jprb), Intent(in) :: rad(nchannels)         ! input radiances 
  Real(Kind=jprb), Intent(out) :: tb(nchannels)         ! brightness temperature

!INTF

  ! radiances are expressed in mw/cm-1/ster/sq.m
  ! and temperatures in Kelvin

  !local variables:
  Real(Kind=jprb) :: tstore
  Integer(Kind=jpim) :: chan,i
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_BASIC',0,ZHOOK_HANDLE)
 Do i = 1, nchannels
   If ( rad(i) /= RMDI ) Then
     chan = channels(i)
     tstore = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/rad(i) )
     tb(i) = ( tstore - coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
   Else
     tb(i) = RMDI
   EndIf
 End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_BASIC',1,ZHOOK_HANDLE)
End Subroutine rttov_calcbt_basic
