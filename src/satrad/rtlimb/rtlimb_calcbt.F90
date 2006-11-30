!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_calcbt( &
     nchannels, & ! in
     channels,  & ! in
     coeffs,    & ! in
     rad        ) ! inout
  ! Description:
  ! To convert an array of radiances in many channels
  ! to equivalent black body brightness temperatures.
  ! Planck function is applied with a "central wave number"
  ! Temperature is corrected by "band corrections" coefficients 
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
  ! Method: Uses band correction coefficients for each channel
  !         read in from RT coefficient file.
  !
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  ! 1.0    04/11/2004  Original, simplified from rttov_calcbt for clear-sky limb view (N. Bormann)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rtlimb_types, Only : &
       rtlimb_coef        ,&
       radiance_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nchannels          ! Number of processed radiances
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)! Array of channel indices.
  Type(rtlimb_coef),   Intent(in)    :: coeffs             ! Coefficients 
  Type(radiance_Type), Intent(inout) :: rad		   ! input radiances and output BT

  ! radiances are expressed in mw/cm-1/ster/sq.m
  ! and temperatures in Kelvin

  !local variables:
  Real(Kind=jprb)    :: tstore
  Integer(Kind=jpim) :: chan,i
  Real(Kind=jprb)    :: zhook_handle

  !- End of header ------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_CALCBT',0,zhook_handle)

  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     chan = channels(i)
     !clear
     If ( rad%clear(i) /= 0.0_jprb ) Then
        tstore = &
           coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/rad%clear(i) )
     Else
        tstore = 0.0_jprb
     End If
     rad%bt_clear(i) = ( tstore-coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
  End Do

  If (lhook) Call dr_hook('RTLIMB_CALCBT',1,zhook_handle)

  Return

End Subroutine rtlimb_calcbt
