!
Subroutine rttov_calcbt( &
      & nchannels,      &! in
      & channels,       &! in
      & coeffs,         &! in
      & rad            ) ! inout 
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
  ! 1.0    01/12/2002  New F90 code with structures (P Brunel A Smith)
  !                      based on BRIGV of previous RTTOV versions
  ! 1.1    02/01/2003  Comments added (R Saunders)
  ! 1.2    08/01/2004  Polarisation added (S English)
  ! 1.3    28/02/2004  Improved vectorisation (D Dent)
  ! 1.4    26/01/2007  Removed polarisation (R Saunders)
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
        & rttov_coef        ,&
        & radiance_Type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in) :: nchannels          ! Number of processed radiances
  Integer(Kind=jpim),  Intent(in) :: channels(nchannels)! Array of channel indices.
  Type(rttov_coef),    Intent(in)    :: coeffs             ! Coefficients
  Type(radiance_Type), Intent(inout) :: rad       ! input radiances and output BT

!INTF

  ! radiances are expressed in mw/cm-1/ster/sq.m
  ! and temperatures in Kelvin

  !local variables:
  Real(Kind=jprb) :: tstore1,tstore2,radtotal,radclear
  Integer(Kind=jpim) :: chan,i,pol_id
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT',0_jpim,ZHOOK_HANDLE)
  If (coeffs % id_sensor /= sensor_id_po )Then    ! All no polarimetric sensors   
    Do i = 1, nchannels
     chan = channels(i)
     tstore1 = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/rad%total(i) )
     tstore2 = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/rad%clear(i) )
     rad%bt(i) = ( tstore1 - coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
     rad%bt_clear(i) = ( tstore2-coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
    End Do

Else  ! Special case for polarimetric radiometers
! Add average of 1st two elements of Stokes vector to differences in
! 3rd/4th before conversion to BT and subtract after conversion
    Do i = 1, nchannels
     chan = channels(i)
     pol_id = coeffs % fastem_polar(chan) + 1_jpim
     If (pol_id == 6_jpim)Then  ! 3rd element
       radtotal = rad%total(i) + 0.5_jprb*(rad%total(i-2) + rad%total(i-1))
       radclear = rad%clear(i) + 0.5_jprb*(rad%clear(i-2) + rad%clear(i-1))
       tstore1 = coeffs%planck2(chan) / Log(1+coeffs%planck1(chan)/radtotal )
       tstore2 = coeffs%planck2(chan) / Log(1+coeffs%planck1(chan)/radclear )
       rad%bt(i) = ( tstore1 - coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
       rad%bt_clear(i) = ( tstore2-coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
       rad%bt(i) = rad%bt(i) - 0.5_jprb * (rad%bt(i-2) + rad%bt(i-1))
       rad%bt_clear(i) = rad%bt_clear(i) - 0.5_jprb * (rad%bt_clear(i-2) + rad%bt_clear(i-1))
     Elseif (pol_id == 7_jpim)Then ! 4th element
       radtotal = rad%total(i) + 0.5_jprb*(rad%total(i-3) + rad%total(i-2))
       radclear = rad%clear(i) + 0.5_jprb*(rad%clear(i-3) + rad%clear(i-2))
       tstore1 = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/radtotal )
       tstore2 = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/radclear )
       rad%bt(i) = ( tstore1 - coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
       rad%bt_clear(i) = ( tstore2-coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
       rad%bt(i) = rad%bt(i) - 0.5_jprb * (rad%bt(i-3) + rad%bt(i-2))
       rad%bt_clear(i) = rad%bt_clear(i) - 0.5_jprb * (rad%bt_clear(i-3) + rad%bt_clear(i-2))
     Else   ! 1st or 2nd element
       tstore1 = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/rad%total(i) )
       tstore2 = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/rad%clear(i) )
       rad%bt(i) = ( tstore1 - coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
       rad%bt_clear(i) = ( tstore2-coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
     Endif
    End Do  
Endif

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT',1_jpim,ZHOOK_HANDLE)
End Subroutine rttov_calcbt
