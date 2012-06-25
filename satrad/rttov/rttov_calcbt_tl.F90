Subroutine rttov_calcbt_tl( &
      & nchannels,       &! in
      & channels,        &! in
      & coeffs,          &! in
      & rad,             &! in
      & rad_tl          ) 
  !
  ! Description:
  ! To convert an array of radiances in many channels
  ! to equivalent black body brightness temperatures.
  ! Planck function is applied with a "central wave number"
  ! Temperature is corrected by "band corrections" coefficients
  ! derivative of inverse Planck function with respect to radiance is
  !
  !                             C1 * C2 * Nu**4
  ! B-1'(R,Nu) = --------------------------------------------- dR
  !                     (    C1 * Nu**3) (     C1 * Nu**3 )**2
  !               R**2 *(1 + ----------) ( Ln( ---------- )
  !                     (         R    ) (        R       )
  !
  ! which can be reduced to the following, with
  !  C1 = C1 * Nu**3
  !  C2 = C2 * Nu
  !
  !                  C1 * B-1(R,Nu)**2
  ! B-1'(R,Nu) = ----------------------- dR
  !                  C2 * R * (R + C1)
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
  ! 1.3    29/03/2005  Add end of header comment (J. Cameron)
  ! 1.4    05/02/2007  Remove polarisation (R Saunders)
  ! 1.5    08/12/2008  Bug in 3rd/4th stokes code removed (R Saunders)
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
  Use rttov_types, only : &
        & rttov_coef     ,&
        & radiance_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim), Intent(in)         :: nchannels
  Integer(Kind=jpim), Intent(in)         :: channels(nchannels)
  Type(rttov_coef),    Intent(in)    :: coeffs
  Type(radiance_Type), Intent(in)    :: rad  ! rad%total rad%clear
  Type(radiance_Type), Intent(inout) :: rad_tl
    ! input  rad_tl%total  and rad_tl%clear
    ! output rad_tl%bt     and rad_tl%bt_clear

!INTF

  !local variables:
  Real(Kind=jprb) :: tstar,tstar1,tstar2
  Real(Kind=jprb) :: tstar_tl, tstar1_tl,tstar2_tl
  Real(Kind=jprb) :: radtotal, radclear
  Integer(Kind=jpim) :: chan,i,pol_id
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_TL',0_jpim,ZHOOK_HANDLE)
 If (coeffs % id_sensor /= sensor_id_po )Then    ! All no polarimetric sensors   
  Do i = 1, nchannels
     chan = channels(i)
      ! Clear+cloudy radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
      radtotal = rad%total(i)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(i) 
      rad_tl%bt(i) = tstar_tl / coeffs%ff_bcs(chan)

      !clear radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(i)
      radclear = rad%clear(i)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(i) 
      rad_tl%bt_clear(i) = tstar_tl / coeffs%ff_bcs(chan)
  End Do
 Else  ! Special case for polarimetric radiometers
! Add average of 1st two elements of Stokes vector to differences in
! 3rd/4th before conversion to BT and subtract after conversion
 Do i = 1, nchannels
     chan = channels(i)
     pol_id = coeffs % fastem_polar(chan) + 1_jpim

     If (pol_id == 6_jpim)Then     ! 3rd stoke element
       tstar1 = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
       tstar1 = tstar1 + coeffs%ff_bcs(chan) * 0.5_jprb*(rad%bt(i-2) + rad%bt(i-1))
       tstar2 = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(i)
       tstar2 = tstar2 + coeffs%ff_bcs(chan) * 0.5_jprb*(rad%bt_clear(i-2)+rad%bt_clear(i-1))
       radtotal = rad%total(i) + 0.5_jprb*(rad%total(i-2) + rad%total(i-1))
       radclear = rad%clear(i) + 0.5_jprb*(rad%clear(i-2) + rad%clear(i-1))
 
       tstar1_tl = coeffs%planck1(chan) * tstar1**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(i) 
       rad_tl%bt(i) = tstar1_tl / coeffs%ff_bcs(chan)
       tstar2_tl = coeffs%planck1(chan) * tstar2**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(i) 
       rad_tl%bt_clear(i) = tstar2_tl / coeffs%ff_bcs(chan)

     ElseIf(pol_id == 7_jpim)Then  ! 4th stoke element
       tstar1 = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
       tstar1 = tstar1 + coeffs%ff_bcs(chan) * 0.5_jprb*(rad%bt(i-3) + rad%bt(i-2))
       tstar2 = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(i)
       tstar2 = tstar2 + coeffs%ff_bcs(chan) * 0.5_jprb*(rad%bt_clear(i-3)+rad%bt_clear(i-2))
       radtotal = rad%total(i) + 0.5_jprb*(rad%total(i-3) + rad%total(i-2))
       radclear = rad%clear(i) + 0.5_jprb*(rad%clear(i-3) + rad%clear(i-2))
 
 
       tstar1_tl = coeffs%planck1(chan) * tstar1**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(i) 
       rad_tl%bt(i) = tstar1_tl / coeffs%ff_bcs(chan)
       tstar2_tl = coeffs%planck1(chan) * tstar2**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(i) 
       rad_tl%bt_clear(i) = tstar2_tl / coeffs%ff_bcs(chan)

     Else                          ! 1st/2nd stoke elements
      ! Clear+cloudy radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
      radtotal = rad%total(i)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(i) 
      rad_tl%bt(i) = tstar_tl / coeffs%ff_bcs(chan)
      !clear radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(i)
      radclear = rad%clear(i)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(i) 
      rad_tl%bt_clear(i) = tstar_tl / coeffs%ff_bcs(chan)
     EndIf
  End Do
 Endif
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_TL',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_calcbt_tl
