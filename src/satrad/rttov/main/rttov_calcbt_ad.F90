Subroutine rttov_calcbt_ad( &
      & nchannels,       &! in
      & channels,        &! in
      & coeffs,          &! in
      & rad,             &! in
      & rad_ad          ) ! inout 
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
  ! 1.5    19/11/2007  Allow input and output of Clear BT and radiance (A Geer)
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
  Type(radiance_Type), Intent(inout) :: rad_ad
    ! output rad_ad%total AND clear
    ! input  rad_ad%bt AND bt_clear

!INTF

  !local variables:
  Real(Kind=jprb) :: tstar
  Real(Kind=jprb) :: tstar_ad
  Real(Kind=jprb) :: radtotal, radclear
  Integer(Kind=jpim) :: chan,i,pol_id
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_AD',0_jpim,ZHOOK_HANDLE)
 If (coeffs % id_sensor /= sensor_id_po )Then    ! All no polarimetric sensors   
  Do i = 1, nchannels
     chan = channels(i)
        ! total radiance
        ! T star for direct model
        tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
        radtotal = rad%total(i)
        ! AD
        tstar_ad = rad_ad%bt(i) / coeffs%ff_bcs(chan)
        rad_ad%total(i) = coeffs%planck1(chan) * tstar**2      /&
                    & ( coeffs%planck2(chan) * radtotal *     &
                       & ( radtotal + coeffs%planck1(chan) ) )&
                    & * tstar_ad 

        ! clear radiance
        ! T star for direct model
        tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(i)
        radclear = rad%clear(i)
        ! AD
        tstar_ad = rad_ad%bt_clear(i) / coeffs%ff_bcs(chan)
        rad_ad%clear(i) = coeffs%planck1(chan) * tstar**2      /&
                    & ( coeffs%planck2(chan) * radclear *     &
                       & ( radclear + coeffs%planck1(chan) ) )&
                    & * tstar_ad 
     End Do
  Else ! polarimetric case
! Add average of 1st two elements of Stokes vector to differences in
! 3rd/4th before conversion to BT and subtract after conversion

  Do i = 1, nchannels
     chan = channels(i)
     pol_id = coeffs % fastem_polar(chan) + 1_jpim
     If (pol_id == 6_jpim)Then  ! 3rd element
        tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
        radtotal = rad%total(i)
        tstar = tstar + coeffs%ff_bcs(chan) * 0.5*(rad%bt(i-2) + rad%bt(i-1))
        radtotal = radtotal + 0.5*(rad%total(i-2) + rad%total(i-1))
        ! AD
        tstar_ad = rad_ad%bt(i) / coeffs%ff_bcs(chan)
        rad_ad%total(i) = coeffs%planck1(chan) * tstar**2      /&
                   & ( coeffs%planck2(chan) * radtotal *     &
                   & ( radtotal + coeffs%planck1(chan) ) )&
                   & * tstar_ad
     ElseIf (pol_id == 7_jpim)Then  ! 4th element
        tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
        radtotal = rad%total(i)
        tstar = tstar + coeffs%ff_bcs(chan) * 0.5*(rad%bt(i-3) + rad%bt(i-2))
        radtotal = radtotal + 0.5*(rad%total(i-3) + rad%total(i-2))
        ! AD
        tstar_ad = rad_ad%bt(i) / coeffs%ff_bcs(chan)
        rad_ad%total(i) = coeffs%planck1(chan) * tstar**2      /&
                   & ( coeffs%planck2(chan) * radtotal *     &
                   & ( radtotal + coeffs%planck1(chan) ) )&
                   & * tstar_ad
     Else
        tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(i)
        radtotal = rad%total(i)
        ! AD
        tstar_ad = rad_ad%bt(i) / coeffs%ff_bcs(chan)
        rad_ad%total(i) = coeffs%planck1(chan) * tstar**2      /&
                    & ( coeffs%planck2(chan) * radtotal *     &
                       & ( radtotal + coeffs%planck1(chan) ) )&
                    & * tstar_ad 
     Endif
  End Do

 Endif
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_AD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_calcbt_ad
