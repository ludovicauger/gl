Subroutine rttov_calcbt_tl( &
      & nfrequencies,    &! in
      & nchannels,       &! in
      & channels,        &! in
      & polarisations,   &! in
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
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:

  Use rttov_types, only : &
        & rttov_coef     ,&
        & radiance_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim), Intent(in)         :: nfrequencies
  Integer(Kind=jpim), Intent(in)         :: nchannels
  Integer(Kind=jpim), Intent(in)         :: channels(nfrequencies)
  Integer(Kind=jpim), Intent(in)         :: polarisations(nchannels,3)
  Type(rttov_coef),    Intent(in)    :: coeffs
  Type(radiance_Type), Intent(in)    :: rad  ! rad%total rad%clear
  Type(radiance_Type), Intent(inout) :: rad_tl
    ! input  rad_tl%total  and rad_tl%clear
    ! output rad_tl%bt     and rad_tl%bt_clear

  !local variables:
  Real(Kind=jprb) :: tstar
  Real(Kind=jprb) :: tstar_tl
  Real(Kind=jprb) :: radtotal, radclear
  Real(Kind=jprb) :: coeffs_ff_bcs_chan
  Integer(Kind=jpim) :: chan,i,npol,ipol,ipz
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !-------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_TL',0,ZHOOK_HANDLE)
  Do i = 1, nfrequencies
     chan = channels(i)
     ipol = polarisations(i, 1)
     npol = polarisations(i, 3)

! Opt NEC
     coeffs_ff_bcs_chan = 1.d0 / coeffs%ff_bcs(chan)


! ipz=1
      ! total radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(ipol)
      radtotal = rad%total(ipol)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(ipol) 
      rad_tl%bt(ipol) = tstar_tl * coeffs_ff_bcs_chan
      !clear radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(ipol)
      radclear = rad%clear(ipol)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(ipol) 
      rad_tl%bt_clear(ipol) = tstar_tl * coeffs_ff_bcs_chan

     if (npol .ge.2) then

! ipz=2
      ! total radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(ipol+1)
      radtotal = rad%total(ipol+1)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(ipol+1) 
      rad_tl%bt(ipol+1) = tstar_tl * coeffs_ff_bcs_chan
      !clear radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(ipol+1)
      radclear = rad%clear(ipol+1)
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(ipol+1) 
      rad_tl%bt_clear(ipol+1) = tstar_tl * coeffs_ff_bcs_chan

     if (npol .ge.3) then

     Do ipz = 3, npol
      ! total radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt(ipol+ipz-1)
      radtotal = rad%total(ipol+ipz-1)
          tstar = tstar + coeffs%ff_bcs(chan) * 0.5*(rad%bt(ipol) + rad%bt(ipol+1))
          radtotal = radtotal + 0.5*(rad%total(ipol) + rad%total(ipol+1))
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radtotal * ( radtotal + coeffs%planck1(chan) ))&
          & * rad_tl%total(ipol+ipz-1) 
      rad_tl%bt(ipol+ipz-1) = tstar_tl * coeffs_ff_bcs_chan

      !clear radiance
      ! T star for direct model
      tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(ipol+ipz-1)
      radclear = rad%clear(ipol+ipz-1)
         tstar = tstar + coeffs%ff_bcs(chan) * 0.5*(rad%bt_clear(ipol) + rad%bt_clear(ipol+1))
         radclear = radclear + 0.5*(rad%clear(ipol) + rad%clear(ipol+1))
      ! TL
      tstar_tl = coeffs%planck1(chan) * tstar**2 /&
          & ( coeffs%planck2(chan) * radclear * ( radclear + coeffs%planck1(chan) ))&
          & * rad_tl%clear(ipol+ipz-1) 
      rad_tl%bt_clear(ipol+ipz-1) = tstar_tl * coeffs_ff_bcs_chan
     End Do
    EndIf
   EndIf
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_TL',1,ZHOOK_HANDLE)

End Subroutine rttov_calcbt_tl
