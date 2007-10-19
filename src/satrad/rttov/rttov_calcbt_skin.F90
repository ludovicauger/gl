!
Subroutine rttov_calcbt_skin( &
     & nfrequencies,  &! in
     & nchannels,  &! in
     & channels,   &! in
     & polarisations,   &! in
     & coeffs,     &! in
     & sk,         &
     & skbt) ! inout 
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
  !        09/05/2007    the code has been adapted to estimate the land emissivity at microwave frequencies (F. Karbou , N. Bormann)
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only : &
       & rttov_coef        ,&
       & radiance_Type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim), Intent(in) :: nchannels          ! Number of processed radiances
  Integer(Kind=jpim), Intent(in) :: nfrequencies       ! Number of processed radiances
  Integer(Kind=jpim), Intent(in) :: channels(nfrequencies)! Array of channel indices.
  Integer(Kind=jpim), Intent(in) :: polarisations(nchannels, 3)! Array of channel indices.

  Type(rttov_coef),    Intent(in)    :: coeffs             ! Coefficients 

  Real(Kind=JPRB), Intent(inout) :: sk(nchannels)! Array of channel indices.
  Real(Kind=JPRB), Intent(out) :: skbt(nchannels)! Array of channel indices.

  ! radiances are expressed in mw/cm-1/ster/sq.m
  ! and temperatures in Kelvin

  !local variables:
  Real(Kind=jprb) :: tstore
  Integer(Kind=jpim) :: chan,i,ipol,ipz,npol,signrad
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_SKIN',0,ZHOOK_HANDLE)
  Do i = 1, nfrequencies
     chan = channels(i)
     ipol = polarisations(i, 1)
     npol = polarisations(i, 3)
     !total
     Do ipz = 1, npol
        signrad=1
  ! 3rd/4th Stokes vector elements can be negative. To convert correctly
  ! to BT must make positive then convert back to negative afterwards.
  ! Note we do the same thing for rad%clear below.
        if ((sk(ipol+ipz-1).eq.-555.05)) then
           skbt(ipol+ipz-1) = -555.05
        else
           if ((sk(ipol+ipz-1) < 0.0_JPRB).and.(sk(ipol+ipz-1).ne.-555.05)) signrad=-1
           sk(ipol+ipz-1) = sk(ipol+ipz-1)*signrad
           tstore = coeffs%planck2(chan) / Log( 1+coeffs%planck1(chan)/sk(ipol+ipz-1) )
           skbt(ipol+ipz-1) = ( tstore - coeffs%ff_bco(chan) ) / coeffs%ff_bcs(chan)
           skbt(ipol+ipz-1) = skbt(ipol+ipz-1)*signrad
!            if ((skbt(ipol+ipz-1).lt.0).OR.(skbt(ipol+ipz-1).gt.0)) skbt(ipol+ipz-1) = -555.05
      !clear
       endif

       
     End Do
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCBT_SKIN',1,ZHOOK_HANDLE)

End Subroutine rttov_calcbt_skin
