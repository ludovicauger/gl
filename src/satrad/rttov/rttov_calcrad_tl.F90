Subroutine rttov_calcrad_tl( &
      & nchannels,       &! in
      & nprofiles,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & profiles,        &! in
      & profiles_tl,     &! in
      & coeffs,          &! in
      & rad_skin,        &! in
      & rad_surfair,     &! in
      & rad_layer,       &! in
      & rad_skin_tl,     &! out
      & rad_surfair_tl,  &! out
      & rad_layer_tl    ) ! out 
  !
  ! Description:
  ! TL code to convert an array of atmospheric temperatures
  !   to planck radiances in many channels
  ! No TL on Rad Cosmic, tl = 0.
  !
  ! derivative of Planck function with respect to temperature is
  !
  !                                     C2 * Nu
  !              C1 * C2 * Nu**4 * Exp( ------- )
  !                                        T
  ! B'(T,Nu) = ------------------------------------- dT
  !                     (      C2 * Nu       )**2
  !               T**2 *( Exp( ------- ) - 1 )
  !                     (         T          )
  !
  !
  ! which can be reduced to the following, with
  !  C1 = C1 * Nu**3
  !  C2 = C2 * Nu
  !
  !              C2 * B(T,Nu) * (C1 + B(T,Nu))
  !  B'(T,Nu) =  ----------------------------- dT
  !                        C1 * T**2
  !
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
  ! 1.0    01/12/2002  New F90 code with structures (P Brunel A Smith)
  !                      based on PLNCX of previous RTTOV versions
  ! 1.1    02/01/2003  Comments added (R Saunders)
  ! 1.2    26/09/2003  Multiple polarisations (S English)
  ! 1.3    29/03/2005  Add end of header comment (J. Cameron)
  ! 1.4    05/07/2007  Removed polarisation index (R SAunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  !
  Use rttov_types, only : &
     & rttov_coef     ,&
     & profile_type 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles)
  Type(profile_Type),  Intent(in) ,Target   :: profiles_tl(nprofiles)
  Type(rttov_coef),    Intent(in)    :: coeffs
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_skin(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_surfair(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_layer( profiles(1)%nlevels , nchannels )
  Real(Kind=jprb),    Intent(out) :: rad_skin_tl(nchannels)
  Real(Kind=jprb),    Intent(out) :: rad_surfair_tl(nchannels)
  Real(Kind=jprb),    Intent(out) :: rad_layer_tl( profiles(1)%nlevels , nchannels )

!INTF

  !local variables:
  Real(Kind=jprb) :: t_effective
  Real(Kind=jprb) :: t_effective_tl
  Integer(Kind=jpim) :: chan,i,lev
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_TL',0_jpim,ZHOOK_HANDLE)
  Do i = 1, nchannels
     chan = channels(i)
     t_effective    = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * profiles( lprofiles(i) ) % skin % t
     t_effective_tl = coeffs%ff_bcs(chan) * profiles_tl( lprofiles(i) ) % skin % t
     rad_skin_tl(i) =( coeffs%planck2(chan) * rad_skin(i)          * &
                      & ( coeffs%planck1(chan) + rad_skin(i) )       / &
                      & ( coeffs%planck1(chan) * t_effective**2 ))   * &
                      & t_effective_tl 

     t_effective       = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * profiles( lprofiles(i) ) % s2m % t
     t_effective_tl    = coeffs%ff_bcs(chan) * profiles_tl( lprofiles(i) ) % s2m % t
     rad_surfair_tl(i) =( coeffs%planck2(chan) * rad_surfair(i)       * &
                         & ( coeffs%planck1(chan) + rad_surfair(i) )    / &
                         & ( coeffs%planck1(chan) * t_effective**2 ))   * &
                         & t_effective_tl 

  End Do
  Do i = 1, nchannels
     chan = channels(i)
     Do lev = 1, profiles(1)%nlevels
        t_effective    = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * profiles( lprofiles(i) ) % t(lev)
        t_effective_tl = coeffs%ff_bcs(chan) * profiles_tl( lprofiles(i) ) % t(lev)
        rad_layer_tl(lev,i) =( coeffs%planck2(chan) * rad_layer(lev,i)    * &
                          & ( coeffs%planck1(chan) + rad_layer(lev,i) ) / &
                          & ( coeffs%planck1(chan) * t_effective**2 ) ) * &
                          & t_effective_tl 
     End Do
     !
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_TL',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_calcrad_tl
