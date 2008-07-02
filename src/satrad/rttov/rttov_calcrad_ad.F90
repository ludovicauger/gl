Subroutine rttov_calcrad_ad( &
      & nchannels,       &! in
      & nprofiles,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & profiles,        &! in
      & profiles_ad,     &! inout
      & coeffs,          &! in
      & rad_skin,        &! in
      & rad_surfair,     &! in
      & rad_layer,       &! in
      & rad_skin_ad,     &! in
      & rad_surfair_ad,  &! in
      & rad_layer_ad    ) ! in 
  !
  ! Description:
  ! AD code to convert an array of atmospheric temperatures
  !   to planck radiances in many channels
  ! No AD on Rad Cosmic, ad = 0.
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
  ! 1.4    05/02/2007  Removed polarisation index (R Saunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  Use rttov_types, only : &
     & rttov_coef     ,&
     & profile_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles)
  Type(profile_Type),  Intent(inout) ,Target   :: profiles_ad(nprofiles)
  Type(rttov_coef),    Intent(in)    :: coeffs
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_skin(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_surfair(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_layer( profiles(1)%nlevels , nchannels )
  Real(Kind=jprb),    Intent(in) :: rad_skin_ad(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_surfair_ad(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_layer_ad( profiles(1)%nlevels , nchannels )

!INTF

  !local variables:
  Real(Kind=jprb) :: t_effective
  Real(Kind=jprb) :: t_effective_ad(nchannels)
  Integer(Kind=jpim) :: chan,i,lev ! loop indices

REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_AD',0_jpim,ZHOOK_HANDLE)
!cdir nodep
  Do i = 1, nchannels
     chan = channels(i)
     ! point to corresponding profile and geometry structures
     t_effective    = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * profiles( lprofiles(i) ) % skin % t
     t_effective_ad(i) = ( coeffs%planck2(chan) * rad_skin(i)         * &
                      & ( coeffs%planck1(chan) + rad_skin(i) )       / &
                      & ( coeffs%planck1(chan) * t_effective**2 ))   * &
                      & rad_skin_ad(i) 
  EndDo
  Do i = 1, nchannels
     chan = channels(i)
     profiles_ad( lprofiles(i) ) % skin % t = profiles_ad( lprofiles(i) ) % skin % t + coeffs%ff_bcs(chan) * t_effective_ad(i)
  EndDo
  Do i = 1, nchannels
     chan = channels(i)
     t_effective       = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * profiles( lprofiles(i) ) % s2m % t
     t_effective_ad(i) = ( coeffs%planck2(chan) * rad_surfair(i)         * &
                      & ( coeffs%planck1(chan) + rad_surfair(i) )       / &
                      & ( coeffs%planck1(chan) * t_effective**2 ))   * &
                      & rad_surfair_ad(i) 
  EndDo
  Do i = 1, nchannels
     chan = channels(i)
     profiles_ad( lprofiles(i) ) % s2m % t = profiles_ad( lprofiles(i) ) % s2m % t + coeffs%ff_bcs(chan) * t_effective_ad(i)
  EndDo

  Do i = 1, nchannels
     chan = channels(i)
     Do lev = 1, profiles(1)%nlevels
        t_effective    = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * profiles( lprofiles(i) ) % t(lev)
        t_effective_ad(i) = ( coeffs%planck2(chan) * rad_layer(lev,i)         * &
                         & ( coeffs%planck1(chan) + rad_layer(lev,i) )     / &
                         & ( coeffs%planck1(chan) * t_effective**2 ))   * &
                         & rad_layer_ad(lev,i) 

         profiles_ad( lprofiles(i) ) % t(lev) = profiles_ad( lprofiles(i) ) % t(lev) + coeffs%ff_bcs(chan) * t_effective_ad(i)
     End Do

  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_CALCRAD_AD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_calcrad_ad
