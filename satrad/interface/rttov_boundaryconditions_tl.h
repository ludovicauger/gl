Interface
!
Subroutine rttov_boundaryconditions_tl (&
     nwp_levels,  &  ! in
     nprofiles,   &  ! in
     nfrequencies,&  ! in
     nchannels,   &  ! in
     lprofiles,   &  ! in
     scatt_aux,   &  ! in
     scatt_aux_tl,&  ! in
     profiles ,   &  ! in
     profiles_tl ,&  ! in
     ftop,        &  ! in
     ftop_tl,     &  ! in
     dp,          &  ! out
     dp_tl,       &  ! out
     dm,          &  ! out
     dm_tl)	         ! out


  ! Description:
  ! to compute boundary conditions for Eddington approximation to RT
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
  ! Method:
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans: comparison with SSM/I observations.
  !     Mon. Wea. Rev., 131, 1240-1255.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2002   Initial version (E. Moreau)
  !  1.1       05/2003   RTTOV7.3 compatible (F. Chevallier)
  !  1.2       07/2003   E. Moreau
  !  1.3       03/2004   Included polarimetry R Saunders
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       profile_Type         ,&
       profile_scatt_aux


  Use parkind1, Only : jpim     ,jprb
  Implicit none

  !subroutine arguments:
  Integer(Kind=jpim),                  Intent(in)    :: nwp_levels                   ! Number of levels
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies                 ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                    ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)         ! Profiles indices
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux_tl                 ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_Type),       Intent(in)    :: profiles_tl(nprofiles)          ! Profiles on RTTOV levels
  Real(Kind=jprb),                     Intent(in),  dimension (nchannels)            :: ftop
  Real(Kind=jprb),                     Intent(in),  dimension (nchannels)            :: ftop_tl
  Real(Kind=jprb),                     Intent(out), dimension (nchannels,nwp_levels) :: dp, dm
  Real(Kind=jprb),                     Intent(out), dimension (nchannels,nwp_levels) :: dp_tl, dm_tl

End subroutine rttov_boundaryconditions_tl
End Interface
