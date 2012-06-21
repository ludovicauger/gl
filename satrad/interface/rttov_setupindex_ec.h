Interface
!
Subroutine rttov_setupindex_ec (&
     & nfrequencies,    & ! in 
     & channels,        & ! in
     & nchannels,       & ! in
     & coef,            & ! in
     & surfem,          & ! in
     & polarisations,   & ! out
     & emissivity)        ! out

  !
  ! Description:
  !
  ! Setup profile, channel and polarisation indices and emissivity
  ! for RTTOV. 
  !
  ! Copyright:
  !
  !    This software was developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !    Copyright 2004, EUMETSAT, All Rights Reserved.
  !
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version    Date       Comment
  !  1.0    31/03/2004   Original code (R Saunders)
  !
  ! Code Description:
  !   FORTRAN 90, following AAPP standards
  !
  ! Declarations
  !
  ! Global variables:
  ! Modules used:
  !
  ! Imported Type Definitions:
  Use rttov_types, Only : &
     &  rttov_coef

  Use parkind1, Only : jpim     ,jprb

  Implicit None
  !
  ! Subroutine arguments
  Integer(Kind=jpim),  Intent(in)    :: nchannels       ! Total Number of radiances computed  
  Integer(Kind=jpim),  Intent(in)    :: nfrequencies    ! Total Number of frequencies
                                                        !  (= channels used * profiles) 
  Integer(Kind=jpim),  Intent(in)    :: channels(nfrequencies)    ! Channel indices
  Integer(Kind=jpim),  Intent(out)   :: polarisations(nchannels,3)  ! Channel indices
  Real(Kind=jprb),     Intent(in)    :: surfem(nchannels)           !Inputsurface emissivity 
  Real(Kind=jprb),     Intent(out)   :: emissivity(nchannels)   ! Surface emissivity array for RTTOV

  Type( rttov_coef ),  Intent (in)   :: coef            ! coefficients 

  End Subroutine rttov_setupindex_ec
End Interface
