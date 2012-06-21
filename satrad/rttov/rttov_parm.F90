!
Subroutine rttov_parm (&
     & nprofiles,      & ! in
     & nchan,          & ! in
     & ksat,           & ! in
     & nfrequencies,   & ! out
     & nchannels,      & ! out
     & nbtout)            ! out
  !
  ! Description:
  !
  ! External interface to rttov_setupchan to:
  ! setup default number of frequencies, channels , output BTs
  ! for the coeff file. These are then used by rttov_indexsetup
  ! to set up channel and polarisation indices. 
  !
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
  !  1.0    11/05/2004   Original code (J Hague)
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

  USE MOD_CPARAM, ONLY  : coef

  Use parkind1, Only : jpim     ,jprb
  Implicit None
  !
  ! Subroutine arguments
  Integer(Kind=jpim),  Intent(in)    :: nchan           ! Number of channels requested  
  Integer(Kind=jpim),  Intent(in)    :: nprofiles       ! Number of profiles
  Integer(Kind=jpim),  Intent(in)    :: ksat
  Integer(Kind=jpim),  Intent(out)   :: nchannels       ! Number of radiances computed  
  Integer(Kind=jpim),  Intent(out)   :: nfrequencies    ! Number of frequencies
                                                        !  (= channels used * profiles) 
  Integer(Kind=jpim),  Intent(out)   :: nbtout          ! Number of BTs returned 
  !- End of header --------------------------------------------------------
  !

  Call rttov_setupchan(nprofiles,nchan,coef(ksat),nfrequencies,nchannels,nbtout)
  !

End Subroutine rttov_parm
