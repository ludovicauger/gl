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
  ! Setup polarisation indices and emissivity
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
  !         16/05/2006   Adapted for ECMWF to work with subset of channels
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
  Use rttov_const, Only : &
     &  sensor_id_mw,     &
     &  npolar_compute

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None
  !
  ! Subroutine arguments
  Integer(Kind=jpim),  Intent(in)    :: nchannels       ! Total Number of radiances computed  
  Integer(Kind=jpim),  Intent(in)    :: nfrequencies    ! Total Number of frequencies
                                                        !  (= channels used * profiles) 
  Integer(Kind=jpim),  Intent(in)   :: channels(nfrequencies)    ! Channel indices
  Integer(Kind=jpim),  Intent(out)   :: polarisations(nchannels,3)  ! Channel indices
  Real(Kind=jprb),     Intent(in)    :: surfem(nchannels)           !Inputsurface emissivity 
  Real(Kind=jprb),     Intent(out)   :: emissivity(nchannels)   ! Surface emissivity array for RTTOV

  Type( rttov_coef ),  Intent (in)   :: coef            ! coefficients 

  ! Local scalars/arrays
  Integer(Kind=jpim) :: jch ,n         ! loop index
  Integer(Kind=jpim) :: pol_id, ich2, chan
  Integer(Kind=jpim) :: ichannels        ! counters
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !- End of header --------------------------------------------------------
  !
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETUPINDEX_EC',0,ZHOOK_HANDLE)
  ichannels=0
  polarisations(:,:) = 0
     !
  Do jch = 1, nfrequencies
     chan = channels(jch)

     polarisations(jch,1) = ichannels+1

     If( coef % id_sensor /= sensor_id_mw) then
        ichannels=ichannels+1
        emissivity(jch) = surfem(jch)
        polarisations(jch,2) = jch
        polarisations(jch,3) = 1    
     End If
     If( coef % id_sensor == sensor_id_mw) then
        pol_id = coef % fastem_polar(chan) + 1
        Do ich2=1,npolar_compute(pol_id)
           emissivity(ichannels+ich2)=surfem(jch)
        enddo
        Do n=ichannels+1,ichannels+npolar_compute(pol_id)
           polarisations(n,2)= jch
        End Do
        ichannels=ichannels+npolar_compute(pol_id)
        polarisations(jch,3)=npolar_compute(pol_id)
     End If

  End Do

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETUPINDEX_EC',1,ZHOOK_HANDLE)


End Subroutine rttov_setupindex_ec
