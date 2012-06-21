!
Subroutine rttov_setupchan_ec (&
     & nfrequencies,    & ! in
     & channels,        & ! in
     & coef,            & ! in
     & nchannels,       & ! out
     & nbtout)            ! out
  !
  ! Description:
  !
  ! Setup default number of channels , output BTs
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
  !  1.0    31/03/2004   Original code (R Saunders)
  !         16/05/2006   Adapted to work for ECMWF (N Bormann)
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
  Use rttov_const, Only :   &
     &  sensor_id_mw,     &
     &  npolar_return,    &
     &  npolar_compute

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None
  !
  ! Subroutine arguments
  Integer(Kind=jpim),  Intent(in)    :: nfrequencies   ! Number of channels requested  
  Integer(Kind=jpim),  Intent(in)    :: channels(nfrequencies) ! Channel number
  Type( rttov_coef ),  Intent(in)    :: coef            ! coefficients 
  Integer(Kind=jpim),  Intent(out)   :: nchannels       ! Number of radiances computed  
  Integer(Kind=jpim),  Intent(out)   :: nbtout          ! Number of BTs returned 
  ! Local scalars/arrays
  Integer(Kind=jpim) :: jch          ! loop index
  Integer(Kind=jpim) :: chan , pol_id
  Integer(Kind=jpim) :: ichannels, ibtout        ! counters

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------
  !

  IF (LHOOK) CALL DR_HOOK('RTTOV_SETUPCHAN_EC',0,ZHOOK_HANDLE)

  ichannels=0
  ibtout=0

  Do jch = 1, nfrequencies
    If( coef % id_sensor /= sensor_id_mw) then
      ichannels=ichannels+1
      ibtout=ibtout+1
    End If
    If( coef % id_sensor == sensor_id_mw) then
      chan = channels(jch)
      pol_id = coef % fastem_polar(chan) + 1
      ichannels=ichannels+npolar_compute(pol_id)
      ibtout=ibtout+npolar_return(pol_id)
    End If
  End Do

  nchannels = ichannels
  nbtout = ibtout
  !
  IF (LHOOK) CALL DR_HOOK('RTTOV_SETUPCHAN_EC',1,ZHOOK_HANDLE)

End Subroutine rttov_setupchan_ec
