Interface

SUBROUTINE RTTOV_EC_K( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,       &
     & channels, lprofiles,                                    &
     & ppres,pav,   psav,   pssv, ksurf, emissivity,   pcv,    &
     &       pav_k, psav_k, pssv_k,      emissivity_k, pcv_k,  &
     & pzenith, pazimuth, psolzenith, psolazimuth, plat, porog,&
     & lcloud,                                                 &
     & ptbclr, ptb_k)

  USE MOD_CPARAM, ONLY : &
  & njpnav   ,   &! No. of profile variables
  & njpnsav  ,   &! No. of surface air variables
  & njpnssv  ,   &! No. of skin variables
  & njpncv  

  Use parkind1, Only : jpim     ,jprb

  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in)  :: nchannels   ! Number of radiances
  Integer(Kind=jpim) , INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: nlevels     ! Number of input levels

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: lprofiles(nchannels)! Profile indices
  Real(Kind=jprb)    , INTENT(in) :: ppres(nlevels)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav(nlevels,njpnav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv(njpnssv,nprofiles)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(inout) :: pav_k(nlevels,njpnav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(inout) :: psav_k(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(inout) :: pssv_k(njpnssv,nprofiles)    ! Surface skin variables
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(inout) :: pcv_k(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_k(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus(nprofiles)  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(inout)   :: ptb_k(nchannels)! clear brightness temperatures (K)


END SUBROUTINE RTTOV_EC_K
End Interface
