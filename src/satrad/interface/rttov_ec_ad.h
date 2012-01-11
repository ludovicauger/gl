Interface

SUBROUTINE RTTOV_EC_AD( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels, ntoplevels, &
     & channels, lprofiles,                                          &
     & ppres,   pav,   psav,   pssv, ksurf, emissivity,   pcv,       &
     & ppres_ad,pav_ad,psav_ad,pssv_ad,     emissivity_ad,pcv_ad,    &
     & pzenith, pazimuth, psolzenith, psolazimuth,                   &
     & plat, plon, porog,                                            &
     & lcloud, linterp, ltracer,                                     &
     & ptb, ptb_ad)

  !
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
  Integer(Kind=jpim) , INTENT(in) :: ntoplevels  ! Number of top RTTOV levels
                                                 ! required for extension

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: lprofiles(nchannels)! Profile indices
  Real(Kind=jprb)    , INTENT(in) :: ppres(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav(nlevels,njpnav+2,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv(njpnssv,nprofiles)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(inout) :: ppres_ad(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors
  Real(Kind=jprb) , INTENT(inout) :: pav_ad(nlevels,njpnav+2,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(inout) :: psav_ad(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(inout) :: pssv_ad(njpnssv,nprofiles)    ! Surface skin variables
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(inout) :: pcv_ad(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: plon(nprofiles)   ! Longitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4), INTENT(in) :: ltracer   ! switch for tracers

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_ad(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

  Real(Kind=jprb) , INTENT(inout) :: ptb(nchannels)! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(in)    :: ptb_ad(nchannels)! brightness temperatures (K)

END SUBROUTINE RTTOV_EC_AD
End Interface
