Interface

SUBROUTINE RTTOV_EC_TL( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels, ntoplevels, &
     & channels, lprofiles,                                          &
     & ppres,   pav,   psav,   pssv, ksurf, emissivity,   pcv,       &
     & ppres_tl,pav_tl,psav_tl,pssv_tl,     emissivity_tl,pcv_tl,    &
     & pzenith, pazimuth, psolzenith, psolazimuth,                   &
     & plat, plon, porog,                                            &
     & lcloud, linterp, ltracer,                                     &
     & ptbclr,ptbclr_tl,ptbtot,ptbtot_tl)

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
  Real(Kind=jprb) , INTENT(in)    :: ppres_tl(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav_tl(nlevels,njpnav+2,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav_tl(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv_tl(njpnssv,nprofiles)    ! Surface skin variables
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pcv_tl(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)

  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: plon(nprofiles)   ! Longitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4), intent(in) :: ltracer   ! switch for tracers

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_tl(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbclr_tl(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot_tl(nchannels)! clear brightness temperatures (K)

END SUBROUTINE RTTOV_EC_TL
End Interface
