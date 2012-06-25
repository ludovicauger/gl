Interface

SUBROUTINE RTTOV_EC_ALLOC( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,  &
     & lcloud, linterp,ltracer, &
     & asw)

  Use parkind1, Only : jpim     ,jprb

  IMPLICIT NONE

 ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim), INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in) :: nchannels   ! Number of radiances
  Integer(Kind=jpim), INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim), INTENT(in) :: nlevels     ! Number of input levels
  Integer(Kind=jpim), INTENT(in) :: asw         ! Allocate/Deallocate flag

  LOGICAL, INTENT(in) :: lcloud      ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4), INTENT(in) :: ltracer   ! switch for tracers

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

END SUBROUTINE RTTOV_EC_ALLOC

End Interface
