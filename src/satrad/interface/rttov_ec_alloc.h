Interface

SUBROUTINE RTTOV_EC_ALLOC( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,  &
     & lcloud, linterp, &
     & asw)

  Use rttov_const, only :   &
     & errorstatus_fatal,&
     & errorstatus_success

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_types, only : &
    & rttov_coef     ,&
    & rttov_coef_scatt_ir,&
    & rttov_optpar_ir

  USE MOD_CPARAM, ONLY : &
    & coef     ,   &
    & coef_scatt_ir,&
    & optp     

  Use rttov_ec_temp, only : &
    & temp

  Use parkind1, Only : jpim     ,jprb

  IMPLICIT NONE

#include "rttov_alloc_temp.h"

 ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim), INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in) :: nchannels   ! Number of radiances
  Integer(Kind=jpim), INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim), INTENT(in) :: nlevels     ! Number of input levels
  Integer(Kind=jpim), INTENT(in) :: asw         ! Allocate/Deallocate flag

  LOGICAL, INTENT(in) :: lcloud      ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

END SUBROUTINE RTTOV_EC_ALLOC

End Interface
