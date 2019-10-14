!------------------------------------------------------------------------------------------------------
!**** *NCERR* - NetCDF error message
!
!     Purpose. Print NetCDF error message and abort
!
!     --------
!     Interface. CALL NCERR(...)
!     ----------
!     Author :
!     --------
!      Benjamin Ménétrier, April 2017
!
!     Modifications :
!     ---------------
!     ------------------------------------------------------------------

SUBROUTINE NCERR(INFO)

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE NETCDF
  
  IMPLICIT NONE
  !     ------------------------------------------------------------------
  INTEGER(KIND=JPIM),INTENT(IN) :: INFO
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('NCERR',0,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
  !* Check status
  IF (INFO/=NF90_NOERR) CALL ABOR1('NetCDF error: '//TRIM(NF90_STRERROR(INFO)))
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('NCERR',1,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
END SUBROUTINE NCERR
