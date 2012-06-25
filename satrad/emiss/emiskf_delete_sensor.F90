!**** *EMISKF_DELETE_SENSOR* - FREE RESOURCES ALLOCATED WITH EMISKF_INIT_SENSOR()

!     Purpose.
!     --------
!       Free resources allocated with EMISKF_INIT_SENSOR() call

!**   Interface.
!     ----------
!       *CALL* *EMISKF_DELETE_SENSOR (MSENSOR)

!       Explicit arguments :
!       --------------------
!       MSENSOR - sensor ID (as defined in ifs/module/yomtvrad.F90)

!       Implicit arguments :
!       --------------------
!       EMISKF(:) - array of sensor objects, defined in MOD_EMISKF

!     Method.
!     -------

!     Externals.
!     ----------
!       None

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_DELETE_SENSOR (MSENSOR)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT (IN) :: MSENSOR

  TYPE (EMISKF_SENSOR_TYPE), POINTER :: SE
  INTEGER (KIND=JPIM) :: I
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_DELETE_SENSOR',0,ZHOOK_HANDLE)

  IF (ASSOCIATED(EMISKF(MSENSOR)%P)) THEN
    SE => EMISKF(MSENSOR)%P
    IF (ASSOCIATED(SE%C2I)) THEN
      DEALLOCATE(SE%C2I)
      NULLIFY(SE%C2I)
    ENDIF
    IF (ASSOCIATED(SE%I2C)) THEN
      DEALLOCATE(SE%I2C)
      NULLIFY(SE%I2C)
    ENDIF
    IF (ASSOCIATED(SE%KF)) THEN
      DO I=1,SE%NKF
        CALL KFGRID_DELETE (SE%KF(I))
      ENDDO
      DEALLOCATE(SE%KF)
      NULLIFY(SE%KF)
    ENDIF
    SE%NKF=0
    SE%MSENSOR=-1
    DEALLOCATE (EMISKF(MSENSOR)%P)
    NULLIFY (EMISKF(MSENSOR)%P)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('EMISKF_DELETE_SENSOR',1,ZHOOK_HANDLE)

END SUBROUTINE
