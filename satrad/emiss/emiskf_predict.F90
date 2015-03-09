!**** *EMISKF_PREDICT*  - PREDICT EMISSIVITY ATLAS 12h ahead

!     Purpose.
!     --------
!     Predicts the evolution of the Kalman Filter atlas 12h ahead (error
!     covariances only currently)

!**   Interface.
!     ----------
!        *CALL* *EMISKF_PREDICT (KSENSOR)
!
!        Explicit arguments :
!        --------------------
!        KSENSOR - sensor ID (as defined in ifs/module/yomsats.F90) (IN)
!
!     Method.
!     -------

!     Reference.
!     ----------

!     Author.
!     -------
!       Niels Bormann  *ECMWF*

!     Modifications.
!     --------------
!       Original : 20-11-13
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_PREDICT

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF, ONLY: EMISKF, EMISKF_CFG_NOBSR, EMISKF_CFG_NQSIT
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK
  USE YOMANCS, ONLY: RMDI

  IMPLICIT NONE

  TYPE (KFGRID_TYPE), POINTER :: KF
  INTEGER (KIND=JPIM) :: I, J, IX, IY, N
  REAL (KIND=JPRB) :: VARDEP, AVGDEP, UPDDEP
  REAL (KIND=JPRB) :: FACTOR

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!============================================================

  IF (LHOOK) CALL DR_HOOK('EMISKF_PREDICT',0,ZHOOK_HANDLE)

  IF (EMISKF%NKF==0) THEN
    ! hmm, but there is nothing to predict!
    IF (LHOOK) CALL DR_HOOK('EMISKF_PREDICT',1,ZHOOK_HANDLE)
    RETURN
  ENDIF

  DO I = 1, EMISKF%NKF
    KF => EMISKF%KF(I)
    N = KF%N
    DO IX = 1, KF%NX
      DO IY = 1, KF%NY
        IF(ASSOCIATED(KF%DEPSUM))THEN
          IF(KF%NSUM(IX,IY) > 0)THEN

            ! Accumulate estimate of typical variability 

            AVGDEP = KF%DEPSUM(IX,IY)/KF%NSUM(IX,IY)
            UPDDEP = (EMISKF_CFG_NQSIT*KF%QSIT(IX,IY) &
             &       + KF%NSUM(IX,IY) * AVGDEP**2)/(EMISKF_CFG_NQSIT+KF%NSUM(IX,IY))
!            UPDDEP = (EMISKF_CFG_NQSIT*KF%QSIT(IX,IY) &
!             &       + KF%DEPSUM(IX,IY))/(EMISKF_CFG_NQSIT+KF%NSUM(IX,IY))
!            KF%QSIT(IX,IY) = MAX(KF%Q(1,1),UPDDEP-0.01**2)
            KF%QSIT(IX,IY) = UPDDEP
          ENDIF

        ENDIF

        ! Evolution of error covariance
        !=====================================

        IF (KF%NOBS(IX,IY) == 0) THEN
          !first observation - cold start
          KF% P(IX,IY,1:N,1:N) = KF%Q0(1:N,1:N)
        ELSE
          ! Covariance evolution: Relax diagonals towards climatological values
          FACTOR = MAX(1.0_JPRB,(KF%QSIT(IX,IY)-KF%P(IX,IY,1,1)-0.025**2)/KF%Q(1,1))
          DO J = 1, N
             KF% P(IX,IY,J,J) = MIN(KF%P(IX,IY,J,J) + FACTOR * KF%Q(J,J), KF%Q0(J,J))
!            KF% P(IX,IY,J,J) = KF%P(IX,IY,J,J) &
!             &     + MAX(KF%QSIT(IX,IY)-0.015**2,KF%Q(1,1)) / KF%Q0(1,1) * MAX((KF%Q0(J,J) - KF%P(IX,IY,J,J)), 0.0_JPRB)
          ENDDO
        ENDIF

      ENDDO
    ENDDO
  ENDDO

  IF (LHOOK) CALL DR_HOOK('EMISKF_PREDICT',1,ZHOOK_HANDLE)

END SUBROUTINE EMISKF_PREDICT
