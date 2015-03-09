!**** *KFGRID_DELETE* - FREE RESOURCES ALLOCATED WITH KFGRID_INIT()

!     Purpose.
!     --------
!       Free resources allocated with KFGRID_INIT() call

!**   Interface.
!     ----------
!        *CALL* *KFGRID_DELETE (KFGRID)

!        Explicit arguments :
!        --------------------
!          KFGRID - Kalman Filter Grid object

!        Implicit arguments :
!        --------------------
!          None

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


SUBROUTINE KFGRID_DELETE (KF)

  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  TYPE (KFGRID_TYPE), INTENT(INOUT) :: KF
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('KFGRID_DELETE',0,ZHOOK_HANDLE)

  IF (ASSOCIATED(KF%R)) THEN; DEALLOCATE (KF%R); NULLIFY(KF%R); ENDIF
  IF (ASSOCIATED(KF%Q)) THEN; DEALLOCATE (KF%Q); NULLIFY(KF%Q); ENDIF
  IF (ASSOCIATED(KF%Q0)) THEN; DEALLOCATE (KF%Q0); NULLIFY(KF%Q0); ENDIF
  IF (ASSOCIATED(KF%X)) THEN; DEALLOCATE (KF%X); NULLIFY(KF%R); ENDIF
  IF (ASSOCIATED(KF%P)) THEN; DEALLOCATE (KF%P); NULLIFY(KF%P); ENDIF
  IF (ASSOCIATED(KF%NOBS)) THEN; DEALLOCATE (KF%NOBS); NULLIFY(KF%NOBS); ENDIF
  IF (ASSOCIATED(KF%QSIT)) THEN; DEALLOCATE (KF%QSIT); NULLIFY(KF%QSIT); ENDIF
  IF (ASSOCIATED(KF%DEPSUM)) THEN; DEALLOCATE (KF%DEPSUM); NULLIFY(KF%DEPSUM); ENDIF
  IF (ASSOCIATED(KF%NSUM)) THEN; DEALLOCATE (KF%NSUM); NULLIFY(KF%NSUM); ENDIF


  IF (LHOOK) CALL DR_HOOK('KFGRID_DELETE',1,ZHOOK_HANDLE)

END SUBROUTINE
