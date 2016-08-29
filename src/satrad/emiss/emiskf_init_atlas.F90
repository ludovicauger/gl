!**** *EMISKF_INIT_ATLAS*  - INITIALIZE EMISSIVITY ATLASES 

!     Purpose.
!     --------
!     Initialize Kalman Filter Grids (emissivity atlases) 

!**   Interface.
!     ----------
!        *CALL* *EMISKF_INIT_ATLAS ()

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!          EMISKF - Kalman filter emissivity from MOD_EMISKF module

!     Method.
!       * Initialize Kalman Filter Grids (atlases) 
!           - try to read each atlas from file
!           - if a file doesn't exist, atlas will be cold-started

!     Externals.
!     ----------
!          (NONE)

!     Reference.
!     ----------

!     Author.
!     -------
!        Niels Bormann  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_INIT_ATLAS

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_KFGRID
  USE MOD_EMISKF, ONLY: EMISKF, EMISKF_CFG_N, EMISKF_CFG_M, &
   &                    EMISKF_CFG_NLON, EMISKF_CFG_NLAT, &
   &                    EMISKF_CFG_Q, EMISKF_CFG_Q0, EMISKF_CFG_R
  USE YOMLUN, ONLY: NULOUT
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

#include "abor1.intfb.h"

  INTEGER (KIND=JPIM)  :: I,J,RET
  INTEGER (KIND=JPIM)  :: M, N, IX, IY
  REAL (KIND=JPRB)     :: FREQUENCY
  CHARACTER (LEN=3)    :: S
  CHARACTER (LEN=100)  :: PATH
  LOGICAL              :: EXISTS

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!============================================

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_ATLAS',0,ZHOOK_HANDLE)

  IF(EMISKF%NKF == 0)THEN
    IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_ATLAS',1,ZHOOK_HANDLE)
    RETURN
  ENDIF

  ALLOCATE (EMISKF%KF(EMISKF%NKF), STAT=RET)
  IF (RET/=0) CALL ABOR1("EMISKF_INIT_ATLAS(): allocation error ")

  DO I = 1, EMISKF%NKF

    ! create atlas path

    FREQUENCY = EMISKF%FREQUENCY(I)
    WRITE (S,'(I3)') NINT(FREQUENCY); S=ADJUSTL(S)

    PATH = 'emiskf.unformatted/MW_'//TRIM(S)//'.bin'

    INQUIRE (FILE=PATH, EXIST=EXISTS)

    IF (EXISTS) THEN

      !warm start of an atlas

      CALL EMISKF_MSG ('EMISKF: warm start of '//TRIM(S)//' GHz atlas from ./'//TRIM(PATH))

      CALL KFGRID_INIT_FROM_FILE (EMISKF%KF(I), PATH)
      IF (EMISKF%KF(I)%N /= EMISKF_CFG_N .OR. &
          EMISKF%KF(I)%M /= EMISKF_CFG_M) THEN
        CALL ABOR1("EMISKF_INIT_SENSOR(): IFS setup inconsistent with the input file")
      ENDIF

    ELSE

      !cold start of an atlas

      CALL EMISKF_MSG ('EMISKF: ./'//TRIM(PATH)//' not found, cold-starting '// &
                & TRIM(S)//' GHz atlas')

      CALL KFGRID_INIT (EMISKF%KF(I), EMISKF_CFG_NLON, EMISKF_CFG_NLAT, &
                       EMISKF_CFG_N, EMISKF_CFG_M)

    ENDIF

    M = EMISKF%KF(I)% M
    N = EMISKF%KF(I)% N
    EMISKF%KF(I)% Q  (1:N,1:N) = EMISKF_CFG_Q  (1:N,1:N)
    EMISKF%KF(I)% Q0 (1:N,1:N) = EMISKF_CFG_Q0 (1:N,1:N)
    EMISKF%KF(I)% R  (1:M,1:M) = EMISKF_CFG_R  (1:M,1:M)

    DO IX = 1, EMISKF%KF(I)%NX
      DO IY = 1, EMISKF%KF(I)%NY
        IF(EMISKF%KF(I)%NOBS(IX,IY) == 0)THEN
          EMISKF%KF(I)%P(IX,IY,:,:) = EMISKF_CFG_Q0(:,:)
          EMISKF%KF(I)%QSIT(IX,IY)  = EMISKF_CFG_Q0(1,1)
        ENDIF
      ENDDO
    ENDDO

  ENDDO

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_ATLAS',1,ZHOOK_HANDLE)

END SUBROUTINE EMISKF_INIT_ATLAS
