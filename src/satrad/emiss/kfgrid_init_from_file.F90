!**** *KFGRID_INIT_FROM_FILE* - INITIALIZE KALMAN FILTER GRID OBJECT FROM FILE

!     Purpose.
!     --------
!       Initialize Kalman Filter Grid object from file (warm start)

!**   Interface.
!     ----------
!        *CALL* *KFGRID_INIT_FROM_FILE (KF, PATH)

!        Explicit arguments :
!        --------------------
!          KF       - uninitialized Kalman Filter Grid object (INOUT)
!          PATH     - file path

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------
!       REMARK: Resources allocated with KFGRID_INIT_FROM_FILE() can be
!         freed with accompanying subroutine KFGRID_DELETE()

!     Externals.
!     ----------
!        MPL_BROADCAST, KFGRID_INIT

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     ------------------------------------------------------------------


SUBROUTINE KFGRID_INIT_FROM_FILE (KF, PATH)


  USE PARKIND1, ONLY: JPIM, JPRB
  USE MPL_MODULE
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

#include "abor1.intfb.h"

  TYPE (KFGRID_TYPE) :: KF
  CHARACTER (LEN=*)   :: PATH

  CHARACTER (LEN=20)  :: LABEL
  INTEGER (KIND=JPIM) :: IX,IY,I,J,K,L,N,NGP,U,RET,NP
  REAL    (KIND=JPRB), ALLOCATABLE :: RBUF(:,:)
  INTEGER (KIND=JPIM), ALLOCATABLE :: IBUF(:,:)
  LOGICAL :: USEMPL = .FALSE.
  CHARACTER (LEN=23) :: SUB = "KFGRID_INIT_FROM_FILE: "
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_FROM_FILE',0,ZHOOK_HANDLE)

  ! read and distribute header

  IF (KFGRID_MYPROC==1) THEN
    U = KFGRID_READ_UNIT
    OPEN (U, STATUS="OLD", FILE=PATH, IOSTAT=RET)
    IF (RET==0) READ (U,*,IOSTAT=RET) LABEL
    IF (RET==0) READ (U,*,IOSTAT=RET) KF% NX
    IF (RET==0) READ (U,*,IOSTAT=RET) KF% NY
    IF (RET==0) READ (U,*,IOSTAT=RET) KF% N
    IF (RET==0) READ (U,*,IOSTAT=RET) KF% M
    IF (RET==0) READ (U,*,IOSTAT=RET) NGP   !number of gridpoints
    IF (RET/=0) CALL ABOR1(SUB//"error reading header")
  ENDIF


  IF (KFGRID_USE_MPL) THEN
    CALL MPL_BROADCAST (KF% NX, KROOT=1, KTAG=5556, CDSTRING=SUB)
    CALL MPL_BROADCAST (KF% NY, KROOT=1, KTAG=5556, CDSTRING=SUB)
    CALL MPL_BROADCAST (KF% N,  KROOT=1, KTAG=5556, CDSTRING=SUB)
    CALL MPL_BROADCAST (KF% M,  KROOT=1, KTAG=5556, CDSTRING=SUB)
    CALL MPL_BROADCAST (NGP,    KROOT=1, KTAG=5556, CDSTRING=SUB)
  ENDIF

  ! check header

  IF (  KF%NX<1 .OR. KF%NY<1 .OR. KF%N<1 .OR. KF%M<1 .OR. &
      & KF%NX>9999 .OR. KF%NY>9999 .OR. KF%N>99 .OR.KF%M>99 .OR. &
      & NGP<0 .OR. NGP>KF%NX*KF%NY) THEN
    CALL ABOR1 (SUB // "file header corrupted")
  ENDIF

  ! allocate MPL buffers

              ALLOCATE (RBUF(NGP+1, KF%N + KF%N*KF%N), STAT=RET)
  IF (RET==0) ALLOCATE (IBUF(NGP+1, 3), STAT=RET)
  IF (RET/=0) CALL ABOR1 (SUB // "memory allocation failed")

  ! read to buffers

  IF (KFGRID_MYPROC==1) THEN
    DO I=1,NGP
      ! gridpoint indices
      READ(U,'(I10,I10)',IOSTAT=RET) (IBUF(I,J),J=1,2)
      IF (RET<0) CALL ABOR1(SUB // "error reading gridpoint indices")
      ! state vector
      READ(U,'(E14.6)',  IOSTAT=RET) (RBUF(I,J),J=1,KF%N)
      IF (RET<0) CALL ABOR1(SUB // "error reading state vector")
      ! covariance matrix
      DO J=1,KF%N
        READ(U,'(100E14.6)',IOSTAT=RET) (RBUF(I,K),K=KF%N*J+1,KF%N*J+KF%N)
        IF (RET<0) CALL ABOR1(SUB // "error reading cov.matrix")
      ENDDO
      ! observation counts
      READ(U,'(I10)',IOSTAT=RET)  IBUF(I,3)
      IF (RET<0) CALL ABOR1(SUB // "error reading counts")
    ENDDO
  ENDIF

  IF (KFGRID_USE_MPL) THEN
    CALL MPL_BROADCAST (IBUF, KROOT=1, KTAG=5556, CDSTRING=SUB)
    CALL MPL_BROADCAST (RBUF, KROOT=1, KTAG=5556, CDSTRING=SUB)
  ENDIF

  ! initialize Kalman Filter Grid

  CALL KFGRID_INIT(KF, KF%NX, KF%NY, KF%N, KF%M)

  ! copy from buffers to KF Grid

  DO K=1,NGP
    IX = IBUF(K,1);
    IY = IBUF(K,2);
    KF%X(IX,IY,1:KF%N) = RBUF(K, 1:KF%N)
    DO L=1,KF%N
      KF%P(IX,IY,1:KF%N,L) = RBUF(K, KF%N*L+1 : KF%N*L+KF%N)
    ENDDO
    KF%NOBS(IX,IY) = IBUF(K,3)
  ENDDO

  DEALLOCATE (IBUF)
  DEALLOCATE (RBUF)

  CLOSE (U)

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_FROM_FILE',1,ZHOOK_HANDLE)

  RETURN

END SUBROUTINE
