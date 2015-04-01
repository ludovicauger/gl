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
!     Original : 08-02-10
!     07 Mar 2011  B.Krzeminski  Added unformatted IO
!     28 Jan 2014  Niels Bormann    Revised Kalman Filter atlas
!
!     ------------------------------------------------------------------


SUBROUTINE KFGRID_INIT_FROM_FILE (KF, PATH)


  USE PARKIND1, ONLY: JPIM, JPRB
  USE MPL_MODULE
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

#include "abor1.intfb.h"

  TYPE (KFGRID_TYPE), INTENT(INOUT) :: KF
  CHARACTER(LEN=*), INTENT(IN)      :: PATH

  INTEGER (KIND=JPIM) :: IX,IY,I,J,K,L,N,NGP,U,RET,NP,EXT,FMT,IR
  REAL    (KIND=JPRB), ALLOCATABLE :: RBUF(:,:)
  INTEGER (KIND=JPIM), ALLOCATABLE :: IBUF(:,:)
  LOGICAL :: USEMPL = .FALSE.
  CHARACTER (LEN=80) :: S
  CHARACTER (LEN=23) :: SUB = "KFGRID_INIT_FROM_FILE: "
  CHARACTER (LEN=11) :: FORM
  CHARACTER (LEN=4)  :: EXTENSION
  INTEGER(KIND=JPIM), PARAMETER :: EXT_BIN = 1
  INTEGER(KIND=JPIM), PARAMETER :: EXT_DAT = 2
  INTEGER(KIND=JPIM), PARAMETER :: FMT_DAT00 = 1
  INTEGER(KIND=JPIM), PARAMETER :: FMT_BIN00 = 2
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK("KFGRID_INIT_FROM_FILE",0,ZHOOK_HANDLE)


  EXTENSION = PATH(LEN_TRIM(PATH)-3:LEN_TRIM(PATH))

  IF (EXTENSION==".dat") THEN
    !ascii file format
    EXT=EXT_DAT
    FORM="FORMATTED"
  ELSE IF (EXTENSION==".bin") THEN
    !unformatted IO
    EXT=EXT_BIN
    FORM="UNFORMATTED"
  ELSE
    CALL ABOR1 (SUB//TRIM(PATH)//": invalid file extension")
  ENDIF

  ! read and distribute header

  IF (KFGRID_MYPROC==1) THEN

    U = KFGRID_READ_UNIT
    OPEN (U, STATUS="OLD", FILE=PATH, FORM=FORM, IOSTAT=RET)
    IF (RET/=0) CALL ABOR1 (SUB//TRIM(PATH)//": error opening file for reading")

    IF (EXT==EXT_DAT) THEN
      READ (U,*,IOSTAT=RET) S
      IF (S=="KFGRID_V0") THEN
        CALL EMISKF_MSG("WARNING: Old-style Kalman Filter. Format not supported. Cold-start.")
        CLOSE(U)
        IF (LHOOK) CALL DR_HOOK('KFGRID_INIT_FROM_FILE',1,ZHOOK_HANDLE)
        RETURN
      ELSE IF (S=="KFGRID_V1") THEN
        FMT=FMT_DAT00  !file format version
      ELSE
        CALL ABOR1 (SUB//TRIM(PATH)//": unrecognized format version ("//TRIM(S)//")")
      ENDIF
      IF (RET==0) READ (U,*,IOSTAT=RET) KF% NX
      IF (RET==0) READ (U,*,IOSTAT=RET) KF% NY
      IF (RET==0) READ (U,*,IOSTAT=RET) KF% N
      IF (RET==0) READ (U,*,IOSTAT=RET) KF% M
      IF (RET==0) READ (U,*,IOSTAT=RET) NGP
    ELSE IF (EXT==EXT_BIN) THEN
      FMT=FMT_BIN00
                  READ (U, IOSTAT=RET) KF% NX
      IF (RET==0) READ (U, IOSTAT=RET) KF% NY
      IF (RET==0) READ (U, IOSTAT=RET) KF% N
      IF (RET==0) READ (U, IOSTAT=RET) KF% M
      IF (RET==0) READ (U, IOSTAT=RET) NGP
    ENDIF
    IF (RET/=0) CALL ABOR1(SUB//TRIM(PATH)//": error reading header")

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
    CALL ABOR1 (SUB//TRIM(PATH)//": header corrupted")
  ENDIF



  ! allocate MPL buffers

  IF (NGP>0) THEN
                ALLOCATE (RBUF(KF%N + 1 + ((KF%N*KF%N+KF%N)/2), NGP), STAT=RET)
    IF (RET==0) ALLOCATE (IBUF(3, NGP), STAT=RET)
    IF (RET/=0) CALL ABOR1(SUB//"memory allocation failed")
  ENDIF



  ! read atlas data

  IF (KFGRID_MYPROC==1) THEN

    IF (FMT==FMT_DAT00) THEN

      DO I=1,NGP
        ! gridpoint indices
        READ(U,'(I10,I10)',IOSTAT=RET) (IBUF(J,I),J=1,2)
        ! state vector
        IF (RET==0) READ(U,'(E14.6)', IOSTAT=RET) (RBUF(J,I),J=1,KF%N)
        ! covariance matrix
        IR = KF%N + 1
        DO J=1,KF%N
          IF (RET==0) READ(U,'(100E14.6)',IOSTAT=RET) RBUF(IR:IR+J-1,I)
          IR = IR + J
        ENDDO
        ! situation-dependent system noise
        IF (RET==0) READ(U,'(100E14.6)',IOSTAT=RET) RBUF(IR,I)

        ! observation counts
        IF (RET==0) READ(U,'(I10)',IOSTAT=RET) IBUF(3,I)
        IF (RET/=0) THEN
          WRITE(S,'(I0.8)') I
          CALL ABOR1(SUB//TRIM(PATH)//": error reading record "//TRIM(S))
        ENDIF
      ENDDO

    ELSE IF (EXT==EXT_BIN) THEN

      IF (FMT==FMT_BIN00 .AND. NGP>0) THEN
                    READ (U, IOSTAT=RET) IBUF
        IF (RET==0) READ (U, IOSTAT=RET) RBUF
        IF (RET/=0) CALL ABOR1(SUB//TRIM(PATH)//": error reading atlas")
      ENDIF

    ENDIF

  ENDIF


  ! distribute atlas data

  IF (KFGRID_USE_MPL .AND. NGP>0) THEN
    CALL MPL_BROADCAST (IBUF, KROOT=1, KTAG=5556, CDSTRING=SUB)
    CALL MPL_BROADCAST (RBUF, KROOT=1, KTAG=5556, CDSTRING=SUB)
  ENDIF



  ! initialize Kalman Filter Grid

  CALL KFGRID_INIT(KF, KF%NX, KF%NY, KF%N, KF%M)


  ! copy from buffers to KF Grid

  DO K=1,NGP
    IX = IBUF(1,K);
    IY = IBUF(2,K);
    IF (IX<1 .OR. IX>KF%NX .OR. IY<1 .OR. IY>KF%NY) THEN
      WRITE(S,'(A13,I0.6,A1,I0.6,A12,I0.8,A13)') &
            "coordinates (", IX, ",", IY, ") of record ", K, " out of range"
      CALL ABOR1 (SUB//TRIM(path)//": "//TRIM(S))
    ENDIF
    KF%X(IX,IY,1:KF%N) = RBUF(1:KF%N,K)
    IR = KF%N + 1
    DO L=1,KF%N
      KF%P(IX,IY,1:L,L) = RBUF(IR:(IR+L-1), K)
      IR = IR + L
    ENDDO
    ! Use symmetry
    IF(KF%N > 1)THEN
      DO L=1,KF%N-1
        KF%P(IX,IY,L+1:KF%N,L) = KF%P(IX,IY,L,L+1:KF%N)
      ENDDO
    ENDIF

    KF%QSIT(IX,IY) = RBUF(IR, K)
    KF%NOBS(IX,IY) = IBUF(3, K)
  ENDDO

  IF (NGP>1) THEN
    DEALLOCATE (IBUF)
    DEALLOCATE (RBUF)
  ENDIF

  IF (KFGRID_MYPROC==1) THEN
    CLOSE (U)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('KFGRID_INIT_FROM_FILE',1,ZHOOK_HANDLE)

  RETURN

END SUBROUTINE
