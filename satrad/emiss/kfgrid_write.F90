!**** *KFGRID_WRITE* - WRITE KALMAN FILTER GRID TO A FILE

!     Purpose.
!     --------
!       Write Kalman Filter Grid to a file

!**   Interface.
!     ----------
!        *CALL* *KFGRID_WRITE (KF, PATH)

!        Explicit arguments :
!        --------------------
!          KF      - Kalman Filter Grid object (IN)
!          PATH    - file path

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!     Original : 08-02-10
!
!     07 Mar 2011  B.Krzeminski  Added unformatted IO
!
!     ------------------------------------------------------------------

SUBROUTINE KFGRID_WRITE (KF, PATH)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_KFGRID

  IMPLICIT NONE

#include "abor1.intfb.h"

  ! subroutine arguments
  TYPE (KFGRID_TYPE), INTENT(INOUT)  :: KF
  CHARACTER(*), INTENT(IN)           :: PATH

  ! local variables
  INTEGER (KIND=JPIM) :: IX,IY,K,L,IR,NGP,IGP,U,RET,FMT
  REAL    (KIND=JPRB), ALLOCATABLE :: RBUF(:,:)
  INTEGER (KIND=JPIM), ALLOCATABLE :: IBUF(:,:)
  CHARACTER (LEN=80) :: S
  CHARACTER (LEN=4)  :: EXTENSION
  CHARACTER (LEN=11) :: FORM
  CHARACTER (LEN=14), PARAMETER :: SUB = "KFGRID_WRITE: "
  INTEGER(KIND=JPIM), PARAMETER :: FMT_BIN=1
  INTEGER(KIND=JPIM), PARAMETER :: FMT_DAT=2

  EXTENSION = PATH(LEN_TRIM(PATH)-3:LEN_TRIM(PATH))

  IF (EXTENSION=='.dat') THEN
    !ascii file format
    FMT=FMT_DAT
    FORM='FORMATTED'
  ELSE IF (EXTENSION=='.bin') THEN
    !unformatted IO
    FMT=FMT_BIN
    FORM='UNFORMATTED'
  ELSE
    CALL ABOR1 (SUB//TRIM(PATH)//": invalid file extension")
  ENDIF

  ! count gridpoints
  NGP=0
  DO IX=1,KF%NX
    DO IY=1,KF%NY
      IF (KF%NOBS(IX,IY)>0) NGP=NGP+1
    ENDDO
  ENDDO

  U = KFGRID_WRITE_UNIT
  OPEN(U, STATUS="UNKNOWN", FILE=PATH, FORM=FORM, IOSTAT=RET)
  IF (RET/=0) CALL ABOR1(SUB//TRIM(PATH)//": error opening file for writing")

  IF (FMT==FMT_DAT) THEN
                WRITE(U,'(A12)',IOSTAT=RET) "KFGRID_V1" !format version
    IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% NX
    IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% NY
    IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% N     !dimension in model space
    IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% M     !dimension in obs space
    IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  NGP
  ELSE IF (FMT==FMT_BIN) THEN
                WRITE(U,IOSTAT=RET)  KF% NX
    IF (RET==0) WRITE(U,IOSTAT=RET)  KF% NY
    IF (RET==0) WRITE(U,IOSTAT=RET)  KF% N
    IF (RET==0) WRITE(U,IOSTAT=RET)  KF% M
    IF (RET==0) WRITE(U,IOSTAT=RET)  NGP
  ENDIF
  IF (RET/=0) CALL ABOR1(SUB//TRIM(PATH)//": error writing header")


  IF (FMT==FMT_BIN .AND. NGP>0) THEN
                ALLOCATE (RBUF(KF%N + 1 + ((KF%N*KF%N+KF%N)/2), NGP), STAT=RET)
    IF (RET==0) ALLOCATE (IBUF(3, NGP), STAT=RET)
    IF (RET/=0) CALL ABOR1 (SUB//"memory allocation failed")
  ENDIF


  IGP = 0

  DO IX=1,KF%NX
    DO IY=1,KF%NY
      IF (KF%NOBS(IX,IY) > 0) THEN

        IGP = IGP+1   !grid point counter

        IF (FMT==FMT_DAT) THEN

          ! grid indices
          WRITE(U,'(I10,I10)', IOSTAT=RET) IX, IY
          ! state vector
          IF (RET==0) WRITE(U,'(E14.6)', IOSTAT=RET) (KF%X(IX,IY,K),K=1,KF%N)
          ! covariance matrices; these are symmetric, so only output triangle matrix
          DO K=1,KF%N
            IF (RET==0) WRITE(U,'(100E14.6)',IOSTAT=RET) (KF%P(IX,IY,K,L),L=1,K)
          ENDDO
          IF (RET==0) WRITE(U,'(E14.6)',IOSTAT=RET) KF%QSIT(IX,IY)
          IF (RET==0) WRITE(U,'(I10)', IOSTAT=RET) KF%NOBS(IX,IY)
          IF (RET/=0) THEN
            WRITE(S, '(I0.8)') IGP
            CALL ABOR1(SUB//TRIM(PATH)//": error writing record "//TRIM(S))
          ENDIF

        ELSE IF (FMT==FMT_BIN) THEN

          IBUF (1, IGP) = IX  ! x index of this gridpoint
          IBUF (2, IGP) = IY  ! y index of this gridpoint
          ! copy state vector to RBUF
          IR = 1
          DO K=1,KF%N
            RBUF (IR, IGP) = KF%X(IX, IY, K)
            IR = IR + 1
          ENDDO
          ! covariance matrix follows the state vector in RBUF; these are symmetric so only use triangle
          DO K=1,KF%N
            DO L=1,K
              RBUF (IR, IGP) = KF%P(IX,IY,K,L)
              IR = IR + 1
            ENDDO
          ENDDO
          ! situation-dependent system noise
          RBUF (IR, IGP) = KF%QSIT(IX,IY)

          ! number of observations that contributed so far to
          ! this grid point follows IX and IY in IBUF
          IBUF (3, IGP) = KF%NOBS(IX,IY)

        ENDIF


      ENDIF
    ENDDO
  ENDDO


  IF (FMT==FMT_BIN .AND. NGP>0) THEN
    !write entire ouput buffers in one go, using unformatted I/O
    IF (RET==0) WRITE (U, IOSTAT=RET) IBUF
    IF (RET==0) WRITE (U, IOSTAT=RET) RBUF
    IF (RET/=0) CALL ABOR1(SUB//TRIM(PATH)//": error writing atlas")
    DEALLOCATE (IBUF)
    DEALLOCATE (RBUF)
  ENDIF



  CLOSE(U)

  RETURN
END SUBROUTINE

