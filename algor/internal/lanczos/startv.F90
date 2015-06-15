REAL(KIND=JPRB) FUNCTION STARTV(N,LDOBSC,J,R,WRK,NQ,EPS,MSGLVL)

USE PARKIND1, ONLY : JPRD, JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

#ifndef SGI

USE CONTROL_VECTORS

!     .... This routine delivers a starting vector in R and returns |R|;
!     .... it returns ZERO if range is spanned or if no starting vector
!     .... within range of operator can be found.
!
!     .... N      dimension of the eigenproblem
!     .... LDOBSC .T. if use (OPK_OBSCOR,OPM_OBSCOR) inst. of (OPK,OPM)
!     .... J      starting index for a Lanczos run
!   .... R      an array containing [r(j),q(j),q(j-1),p(j),p(j-1)/Mr(j)]
!     .... NQ(4)  location pointers for the array R

!     .... BLAS routines:    DAXPY,DDOT, SAXPY,SDOT
!     .... user-supplied:    OPK,OPM,STORE



IMPLICIT NONE

!     .. Parameters ..
INTEGER(KIND=JPIM),PARAMETER :: RETRQ=2
!     .. Scalar Arguments ..
REAL(KIND=JPRB) :: EPS
REAL(KIND=JPRB) :: HARVEST
INTEGER(KIND=JPIM) :: J
INTEGER(KIND=JPIM) :: MSGLVL
INTEGER(KIND=JPIM) :: N
LOGICAL :: LDOBSC
!     .. Array Arguments ..
REAL(KIND=JPRB) :: R(5*N)
REAL(KIND=JPRB) :: WRK(N)
TYPE (CONTROL_VECTOR) :: ZVAZY,ZVAZH
INTEGER(KIND=JPIM) :: NQ(4)
!     .. Local Scalars ..
REAL(KIND=JPRB) :: ONE, RNM2, T, ZERO
INTEGER(KIND=JPIM) :: I, ID, IRAND, LOOP,ISEED,NQN
!     .. External Functions ..
!    Bit dodgy but only the correct precision should be used...
REAL(KIND=JPRB),EXTERNAL :: DDOT, SDOT 
LOGICAL :: LLDOUBLE

!     .. Data statements ..
DATA                             ONE, ZERO/1.0_JPRB, 0.0_JPRB/
!     .. Executable Statements ..
!
!     .... get initial vector, default is random
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STARTV',0,ZHOOK_HANDLE)

IF (JPRD == JPRB) THEN
  LLDOUBLE = .TRUE.
ELSE
  LLDOUBLE = .FALSE.
ENDIF

IF (LLDOUBLE) THEN
  RNM2 = DDOT(N,R,1,R,1)
ELSE
  RNM2 = SDOT(N,R,1,R,1)
ENDIF
IRAND = 918272 + J
ISEED=J*3*N


DO ID = 1, 3
  IF (ID.GT.1 .OR. J.GT.1 .OR. RNM2.EQ.ZERO) THEN
    DO I = 1, N
      ISEED=ISEED+2
      CALL RANDOM_SEED(ISEED)
      CALL RANDOM_NUMBER(HARVEST)
      R(I) = HARVEST - 0.5_JPRB
    ENDDO
  ENDIF
  IF (.NOT.LDOBSC) THEN
    CALL ALLOCATE_CTLVEC(ZVAZY)
    CALL ALLOCATE_CTLVEC(ZVAZH)

    ZVAZY = R(1:N)
    CALL OPM(ZVAZY,ZVAZH)
!
!     ....    apply operator to put R in range (essential if M singular)
!
    CALL OPK(ZVAZH,ZVAZY)
    CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZY, N, R(1:N))

    CALL OPM(ZVAZY,ZVAZH)
    NQN=NQ(3)+N-1
    CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH, N, R(NQ(3):NQN))

    CALL DEALLOCATE_CTLVEC(ZVAZY)
    CALL DEALLOCATE_CTLVEC(ZVAZH)
  ELSE
    CALL OPM_OBSCOR(N,R,R(NQ(3)))
!
!     ....    apply operator to put R in range (essential if M singular)
!
    CALL OPK_OBSCOR(N,R(NQ(3)),R)
    CALL OPM_OBSCOR(N,R,R(NQ(3)))
  ENDIF
!
  IF (LLDOUBLE) THEN
    RNM2 = DDOT(N,R,1,R(NQ(3)),1)
  ELSE
    RNM2 = SDOT(N,R,1,R(NQ(3)),1)
  ENDIF
  IF ((J.GT.1).AND.(RNM2 /= ZERO)) THEN
    DO LOOP = 1, 2
      DO I = 1, J - 1
        CALL STORE(N,RETRQ,I,WRK)
        IF (LLDOUBLE) THEN
          T = -DDOT(N,R(NQ(3)),1,WRK,1)
          CALL DAXPY(N,T,WRK,1,R,1)
        ELSE
          T = -SDOT(N,R(NQ(3)),1,WRK,1)
          CALL SAXPY(N,T,WRK,1,R,1)
        ENDIF
      ENDDO
      IF (.NOT.LDOBSC) THEN
        CALL ALLOCATE_CTLVEC(ZVAZY)
        CALL ALLOCATE_CTLVEC(ZVAZH)

        ZVAZY = R(1:N)
        CALL OPM(ZVAZY,ZVAZH)
        NQN=NQ(3)+N-1
        CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH, N, R(NQ(3):NQN))

        CALL DEALLOCATE_CTLVEC(ZVAZY)
        CALL DEALLOCATE_CTLVEC(ZVAZH)
      ELSE
        CALL OPM_OBSCOR(N,R,R(NQ(3)))
      ENDIF
      IF (LLDOUBLE) THEN
        T = DDOT(N,R(NQ(3)),1,R,1)
      ELSE
        T = SDOT(N,R(NQ(3)),1,R,1)
      ENDIF
!              %bgn%
      IF (MSGLVL.GE.1) THEN
        WRITE(6,99999) ID, ' J =', J, ' LOOP =', LOOP, ' T =',&
          &              T, ' RNM2 =', RNM2, ' T/RNM2 =', T/RNM2
      ENDIF
!              %end%
      IF (T.LE.EPS*RNM2) THEN
        T = ZERO
        EXIT
      ENDIF
    ENDDO
    RNM2 = T
  ENDIF
  IF (RNM2.GT.ZERO) EXIT
ENDDO
STARTV = SQRT(RNM2)

IF (LHOOK) CALL DR_HOOK('STARTV',1,ZHOOK_HANDLE)
RETURN
!
99999 FORMAT (/1X,'STARTV[',I1,']',A4,I3,A,I2,1P,3(A,D10.2))
#else
USE PARKIND1, ONLY : JPRB
REAL(KIND=JPRB) :: STARTV
#endif
ENDFUNCTION STARTV
