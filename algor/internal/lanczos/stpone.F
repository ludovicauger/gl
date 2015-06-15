      SUBROUTINE STPONE(YDFIELDS,YDMTRAJ,N,LDOBSC,R,WRK,ALF,NQ,IERR,    &
     &    MSGLVL)
!AUTOPROMOTE
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
      USE FIELDS_MOD , ONLY : FIELDS
      USE MTRAJ_MOD  , ONLY : MTRAJ
      USE PARKIND1, ONLY : JPRD, JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      USE CONTROL_VECTORS
!
!    .... This routine performs the first step of the Lanczos algorithm.
!     .... It performs a step of extended local re-orthogonalization.
!
!     .... N      dimension of the eigenproblem
!     .... LDOBSC .T. if use (OPK_OBSCOR,OPM_OBSCOR) inst. of (OPK,OPM)
!   .... R      an array containing [r(j),q(j),q(j-1),p(j),p(j-1)/Mr(j)]
!     .... ALF    diagonal elements of T
!     .... NQ(4)  location pointers for the array R
!
!     .... BLAS routines:    DATX,DAXPY,DDOT,DSCAL, S...
!     .... subroutines:      STARTV
!     .... user-supplied:    OPK,OPM,STORE
!
!
!
      IMPLICIT NONE
!     .. Scalar Arguments ..
      TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
      TYPE(MTRAJ), INTENT(INOUT) :: YDMTRAJ
      REAL(KIND=JPRB),EXTERNAL :: DDOT, STARTV, SDOT
      INTEGER(KIND=JPIM) :: IERR, MSGLVL, N
      LOGICAL :: LDOBSC
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: ALF(1)
      REAL(KIND=JPRB) :: R(5*N)
      REAL(KIND=JPRB) :: WRK(N)
      TYPE (CONTROL_VECTOR) :: ZVAZY,ZVAZH
      INTEGER(KIND=JPIM) :: NQ(4)
      INTEGER(KIND=JPIM) :: NQN
!     .. Scalars in Common ..
      REAL(KIND=JPRB) :: ANORM, EPS, EPS1, EPS34, EPSN
      REAL(KIND=JPRB) :: RCEPS1, REPS, RNM, TOL
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: ONE, T, ZERO
!     .. External Functions ..
!     .. Common blocks ..
      COMMON            /RDATA/RNM, ANORM, TOL, EPS, EPS1, RCEPS1, EPSN,&
     &                  REPS, EPS34
!     .. Data statements ..
      DATA              ONE, ZERO/1.0_JPRB, 0.0_JPRB/
!     .. Executable Statements ..
!
!     .... get initial vector, default is random
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('STPONE',0,ZHOOK_HANDLE)
      RNM = STARTV(N,LDOBSC,1,R,WRK,NQ,EPS,MSGLVL)
      IF (RNM.EQ.ZERO)  THEN
        IF (LHOOK) CALL DR_HOOK('STPONE',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
!
!     .... normalize starting vector
!
      T = ONE/RNM
      CALL DATX(N,T,R,1,R(NQ(1)),1)
      IF (JPRB == JPRD) THEN
        CALL DSCAL(N,T,R(NQ(3)),1)
      ELSE
        CALL SSCAL(N,T,R(NQ(3)),1)
      ENDIF
!
!     .... take the first step
!
      IF (.NOT.LDOBSC) THEN
        CALL ALLOCATE_CTLVEC(ZVAZY)
        CALL ALLOCATE_CTLVEC(ZVAZH)

        NQN=NQ(3)+N-1
        ZVAZY = R(NQ(3):NQN)
        CALL OPK(YDFIELDS,YDMTRAJ,ZVAZY,ZVAZH)
        CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH, N, R(1:N))
      ELSE
        CALL OPK_OBSCOR(N,R(NQ(3)),R)
      ENDIF
      IF (JPRB == JPRD) THEN
        ALF(1) = DDOT(N,R,1,R(NQ(3)),1)
        CALL DAXPY(N,-ALF(1),R(NQ(1)),1,R,1)
!
!     .... restore local orthogonality
!
        T = DDOT(N,R,1,R(NQ(3)),1)
        CALL DAXPY(N,-T,R(NQ(1)),1,R,1)
      ELSE
        ALF(1) = SDOT(N,R,1,R(NQ(3)),1)
        CALL SAXPY(N,-ALF(1),R(NQ(1)),1,R,1)
!
!     .... restore local orthogonality
!
        T = SDOT(N,R,1,R(NQ(3)),1)
        CALL SAXPY(N,-T,R(NQ(1)),1,R,1)
      ENDIF
      ALF(1) = ALF(1) + T
      IF (.NOT.LDOBSC) THEN
        ZVAZY = R(1:N)
        CALL OPM(YDFIELDS,YDMTRAJ,ZVAZY,ZVAZH)
        NQN=NQ(4)+N-1
        CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH, N, R(NQ(4):NQN))

        CALL DEALLOCATE_CTLVEC(ZVAZY)
        CALL DEALLOCATE_CTLVEC(ZVAZH)
      ELSE
        CALL OPM_OBSCOR(N,R,R(NQ(4)))
      ENDIF
      IF (JPRB == JPRD) THEN
        RNM = SQRT(DDOT(N,R,1,R(NQ(4)),1))
      ELSE
        RNM = SQRT(SDOT(N,R,1,R(NQ(4)),1))
      ENDIF
      ANORM = RNM + ABS(ALF(1))
      TOL = EPSN*ANORM
!
      IF (LHOOK) CALL DR_HOOK('STPONE',1,ZHOOK_HANDLE)
      ENDSUBROUTINE STPONE
