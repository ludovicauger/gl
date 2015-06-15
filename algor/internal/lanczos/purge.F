      SUBROUTINE PURGE(YDFIELDS,YDMTRAJ,N,LDOBSC,LL,J,R,Q,RA,QA,WRK,    &
     &    ETA,OLDETA,MSGLVL)
!AUTOPROMOTE
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
      USE FIELDS_MOD , ONLY : FIELDS
      USE MTRAJ_MOD  , ONLY : MTRAJ
      USE PARKIND1, ONLY : JPRD, JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      USE CONTROL_VECTORS
!
!     .... This routine examines ETA to decide whether
!     .... re-orthogonalization should be performed.
!
!     .... N      dimension of the eigenproblem
!     .... LDOBSC .T. if use (OPK_OBSCOR,OPM_OBSCOR) inst. of (OPK,OPM)
!     .... LL     no. of initial Lanczos vectors in local orthog.
!     .... J      current Lanczos step
!     .... R      the residual vector to become the next Lanczos vector
!     .... Q      the current Lanczos vector
!     .... RA     the product of the mass matrix and r
!     .... QA     the product of the mass matrix and q
!    .... WRK    a temporary vector to hold the previous Lanczos vectors
!.... ETA    state of orthogonality between r and previous Lanczos vectors
!.... OLDETA state of orthogonality between q and previous Lanczos vectors
!
!     .... BLAS routines:    DAXPY,DDOT,IDAMAX
!     .... subroutines:      none
!     .... user-supplied:    OPM,STORE
!
!
!     %bgn%
      IMPLICIT NONE
!     .. Parameters ..
      TYPE(FIELDS), INTENT(INOUT)        :: YDFIELDS
      TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
      REAL(KIND=JPRB),EXTERNAL :: DDOT, SDOT
      INTEGER(KIND=JPIM),PARAMETER :: RETRQ=2
      INTEGER(KIND=JPIM),PARAMETER :: LMTPRS=250
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: LL
      INTEGER(KIND=JPIM) :: MSGLVL
      INTEGER(KIND=JPIM) :: N
      LOGICAL :: LDOBSC
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: ETA(J)
      REAL(KIND=JPRB) :: OLDETA(J)
      REAL(KIND=JPRB) :: Q(N)
      REAL(KIND=JPRB) :: QA(N)
      REAL(KIND=JPRB) :: R(N)
      REAL(KIND=JPRB) :: RA(N)
      REAL(KIND=JPRB) :: WRK(N)
      TYPE (CONTROL_VECTOR) :: ZVAZY,ZVAZH
!     .. Scalars in Common ..
      REAL(KIND=JPRB) :: ANORM, EPS, EPS1, EPS34, EPSN
      REAL(KIND=JPRB) :: RCEPS1, REPS, RNM, TOL
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: REPS1, T, TQ, TR
      INTEGER(KIND=JPIM) :: I, K, LOOP
      LOGICAL :: LLDOUBLE
!     .. Local Arrays ..
      REAL(KIND=JPRB) :: COSQR(LMTPRS)
!     .. External Functions ..
      INTEGER(KIND=JPIM) :: IDAMAX, ISAMAX
!     .. Common blocks ..
      COMMON           /RDATA/RNM, ANORM, TOL, EPS, EPS1, RCEPS1, EPSN, &
     &                 REPS, EPS34
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('PURGE',0,ZHOOK_HANDLE)
      LLDOUBLE = (JPRB == JPRD)
      IF (MSGLVL.GE.1) THEN
         IF (J.LE.LL+2) THEN
           IF (LLDOUBLE) THEN
             K = IDAMAX(J,ETA(1),1)
           ELSE
             K = ISAMAX(J,ETA(1),1)
           ENDIF
         ELSE
           IF (LLDOUBLE) THEN
             K = IDAMAX(J-(LL+2),ETA(LL+1),1) + LL
           ELSE
             K = ISAMAX(J-(LL+2),ETA(LL+1),1) + LL
           ENDIF
         END IF
         CALL PRRULE(J,6,RNM,TOL,K,ABS(ETA(K)),REPS)
      END IF
      IF (MSGLVL.GE.2) THEN
         CALL PRANGL(J,6,-1.0_JPRB,TOL,EPS,0.0_JPRB,0.0_JPRB,ETA)
      END IF
      IF (MSGLVL.GE.1) THEN
         CALL ANGLES(ABS(N),J,RNM,RA,Q,WRK,COSQR)
         CALL PRANGL(J,6,-1.0_JPRB,TOL,EPS,0.0_JPRB,0.0_JPRB,COSQR)
      END IF
!     %end%
!
      IF (J.LE.LL+1)  THEN
        IF (LHOOK) CALL DR_HOOK('PURGE',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      IF (LLDOUBLE) THEN 
        K = IDAMAX(J-(LL+1),ETA(LL+1),1) + LL
      ELSE
        K = ISAMAX(J-(LL+1),ETA(LL+1),1) + LL
      ENDIF
!
      IF (ABS(ETA(K)).GT.REPS) THEN
         REPS1 = EPS1/REPS
         DO 40 LOOP = 1, 2
            IF (RNM.GT.TOL) THEN
!
!  ....       Bring in a Lanczos vector t and orthogonalize both r and q
!              ....       against it
!
               TQ = 0.0_JPRB
               TR = 0.0_JPRB
               IF (LLDOUBLE) THEN
                 DO 20 I = 1, J - 1
                   CALL STORE(N,RETRQ,I,WRK)
                   T = -DDOT(N,QA,1,WRK,1)
                   TQ = TQ + ABS(T)
                   CALL DAXPY(N,T,WRK,1,Q,1)
                   T = -DDOT(N,RA,1,WRK,1)
                   TR = TR + ABS(T)
                   CALL DAXPY(N,T,WRK,1,R,1)
   20            CONTINUE
               ELSE
                 DO 21 I = 1, J - 1
                   CALL STORE(N,RETRQ,I,WRK)
                   T = -SDOT(N,QA,1,WRK,1)
                   TQ = TQ + ABS(T)
                   CALL SAXPY(N,T,WRK,1,Q,1)
                   T = -SDOT(N,RA,1,WRK,1)
                   TR = TR + ABS(T)
                   CALL SAXPY(N,T,WRK,1,R,1)
   21            CONTINUE
               ENDIF
               IF (.NOT.LDOBSC) THEN
                 CALL ALLOCATE_CTLVEC(ZVAZY)
                 CALL ALLOCATE_CTLVEC(ZVAZH)

                 ZVAZY = Q(:)
                 CALL OPM(YDFIELDS,YDMTRAJ,ZVAZY,ZVAZH)
                 CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH, N, QA(:))
               ELSE
                 CALL OPM_OBSCOR(N,Q,QA)
               ENDIF
!
!              ....          restore local orthogonality
!
               IF (LLDOUBLE) THEN 
                 T = -DDOT(N,R,1,QA,1)
                 TR = TR + ABS(T)
                 CALL DAXPY(N,T,Q,1,R,1)
               ELSE
                 T = -SDOT(N,R,1,QA,1)
                 TR = TR + ABS(T)
                 CALL SAXPY(N,T,Q,1,R,1)
               ENDIF
!
               IF (.NOT.LDOBSC) THEN
                 ZVAZY = R(:)
                 CALL OPM(YDFIELDS,YDMTRAJ,ZVAZY,ZVAZH)
                 CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH, N, RA(:))

                 CALL DEALLOCATE_CTLVEC(ZVAZY)
                 CALL DEALLOCATE_CTLVEC(ZVAZH)
               ELSE
                 CALL OPM_OBSCOR(N,R,RA)
               ENDIF
               IF (LLDOUBLE) THEN
                 RNM = SQRT(DDOT(N,RA,1,R,1))
               ELSE
                 RNM = SQRT(SDOT(N,RA,1,R,1))
               ENDIF
!              %bgn%
               IF (MSGLVL.GE.1) THEN
                  CALL ANGLES(N,J,RNM,RA,Q,WRK,COSQR)
                  IF (RNM.EQ.0.0_JPRB) THEN
                     CALL PRANGL(J,6,RNM,TOL,EPS,TQ/REPS1,              &
     &                           TR/(REPS1*EPS1),COSQR)
                  ELSE
                     CALL PRANGL(J,6,RNM,TOL,EPS,TQ/REPS1,              &
     &                           TR/(REPS1*RNM),COSQR)
                  END IF
               END IF
!              %end%
               IF (TQ.LE.REPS1 .AND. TR.LE.REPS1*RNM) GO TO 60
            END IF
   40    CONTINUE
   60    DO 80 I = LL + 1, J
            ETA(I) = EPS1
            OLDETA(I) = EPS1
   80    CONTINUE
      END IF
      IF (LHOOK) CALL DR_HOOK('PURGE',1,ZHOOK_HANDLE)
      ENDSUBROUTINE PURGE
