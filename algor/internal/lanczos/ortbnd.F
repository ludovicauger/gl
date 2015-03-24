      SUBROUTINE ORTBND(N,J,ALF,BET,ETA,OLDETA)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRD, JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!     .... Update the eta recurrence.
!
!     .... inputs
!     .... N      dimension of the eigenproblem
!     .... J      dimension of T
!     .... ALF    diagonal elements of the tridiagonal T
!     .... BET    off-diagonal elements of T
!     .... ETA    orthogonality estimate of Lanczos vectors at step J
!     .... OLDETA orthogonality estimate of Lanczos vectors at step J-1
!
!     .... outputs
!     .... ETA    orthogonality estimate of Lanczos vectors at step J+1
!     .... OLDETA orthogonality estimate of Lanczos vectors at step J
!
!     .... BLAS routines:    DSWAP, SSWAP
!
      IMPLICIT NONE
!
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: N
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: ALF(J)
      REAL(KIND=JPRB) :: BET(J)
      REAL(KIND=JPRB) :: ETA(J)
      REAL(KIND=JPRB) :: OLDETA(J)
!     .. Scalars in Common ..
      REAL(KIND=JPRB) :: ANORM, EPS, EPS1, EPS34, EPSN
      REAL(KIND=JPRB) :: RCEPS1, REPS, RNM, TOL
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: T
      INTEGER(KIND=JPIM) :: I
!     .. Common blocks ..
      COMMON            /RDATA/RNM, ANORM, TOL, EPS, EPS1, RCEPS1, EPSN,&
     &                  REPS, EPS34
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ORTBND',0,ZHOOK_HANDLE)
      IF (J.LE.1)  THEN
        IF (LHOOK) CALL DR_HOOK('ORTBND',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      T = ANORM*RCEPS1
      IF (RNM.EQ.0.0_JPRB) THEN
         OLDETA(J-1) = T/TOL
         GO TO 40
      END IF
      IF (J.GT.2) THEN
         OLDETA(1) = (BET(2)*ETA(2)+(ALF(1)-ALF(J))*ETA(1)-BET(J)       &
     &               *OLDETA(1))
         OLDETA(1) = (OLDETA(1)+SIGN(T,OLDETA(1)))/RNM
      END IF
      DO 20 I = 2, J - 2
         OLDETA(I) = BET(I+1)*ETA(I+1) + (ALF(I)-ALF(J))*ETA(I) + BET(I)&
     &               *ETA(I-1) - BET(J)*OLDETA(I)
         OLDETA(I) = (OLDETA(I)+SIGN(T,OLDETA(I)))/RNM
   20 CONTINUE
      OLDETA(J-1) = T/RNM
   40 IF (JPRB == JPRD) THEN
        CALL DSWAP(J-1,OLDETA,1,ETA,1)
      ELSE
        CALL SSWAP(J-1,OLDETA,1,ETA,1)
      ENDIF
      ETA(J) = EPS1
      IF (LHOOK) CALL DR_HOOK('ORTBND',1,ZHOOK_HANDLE)
      ENDSUBROUTINE ORTBND
