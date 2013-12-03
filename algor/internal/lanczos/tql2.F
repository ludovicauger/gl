      SUBROUTINE TQL2(NM,N,D,E,Z,IERR)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: IERR
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: NM
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: D(N)
      REAL(KIND=JPRB) :: E(N)
      REAL(KIND=JPRB) :: Z(NM,N)
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: C, C2, C3, DL1, EL1, F, G, H, P, R, S, S2
      REAL(KIND=JPRB) :: TST1, TST2
      INTEGER(KIND=JPIM) :: I, II, J, K, L, L1, L2, M, MML
!     .. External Functions ..
      REAL(KIND=JPRB),EXTERNAL :: PYTHAG
!     .. Executable Statements ..
!
!     THIS SUBROUTINE IS A TRANSLATION OF THE ALGOL PROCEDURE TQL2,
!     NUM. MATH. 11, 293-306(1968) BY BOWDLER, MARTIN, REINSCH, AND
!     WILKINSON.
!     HANDBOOK FOR AUTO. COMP., VOL.II-LINEAR ALGEBRA, 227-240(1971).
!
!     THIS SUBROUTINE FINDS THE EIGENVALUES AND EIGENVECTORS
!     OF A SYMMETRIC TRIDIAGONAL MATRIX BY THE QL METHOD.
!     THE EIGENVECTORS OF A FULL SYMMETRIC MATRIX CAN ALSO
!     BE FOUND IF  TRED2  HAS BEEN USED TO REDUCE THIS
!     FULL MATRIX TO TRIDIAGONAL FORM.
!
!     ON INPUT
!
!        NM MUST BE SET TO THE ROW DIMENSION OF TWO-DIMENSIONAL
!          ARRAY PARAMETERS AS DECLARED IN THE CALLING PROGRAM
!          DIMENSION STATEMENT.
!
!        N IS THE ORDER OF THE MATRIX.
!
!        D CONTAINS THE DIAGONAL ELEMENTS OF THE INPUT MATRIX.
!
!        E CONTAINS THE SUBDIAGONAL ELEMENTS OF THE INPUT MATRIX
!          IN ITS LAST N-1 POSITIONS.  E(1) IS ARBITRARY.
!
!        Z CONTAINS THE TRANSFORMATION MATRIX PRODUCED IN THE
!          REDUCTION BY  TRED2, IF PERFORMED.  IF THE EIGENVECTORS
!          OF THE TRIDIAGONAL MATRIX ARE DESIRED, Z MUST CONTAIN
!          THE IDENTITY MATRIX.
!
!      ON OUTPUT
!
!        D CONTAINS THE EIGENVALUES IN ASCENDING ORDER.  IF AN
!          ERROR EXIT IS MADE, THE EIGENVALUES ARE CORRECT BUT
!          UNORDERED FOR INDICES 1,2,...,IERR-1.
!
!        E HAS BEEN DESTROYED.
!
!        Z CONTAINS ORTHONORMAL EIGENVECTORS OF THE SYMMETRIC
!          TRIDIAGONAL (OR FULL) MATRIX.  IF AN ERROR EXIT IS MADE,
!          Z CONTAINS THE EIGENVECTORS ASSOCIATED WITH THE STORED
!          EIGENVALUES.
!
!        IERR IS SET TO
!          ZERO       FOR NORMAL RETURN,
!          J          IF THE J-TH EIGENVALUE HAS NOT BEEN
!                     DETERMINED AFTER 30 ITERATIONS.
!
!     CALLS PYTHAG FOR  DSQRT(A*A + B*B) .
!
!     QUESTIONS AND COMMENTS SHOULD BE DIRECTED TO BURTON S. GARBOW,
!     MATHEMATICS AND COMPUTER SCIENCE DIV, ARGONNE NATIONAL LABORATORY
!
!     THIS VERSION DATED AUGUST 1983.
!
!     ------------------------------------------------------------------
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('TQL2',0,ZHOOK_HANDLE)
      IERR = 0
      IF (N.EQ.1) GO TO 300
!
      DO 20 I = 2, N
         E(I-1) = E(I)
   20 CONTINUE
!
      F = 0.0_JPRB
      TST1 = 0.0_JPRB
      E(N) = 0.0_JPRB
!
      DO 200 L = 1, N
         J = 0
         H = ABS(D(L)) + ABS(E(L))
         IF (TST1.LT.H) TST1 = H
!        .......... LOOK FOR SMALL SUB-DIAGONAL ELEMENT ..........
         DO 40 M = L, N
            TST2 = TST1 + ABS(E(M))
            IF (TST2.EQ.TST1) GO TO 60
!           .......... E(N) IS ALWAYS ZERO, SO THERE IS NO EXIT
!                THROUGH THE BOTTOM OF THE LOOP ..........
   40    CONTINUE
!
   60    IF (M.EQ.L) GO TO 180
   80    IF (J.EQ.30) GO TO 280
         J = J + 1
!        .......... FORM SHIFT ..........
         L1 = L + 1
         L2 = L1 + 1
         G = D(L)
         P = (D(L1)-G)/(2.0_JPRB*E(L))
         R = PYTHAG(P,1.0_JPRB)
         D(L) = E(L)/(P+SIGN(R,P))
         D(L1) = E(L)*(P+SIGN(R,P))
         DL1 = D(L1)
         H = G - D(L)
         IF (L2.GT.N) GO TO 120
!
         DO 100 I = L2, N
            D(I) = D(I) - H
  100    CONTINUE
!
  120    F = F + H
!        .......... QL TRANSFORMATION ..........
         P = D(M)
         C = 1.0E0
         C2 = C
         EL1 = E(L1)
         S = 0.0E0
         MML = M - L
!        .......... FOR I=M-1 STEP -1 UNTIL L DO -- ..........
         DO 160 II = 1, MML
            C3 = C2
            C2 = C
            S2 = S
            I = M - II
            G = C*E(I)
            H = C*P
            R = PYTHAG(P,E(I))
            E(I+1) = S*R
            S = E(I)/R
            C = P/R
            P = C*D(I) - S*G
            D(I+1) = H + S*(C*G+S*D(I))
!           .......... FORM VECTOR ..........
            DO 140 K = 1, N
               H = Z(K,I+1)
               Z(K,I+1) = S*Z(K,I) + C*H
               Z(K,I) = C*Z(K,I) - S*H
  140       CONTINUE
!
  160    CONTINUE
!
         P = -S*S2*C3*EL1*E(L)/DL1
         E(L) = S*P
         D(L) = C*P
         TST2 = TST1 + ABS(E(L))
         IF (TST2.GT.TST1) GO TO 80
  180    D(L) = D(L) + F
  200 CONTINUE
!     .......... ORDER EIGENVALUES AND EIGENVECTORS ..........
      DO 260 II = 2, N
         I = II - 1
         K = I
         P = D(I)
!
         DO 220 J = II, N
            IF (D(J).GE.P) GO TO 220
            K = J
            P = D(J)
  220    CONTINUE
!
         IF (K.EQ.I) GO TO 260
         D(K) = D(I)
         D(I) = P
!
         DO 240 J = 1, N
            P = Z(J,I)
            Z(J,I) = Z(J,K)
            Z(J,K) = P
  240    CONTINUE
!
  260 CONTINUE
!
      GO TO 300
!     .......... SET ERROR -- NO CONVERGENCE TO AN
!                EIGENVALUE AFTER 30 ITERATIONS ..........
  280 IERR = L
  300 CONTINUE
      IF (LHOOK) CALL DR_HOOK('TQL2',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE TQL2
