      SUBROUTINE TQLB(N,D,E,BND,IERR)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: IERR
      INTEGER(KIND=JPIM) :: N
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: BND(N)
      REAL(KIND=JPRB) :: D(N)
      REAL(KIND=JPRB) :: E(N)
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: C, C2, C3, DL1, EL1, F, G, H, P, R, S, S2
      REAL(KIND=JPRB) :: TST1, TST2
      INTEGER(KIND=JPIM) :: I, II, J, L, L1, L2, M, MML
!     .. External Functions ..
      REAL(KIND=JPRB),EXTERNAL :: PYTHAG
!     .. Executable Statements ..
!
!     THIS SUBROUTINE IS A MODIFICATION OF THE ALGOL PROCEDURE TQL1,
!     NUM. MATH. 11, 293-306(1968) BY BOWDLER, MARTIN, REINSCH, AND
!     WILKINSON.
!     HANDBOOK FOR AUTO. COMP., VOL.II-LINEAR ALGEBRA, 227-240(1971).
!
!     THIS SUBROUTINE FINDS THE EIGENVALUES OF A SYMMETRIC
!     TRIDIAGONAL MATRIX BY THE QL METHOD.
!
!     ON INPUT
!
!        N IS THE ORDER OF THE MATRIX.
!
!        D CONTAINS THE DIAGONAL ELEMENTS OF THE INPUT MATRIX.
!
!        E CONTAINS THE SUBDIAGONAL ELEMENTS OF THE INPUT MATRIX
!          IN ITS LAST N-1 POSITIONS.  E(1) IS ARBITRARY.
!
!      ON OUTPUT
!
!        D CONTAINS THE EIGENVALUES IN ASCENDING ORDER.  IF AN
!          ERROR EXIT IS MADE, THE EIGENVALUES ARE CORRECT AND
!          ORDERED FOR INDICES 1,2,...IERR-1, BUT MAY NOT BE
!          THE SMALLEST EIGENVALUES.
!
!        E HAS BEEN DESTROYED.
!
!        BND WILL HOLD THE TOP ELEMENTS OF THE NORMALIZED EIGENVECTORS.
!
!        IERR IS SET TO
!          ZERO       FOR NORMAL RETURN,
!          J          IF THE J-TH EIGENVALUE HAS NOT BEEN
!                     DETERMINED AFTER 30 ITERATIONS.
!
!     CALLS PYTHAG FOR  SQRT(A*A + B*B) .
!
!     QUESTIONS AND COMMENTS SHOULD BE DIRECTED TO BURTON S. GARBOW,
!     MATHEMATICS AND COMPUTER SCIENCE DIV, ARGONNE NATIONAL LABORATORY
!
!     THIS VERSION DATED AUGUST 1983 (MAY 1989).
!
!     ------------------------------------------------------------------
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('TQLB',0,ZHOOK_HANDLE)
      IERR = 0
      BND(1) = 1.0_JPRB
      IF (N.EQ.1) GO TO 280
!
      DO 20 I = 2, N
         BND(I) = 0.0_JPRB
         E(I-1) = E(I)
   20 CONTINUE
!
      F = 0.0_JPRB
      TST1 = 0.0_JPRB
      E(N) = 0.0_JPRB
!
      DO 240 L = 1, N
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
   60    IF (M.EQ.L) GO TO 160
   80    IF (J.EQ.30) GO TO 260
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
         C = 1.0_JPRB
         C2 = C
         EL1 = E(L1)
         S = 0.0_JPRB
         MML = M - L
!        .......... FOR I=M-1 STEP -1 UNTIL L DO -- ..........
         DO 140 II = 1, MML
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
            H = BND(I+1)
            BND(I+1) = S*BND(I) + C*H
            BND(I) = C*BND(I) - S*H
  140    CONTINUE
!
         P = -S*S2*C3*EL1*E(L)/DL1
         E(L) = S*P
         D(L) = C*P
         TST2 = TST1 + ABS(E(L))
         IF (TST2.GT.TST1) GO TO 80
  160    P = D(L) + F
         H = BND(L)
!        .......... ORDER EIGENVALUES ..........
         IF (L.EQ.1) GO TO 200
!        .......... FOR I=L STEP -1 UNTIL 2 DO -- ..........
         DO 180 II = 2, L
            I = L + 2 - II
            IF (P.GE.D(I-1)) GO TO 220
            D(I) = D(I-1)
            BND(I) = BND(I-1)
  180    CONTINUE
!
  200    I = 1
  220    D(I) = P
         BND(I) = H
  240 CONTINUE
!
      GO TO 280
!     .......... SET ERROR -- NO CONVERGENCE TO AN
!                EIGENVALUE AFTER 30 ITERATIONS ..........
  260 IERR = L
  280 CONTINUE
      IF (LHOOK) CALL DR_HOOK('TQLB',1,ZHOOK_HANDLE)
      RETURN
      ENDSUBROUTINE TQLB
