      SUBROUTINE LANSO(YDFIELDS,YDMTRAJ,N,LDOBSC,LANMAX,MAXPRS,ENDL,    &
     &                  ENDR,J,NEIG,RITZ,    BND,R,WRK,ALF,BET,ETA,     &
     &                  OLDETA,NQ,IERR,MSGLVL)
!AUTOPROMOTE
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
      USE FIELDS_MOD , ONLY : FIELDS
      USE MTRAJ_MOD  , ONLY : MTRAJ
      USE PARKIND1, ONLY : JPRD, JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      USE CONTROL_VECTORS
!
!     .... inputs
!     .... N      dimension of the eigenproblem
!     .... LDOBSC .T. if use (OPK_OBSCOR,OPM_OBSCOR) inst. of (OPK,OPM)
!     .... LANMAX upper limit to the number of Lanczos steps
!     .... MAXPRS upper limit to the number of wanted eigenpairs
! .... ENDL   left end of the interval containing the wanted eigenvalues
!.... ENDR   right end of the interval containing the wanted eigenvalues
!
!     .... work space
!     .... R      holds 5 vectors of length n. see the text for details.
! .... NQ(4)  contains the pointers to the begining of each vector in R.
!     .... ALF    array to hold diagonal of the tridiagonal T
!     .... BET    array to hold off-diagonal of T
!     .... ETA    orthogonality estimate of lanczos vectors at step j
!     .... OLDETA orthogonality estimate of lanczos vectors at step j-1
!
!     .... outputs
!     .... J      actual number of Lanczos steps taken
!     .... NEIG   number of computed eigenpairs
!     .... RITZ   array to hold the converged Ritz values
!     .... BND    array to hold the error bounds
!     .... IERR   error flag
!
!     .... BLAS routines:    DATX,DAXPY,DCOPY,DDOT,DSCAL,IDAMAX
!     .... subroutines:      DSORT2,TQLB,ORTBND,PURGE,STARTV,STPONE
!     .... user-supplied:    OPK,OPM,STORE
!
!
!
!
!
      IMPLICIT NONE
!     .. Parameters ..
      TYPE(FIELDS), INTENT(INOUT)        :: YDFIELDS
      TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
      REAL(KIND=JPRB),EXTERNAL :: DDOT, STARTV, SDOT
      INTEGER(KIND=JPIM),PARAMETER :: STORQ=1
      INTEGER(KIND=JPIM),PARAMETER :: RETRQ=2
      INTEGER(KIND=JPIM),PARAMETER :: STORP=3
      INTEGER(KIND=JPIM),PARAMETER :: RETRP=4
      INTEGER(KIND=JPIM),PARAMETER :: MAXLL=2
      REAL(KIND=JPRB),PARAMETER :: FOUR=4.0E0_JPRB
!     .. Scalar Arguments ..
      REAL(KIND=JPRB) :: ENDL
      REAL(KIND=JPRB) :: ENDR
      INTEGER(KIND=JPIM) :: IERR
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: LANMAX
      INTEGER(KIND=JPIM) :: MAXPRS
      INTEGER(KIND=JPIM) :: MSGLVL
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: NEIG
      LOGICAL :: LDOBSC
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: ALF(LANMAX)
      REAL(KIND=JPRB) :: BET(LANMAX+1)
      REAL(KIND=JPRB) :: BND(LANMAX)
      REAL(KIND=JPRB) :: ETA(LANMAX)
      REAL(KIND=JPRB) :: OLDETA(LANMAX)
      REAL(KIND=JPRB) :: R(5*N)
      REAL(KIND=JPRB) :: RITZ(LANMAX)
      REAL(KIND=JPRB) :: WRK(N)
      TYPE (CONTROL_VECTOR) :: ZVAZY,ZVAZH
      INTEGER(KIND=JPIM) :: NQ(4)
!     .. Scalars in Common ..
      REAL(KIND=JPRB) :: ANORM, EPS, EPS1, EPS34, EPSN
      REAL(KIND=JPRB) :: RCEPS1, REPS, RNM, TOL
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: GAP, GAPL, ONE, T, ZERO
      INTEGER(KIND=JPIM) :: FIRST, I, ID1, ID2, ID3, L, LAST, LL, MID
      LOGICAL :: ENOUGH, LLDOUBLE
!     .. External Functions ..
      INTEGER(KIND=JPIM) :: IDAMAX,NQN, ISAMAX
!     .. Common blocks ..
      COMMON           /RDATA/RNM, ANORM, TOL, EPS, EPS1, RCEPS1, EPSN, &
     &                 REPS, EPS34
!     .. Data statements ..
      DATA             ONE, ZERO/1.0E0, 0.0E0/
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('LANSO',0,ZHOOK_HANDLE)
      LLDOUBLE = (JPRB == JPRD)
      CALL STPONE(YDFIELDS,YDMTRAJ,N,LDOBSC,R,WRK,ALF,NQ,IERR,MSGLVL)
      J = 1
      IF (N.EQ.1) THEN
         NEIG = 1
         RITZ(1) = ALF(1)
         BND(1) = ZERO
      ELSE IF (IERR.NE.0) THEN
         NEIG = 0
         IF (LHOOK) CALL DR_HOOK('LANSO',1,ZHOOK_HANDLE)
         RETURN
      END IF
!
      ETA(1) = EPS1
      OLDETA(1) = EPS1
!
      LL = 0
!     %bgn%
      IF (MSGLVL.GE.1) THEN
         CALL PURGE(YDFIELDS,YDMTRAJ,N,LDOBSC,LL,1,R,R(NQ(1)),          &
     &     R(NQ(4)),R(NQ(3)),         WRK,ETA,OLDETA,MSGLVL)
      END IF
!     %end%
      FIRST = 2
      LAST = MIN(MAXPRS+MAX(8,MAXPRS),LANMAX)
      ENOUGH = .FALSE.
      DO 240 ID1 = 1, MAXPRS
         IF (ENOUGH) GO TO 260
         IF (RNM.LE.TOL) RNM = ZERO
!
!        ....    lanczos loop
!
         DO 40 J = FIRST, LAST
            MID = NQ(2)
            NQ(2) = NQ(1)
            NQ(1) = MID
            MID = NQ(3)
            NQ(3) = NQ(4)
            NQ(4) = MID
            CALL STORE(N,STORQ,J-1,R(NQ(2)))
            IF (J-1.LE.MAXLL) CALL STORE(N,STORP,J-1,R(NQ(4)))
            BET(J) = RNM
!
!           ...        Restart if invariant subspace is found
!
            IF (BET(J).EQ.ZERO) THEN
               RNM = STARTV(N,LDOBSC,J,R,WRK,NQ,EPS,MSGLVL)
               ENOUGH = RNM .EQ. ZERO
               IF (ENOUGH) GO TO 60
            END IF
!
!           ....       take a Lanczos step
!
            T = ONE/RNM
            CALL DATX(N,T,R,1,R(NQ(1)),1)
            IF (LLDOUBLE) THEN
              CALL DSCAL(N,T,R(NQ(3)),1)
            ELSE
              CALL SSCAL(N,T,R(NQ(3)),1)
            ENDIF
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
            IF (LLDOUBLE) THEN
              CALL DAXPY(N,-RNM,R(NQ(2)),1,R,1)
            ELSE
              CALL SAXPY(N,-RNM,R(NQ(2)),1,R,1)
            ENDIF
!
            IF (LLDOUBLE) THEN
              ALF(J) = DDOT(N,R,1,R(NQ(3)),1)
              CALL DAXPY(N,-ALF(J),R(NQ(1)),1,R,1)
            ELSE
              ALF(J) = SDOT(N,R,1,R(NQ(3)),1)
              CALL SAXPY(N,-ALF(J),R(NQ(1)),1,R,1)
            ENDIF
!
!           ....       orthogonalize against initial Lanczos vectors
!
            IF (J.LE.MAXLL+1 .AND. ABS(ALF(J-1)).GT.FOUR*ABS(ALF(J)))   &
     &          THEN
               LL = J - 1
!              %bgn%
               IF (MSGLVL.GE.1) THEN
                  WRITE(6,99999) 'LL =', LL, ' |ALF(', J - 1,           &
     &            ')/ALF(', J, ')|=', ABS(ALF(J-1))/MAX(ABS(ALF(J)),    &
     &            EPS1)
               END IF
!              %end%
            END IF
            DO 20 I = 1, MIN(LL,J-2)
               CALL STORE(N,RETRP,I,WRK)
               IF (LLDOUBLE) THEN
                 T = DDOT(N,WRK,1,R,1)
                 CALL STORE(N,RETRQ,I,WRK)
                 CALL DAXPY(N,-T,WRK,1,R,1)
               ELSE
                 T = SDOT(N,WRK,1,R,1)
                 CALL STORE(N,RETRQ,I,WRK)
                 CALL SAXPY(N,-T,WRK,1,R,1)
               ENDIF
               ETA(I) = EPS1
               OLDETA(I) = EPS1
   20       CONTINUE
!
!           ....       extended local reorthogonalization
!
            IF (LLDOUBLE) THEN
              T = DDOT(N,R,1,R(NQ(4)),1)
              CALL DAXPY(N,-T,R(NQ(2)),1,R,1)
              IF (BET(J).GT.ZERO) BET(J) = BET(J) + T
              T = DDOT(N,R,1,R(NQ(3)),1)
              CALL DAXPY(N,-T,R(NQ(1)),1,R,1)
            ELSE
              T = SDOT(N,R,1,R(NQ(4)),1)
              CALL SAXPY(N,-T,R(NQ(2)),1,R,1)
              IF (BET(J).GT.ZERO) BET(J) = BET(J) + T
              T = SDOT(N,R,1,R(NQ(3)),1)
              CALL SAXPY(N,-T,R(NQ(1)),1,R,1)
            ENDIF
            ALF(J) = ALF(J) + T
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
            IF (LLDOUBLE) THEN
              RNM = SQRT(DDOT(N,R,1,R(NQ(4)),1))
            ELSE
              RNM = SQRT(SDOT(N,R,1,R(NQ(4)),1))
            ENDIF
            ANORM = BET(J) + ABS(ALF(J)) + RNM
            TOL = EPSN*ANORM
!
!           ....       update the orthogonality bounds
!
            CALL ORTBND(N,J,ALF,BET,ETA,OLDETA)
!
!           ....       restore the orthogonality state when needed
!
!           CALL PURGE(...,ETA,OLDETA,MSGLVL)
            CALL PURGE(YDFIELDS,YDMTRAJ,N,LDOBSC,LL,J,R,R(NQ(1)),       &
     &                  R(NQ(4)),R(NQ(3)),      WRK,ETA,OLDETA,MSGLVL)
            IF (RNM.LE.TOL) RNM = ZERO
   40    CONTINUE
         J = LAST
   60    IF (ENOUGH) J = J - 1
         FIRST = J + 1
         BET(J+1) = RNM
!
!        ....    Now analyze T
!
         L = 1
         DO 140 ID2 = 1, J
            IF (L.GT.J) GO TO 160
            DO 80 I = L, J
               IF (BET(I+1).EQ.ZERO) GO TO 100
   80       CONTINUE
            I = J
!           ....       Now i is at the end of an unreduced submatrix
!
  100       IF (LLDOUBLE) THEN
              CALL DCOPY(I-L+1,ALF(L),1,RITZ(L),-1)
              IF (I.GT.L) CALL DCOPY(I-L,BET(L+1),1,WRK(L+1),-1)
            ELSE
              CALL SCOPY(I-L+1,ALF(L),1,RITZ(L),-1)
              IF (I.GT.L) CALL SCOPY(I-L,BET(L+1),1,WRK(L+1),-1)
            ENDIF
            CALL TQLB(I-L+1,RITZ(L),WRK(L),BND(L),IERR)
            IF (IERR.NE.0) THEN
               WRITE(6,*) ' TQLB failed to converge (ierr =', IERR, ')'
               WRITE(6,*) ' L =', L, ' I =', I
               WRITE(6,*) (ID3,RITZ(ID3),WRK(ID3),BND(ID3),ID3=L,I)
            END IF
!           %bgn%
            IF (MSGLVL.GE.1) THEN
               WRITE(6,99998) 'TQLB exited with IERR =', IERR
               IF (LLDOUBLE) THEN
                 T = DDOT(I-L+1,BND(L),1,BND(L),1)
               ELSE
                 T = SDOT(I-L+1,BND(L),1,BND(L),1)
               ENDIF
               WRITE(6,99997) 'TQLB delivered...', ' J =', J,           &
     &           ' FIRST =', FIRST, ' LAST =', LAST, ' ID1 =', ID1,     &
     &           ' L =', L,' I =', I, ' |BND|^2 =', T
               WRITE(6,99996) (ID3,RITZ(ID3),BND(ID3),ALF(ID3),BET(ID3),&
     &           ID3=L,I)
            END IF
!           %end%
            DO 120 ID3 = L, I
               BND(ID3) = RNM*ABS(BND(ID3))
  120       CONTINUE
            L = I + 1
  140    CONTINUE
!
!        ....    Sort eigenvalues into increasing order
!
  160    CALL DSORT2(J,RITZ,BND)
!        %bgn%
         IF (MSGLVL.GE.4) THEN
            WRITE(6,99995) 'DSORT2 delivered...'
            WRITE(6,99994) (ID3,RITZ(ID3),BND(ID3),ID3=1,J)
         END IF
!        %end%
!
!        ....    Massage error bounds for very close Ritz values
!
         IF (LLDOUBLE) THEN
           MID = IDAMAX(J,BND,1)
         ELSE
           MID = ISAMAX(J,BND,1)
         ENDIF
         DO 200 L = -1, 1, 2
            DO 180 I = ((J+1)-L*(J-1))/2, MID - L, L
               IF (ABS(RITZ(I+L)-RITZ(I)).LT.EPS34*ABS(RITZ(I))) THEN
                  IF (BND(I).GT.TOL .AND. BND(I+L).GT.TOL) THEN
                     BND(I+L) = SQRT(BND(I)**2+BND(I+L)**2)
                     BND(I) = ZERO
                  END IF
               END IF
  180       CONTINUE
  200    CONTINUE
!
!        ....    Refine the error bounds
!
         NEIG = 0
         GAPL = RITZ(J) - RITZ(1)
         DO 220 I = 1, J
            GAP = GAPL
            IF (I.LT.J) GAPL = RITZ(I+1) - RITZ(I)
            GAP = MIN(GAP,GAPL)
            IF (GAP.GT.BND(I)) THEN
               BND(I) = BND(I)*(BND(I)/GAP)
            END IF
            IF (BND(I).LE.16.0_JPRB*EPS*ABS(RITZ(I))) THEN
               NEIG = NEIG + 1
               ENOUGH = ENOUGH .OR. ENDL .LT. RITZ(I) .AND. RITZ(I)     &
     &                  .LT. ENDR
            END IF
  220    CONTINUE
!
!        ....    Should we stop?
!
         IF (NEIG.LT.MAXPRS) THEN
            IF (NEIG.EQ.0) THEN
               LAST = FIRST + 8
            ELSE
               LAST = FIRST + MAX(2,((J-6)*(MAXPRS-NEIG))/NEIG)
            END IF
            LAST = MIN(LAST,LANMAX)
         ELSE
            ENOUGH = .TRUE.
         END IF
         ENOUGH = ENOUGH .OR. FIRST .GT. LANMAX
  240 CONTINUE
  260 CALL STORE(N,STORQ,J,R(NQ(1)))
      IF (LHOOK) CALL DR_HOOK('LANSO',1,ZHOOK_HANDLE)
      RETURN
!
99999 FORMAT (/1X,A,I3,A,I1,A,I1,A,1P,D9.1)
99998 FORMAT (/1X,A,I5)
99997 FORMAT (/1X,A,3(A,I3),/20X,3(A,I3),A,1P,D22.14,/3X,'I',9X,'RITZ(',&
     &       'I)',8X,'(',8X,'BND(I)',8X,')',7X,'ALF(I)',6X,'BET(I)')
99996 FORMAT (1X,I3,1X,1P,D22.14,1X,'(',D22.14,')',4X,D11.3,1X,D11.3)
99995 FORMAT (/1X,A)
99994 FORMAT (1X,I3,1X,1P,D22.14,1X,'(',D22.14,')')
      ENDSUBROUTINE LANSO
