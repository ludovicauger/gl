      SUBROUTINE LANDR(YDFIELDS,YDMTRAJ,N,LDOBSC,LANMAX,MAXPRS,CONDM,   &
     &                  ENDL,ENDR,EV,KAPPA, J,NEIG,RITZ,BND,W,NW,       &
     &                  IERR,MSGLVL,KPROC)
!AUTOPROMOTE
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
      USE FIELDS_MOD , ONLY : FIELDS
      USE MTRAJ_MOD  , ONLY : MTRAJ
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!  .... The program make a Lanczos run using a linear operator that acts
! .... through a user supplied subroutine called OPK in order to compute
!     .... either all eigenvalues outside an interval [endl,endr] or the
!     .... first MAXPRS eigenvalues, whichever occurs first.  The inner
!  .... product is defined implicitly by a user supplied subroutine OPM.
!
!            *****************************************
!            *                                       *
!            *         LANCZOS ALORITHM WITH         *
!            *      SELECTIVE ORTHOGONALIZATION      *
!            *            L  A  N  S  O              *
!            *      (Using Simon's Recurrence)       *
!            *                                       *
!            *****************************************
!
!     .... inputs
!     .... N      dimension of the eigenproblem
!     .... LDOBSC .T. if use (OPK_OBSCOR,OPM_OBSCOR) inst. of (OPK,OPM)
!     .... LANMAX upper limit to the number of Lanczos steps
!     .... MAXPRS upper limit to the number of wanted eigenpairs
!     .... CONDM  estimated condition number of M
!.... ENDL   left end of the interval containing the UNwanted eigenvalues
!.... ENDR   right end of the interval containing the UNwanted eigenvalues
!     .... EV     .LE.0 means eigenvalues only,
!   ....        .GT.0 means both eigenvalues and eigenvectors are wanted
!   ....              and EV becomes the output channel for eigenvectors
! .... KAPPA  relative accuracy of Ritz values acceptable as eigenvalues
!    ....        (KAPPA will not be touched and/or looked at if EV.LE.0)
!     .... NW     length of the work array W
!     .... W      work array of length NW
!
!     .... outputs
!     .... J      number of Lanczos steps actually taken
!     .... NEIG   number of Ritz values stabilized
!     .... RITZ   array to hold the Ritz values
!     .... BND    array to hold the error bounds
!     .... IERR   error flag
!
!     .... subroutines:      MACHAR,LANSO,RITVEC
!
!
!
!     .... MACHAR specific (EPS declared in COMMON/RDATA/)
!
!     %bgn%
!     .. Scalar Arguments ..
      IMPLICIT NONE
!
      TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
      TYPE(MTRAJ), INTENT(INOUT) :: YDMTRAJ
      REAL(KIND=JPRB) :: CONDM
      REAL(KIND=JPRB) :: ENDL
      REAL(KIND=JPRB) :: ENDR
      REAL(KIND=JPRB) :: KAPPA
      INTEGER(KIND=JPIM) :: EV
      INTEGER(KIND=JPIM) :: IERR
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: LANMAX
      INTEGER(KIND=JPIM) :: MAXPRS
      INTEGER(KIND=JPIM) :: MSGLVL
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: NEIG
      INTEGER(KIND=JPIM) :: NW
      LOGICAL :: LDOBSC
      INTEGER(KIND=JPIM) :: KPROC
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: BND(LANMAX)
      REAL(KIND=JPRB) :: RITZ(LANMAX)
      REAL(KIND=JPRB) :: W(NW)
!     .. Scalars in Common ..
      REAL(KIND=JPRB) :: ANORM, EPS, EPS1, EPS34, EPSN
      REAL(KIND=JPRB) :: RCEPS1, REPS, RNM, TOL
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: EPSNEG, XMAX, XMIN
      INTEGER(KIND=JPIM) :: I, IBETA, IEXP, IRND, IT
      INTEGER(KIND=JPIM) :: L2, L3, L4, L5, LSQ6
      INTEGER(KIND=JPIM) :: MACHEP, MAXEXP, MINEXP, MT, N1, NEGEP, NGRD
!     .. Local Arrays ..
      INTEGER(KIND=JPIM) :: NQ(4)
      CHARACTER(LEN=48) :: MSGRND(0:5)
      CHARACTER(LEN=64) :: MSGGRD(0:1)
!     .. Common blocks ..
      COMMON           /RDATA/RNM, ANORM, TOL, EPS, EPS1, RCEPS1, EPSN, &
     &                 REPS, EPS34
!     .. Data statements ..
      DATA             MSGRND/'chops', 'rounds (non-IEEE style)',       &
     &                 'rounds (IEEE style)',                           &
     &                 'chops with partial underflow',                  &
     &                 'rounds (non-IEEE style) with partial underflow',&
     &                 'rounds (IEEE style) with partial underflow'/
      DATA             MSGGRD/                                          &
     &   'rounds/truncates & only IT base-IBETA digits take part in PNS'&
     &                 ,                                                &
     &     'truncates & more than IT base-IBETA digits take part in PNS'&
     &                 /
!     .. Executable Statements ..
!     %end%
!
!     .... check input data
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('LANDR',0,ZHOOK_HANDLE)
      MT = 6*N + 1 + 4*LANMAX
      IF (EV.GT.0) MT = MT + LANMAX*LANMAX
      IERR = 0
      IF (N.LE.0) IERR = IERR + 1
      IF (LANMAX.LE.0) IERR = IERR + 2
      IF (ENDR.LE.ENDL) IERR = IERR + 4
      IF (MAXPRS.LE.0) IERR = IERR + 8
      IF (MAXPRS.GT.LANMAX) IERR = IERR + 16
      IF (LANMAX.GT.N) IERR = IERR + 32
      IF (MT.GT.NW) IERR = IERR + 64
      IF (IERR.GT.0)  THEN
        IF (LHOOK) CALL DR_HOOK('LANDR',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
!
!     .... compute machine precision
!
      CALL MACHAR(IBETA,IT,IRND,NGRD,MACHEP,NEGEP,IEXP,MINEXP,MAXEXP,   &
     &            EPS,EPSNEG,XMIN,XMAX)
!     %bgn%
      IF (MSGLVL.GE.1) THEN
         WRITE(6,99999) IBETA, IT, MSGRND(IRND), MSGGRD(NGRD),          &
     &     MACHEP, NEGEP, IEXP, MINEXP, MAXEXP
         WRITE(6,99998) EPS, EPSNEG, XMIN, XMAX
      END IF
!     %end%
      EPS1 = EPS*SQRT(REAL(N,KIND=JPRB))
      EPSN = EPS*REAL(N,KIND=JPRB)
      RCEPS1 = SQRT(MAX(ABS(CONDM),1.0E0_JPRB))*EPS1
      REPS = SQRT(EPS)
      EPS34 = REPS*SQRT(REPS)
!
!     .... set pointers and initialize
!
      NQ(1) = N + 1
      DO 20 I = 2, 4
         NQ(I) = NQ(I-1) + N
   20 CONTINUE
      N1 = 1 + 5*N
      L2 = N + N1
      L3 = LANMAX + L2
      L4 = 1 + LANMAX + L3
      L5 = LANMAX + L4
!     CALL LANSO(...,W,W(N1),W(L2),W(L3),W(L4),W(L5),NQ,IERR,MSGLVL)
      CALL LANSO(YDFIELDS,YDMTRAJ,N,LDOBSC,LANMAX,MAXPRS,ENDL,ENDR,J,   &
     &           NEIG,RITZ,BND,      W,W(N1),W(L2),W(L3),W(L4),W(L5),   &
     &           NQ,IERR,MSGLVL)
!
!     .... compute eigenvectors
!
      IF (EV.GT.0) THEN
         LSQ6 = LANMAX + L5
!
!        ....    rationalize KAPPA
!
         KAPPA = MAX(ABS(KAPPA),EPS34)
!
!        ....    W(NQ(4)) becomes working storage from this point on
!
!        CALL RITVEC(...,W(LSQ6),W(NQ(4)),W(N1),IERR,MSGLVL)

         CALL RITVEC(N,J,EV,KAPPA,RNM,RITZ,BND,W(L2),W(L3),W(LSQ6),     &
     &               W(NQ(4)),W(N1),IERR,MSGLVL,KPROC,LDOBSC)
      END IF
      IF (LHOOK) CALL DR_HOOK('LANDR',1,ZHOOK_HANDLE)
      RETURN
!
99999 FORMAT (/1X,'About the underlying floating-point arithmetic...',  &
     &       /1X,/4X,'IBETA = Radix for the FP representation      =',  &
     &       I3,/4X,'IT = Number of significant base-IBETA digits =',I3,&
     &       /4X,'FP add ',A,/4X,'FP multiply ',A,/4X,'MACHEP = min{k|',&
     &       '-(IT+3)<=k<0,1+IBETA**k.NE.1} =',I6,/4X,'NEGEPS = min{k|',&
     &       '-(IT+3)<=k<0,1-IBETA**k.NE.1} =',I6,/4X,'IEXP = width in',&
     &       ' bits of the exponent field   =',I3,/4X,'MINEXP = min{k|',&
     &       'IBETA**k > 0 and normalized}  =',I6,/4X,'MAXEXP = min{k|',&
     &       'IBETA**k overflows}           =',I6)
99998 FORMAT (4X,'EPS = min{x|x > 0 and 1+x.NE.1} =',1P,E27.19E3,/4X,   &
     &       'EPSNEG ~ min{x|x > 0& 1-x.NE.1} =',1P,E27.19E3,/4X,'XMIN',&
     &       ' = IBETA**MINEXP            =',1P,E27.19E3,/4X,'XMAX = (',&
     &       '1-EPSNEG)*IBETA*MAXEXP  =',1P,E27.19E3)
      ENDSUBROUTINE LANDR
