      SUBROUTINE SGECO(PA,LDA,N,KIPVT,RCOND,PZ)
      INTEGER LDA,N,KIPVT(N)
      REAL             PA(LDA,N),PZ(N)
      REAL             RCOND
c
c     dgeco factors a double precision matrix by gaussian elimination
c     and estimates the condition of the matrix.
c
c     if  rcond  is not needed, dgefa is slightly faster.
c     to solve  a*x = b , follow dgeco by dgesl.
c     to compute  inverse(a)*c , follow dgeco by dgesl.
c     to compute  determinant(a) , follow dgeco by dgedi.
c     to compute  inverse(a) , follow dgeco by dgedi.
c
c     on entry
c
c        Pa       double precision(lda, n)
c                the matrix to be factored.
c
c        lda     integer
c                the leading dimension of the array  Pa .
c
c        n       integer
c                the order of the matrix  Pa .
c
c     on return
c
c        Pa       an upper triangular matrix and the multipliers
c                which were used to obtain it.
c                the factorization can be written  Pa = l*u  where
c                l  is a product of permutation and unit lower
c                triangular matrices and  u  is upper triangular.
c
c        Kipvt    integer(n)
c                an integer vector of pivot indices.
c
c        rcond   double precision
c                an estimate of the reciprocal condition of  Pa .
c                for the system  Pa*x = b , relative perturbations
c                in  Pa  and  b  of size  epsilon  may cause
c                relative perturbations in  x  of size  epsilon/rcond .
c                if  rcond  is so small that the logical expression
c                           1.0 + rcond .eq. 1.0
c                is true, then  a  may be singular to working
c                precision.  in particular,  rcond  is zero  if
c                exact singularity is detected or the estimate
c                underflows.
c
c        Pz       double precision(n)
c                a work vector whose contents are usually unimportant.
c                if  Pa  is close to a singular matrix, then  Pz  is
c                an approximate null vector in the sense that
c                norm(a*Pz) = rcond*norm(a)*norm(Pz) .
c
c     linpack. this version dated 08/14/78 .
c     cleve moler, university of new mexico, argonne national lab.
c
c     subroutines and functions
c
c     linpack dgefa
c     blas daxpy,ddot,dscal,sasum
c     fortran dabs,dmax1,dsign
c
c     internal variables
c
      REAL             DDOT,EK,T,WK,WKM
      REAL             ANORM,S,SASUM,SM,YNORM
      INTEGER INFO,J,K,KB,KP1,L
c
c
c     compute 1-norm of Pa
c
      ANORM = 0.0E0
      DO 10 J = 1, N
         ANORM = MAX(ANORM,SASUM(N,PA(1,J),1))
   10 CONTINUE
c
c     factor
c
      CALL SGEFA(PA,LDA,N,KIPVT,INFO)
c
c     rcond = 1/(norm(Pa)*(estimate of norm(inverse(Pa)))) .
c     estimate = norm(Pz)/norm(y) where  Pa*Pz = y  and  trans(Pa)*y = e .
c     trans(Pa)  is the transpose of Pa .  the components of  e  are
c     chosen to cause maximum local growth in the elements of w  where
c     trans(u)*w = e .  the vectors are frequently rescaled to avoid
c     overflow.
c
c     solve trans(u)*w = e
c
      EK = 1.0E0
      DO 20 J = 1, N
         PZ(J) = 0.0E0
   20 CONTINUE
      DO 100 K = 1, N
         IF (PZ(K) .NE. 0.0E0) EK = SIGN(EK,-PZ(K))
         IF (ABS(EK-PZ(K)) .LE. ABS(PA(K,K))) GO TO 30
            S = ABS(PA(K,K))/ABS(EK-PZ(K))
            CALL SSCAL(N,S,PZ,1)
            EK = S*EK
   30    CONTINUE
         WK = EK - PZ(K)
         WKM = -EK - PZ(K)
         S = ABS(WK)
         SM = ABS(WKM)
         IF (PA(K,K) .EQ. 0.0E0) GO TO 40
            WK = WK/PA(K,K)
            WKM = WKM/PA(K,K)
         GO TO 50
   40    CONTINUE
            WK = 1.0E0
            WKM = 1.0E0
   50    CONTINUE
         KP1 = K + 1
         IF (KP1 .GT. N) GO TO 90
            DO 60 J = KP1, N
               SM = SM + ABS(PZ(J)+WKM*PA(K,J))
               PZ(J) = PZ(J) + WK*PA(K,J)
               S = S + ABS(PZ(J))
   60       CONTINUE
            IF (S .GE. SM) GO TO 80
               T = WKM - WK
               WK = WKM
               DO 70 J = KP1, N
                  PZ(J) = PZ(J) + T*PA(K,J)
   70          CONTINUE
   80       CONTINUE
   90    CONTINUE
         PZ(K) = WK
  100 CONTINUE
      S = 1.0E0/SASUM(N,PZ,1)
      CALL SSCAL(N,S,PZ,1)
c
c     solve trans(l)*y = w
c
      DO 120 KB = 1, N
         K = N + 1 - KB
         IF (K .LT. N) PZ(K) = PZ(K) + DDOT(N-K,PA(K+1,K),1,PZ(K+1),1)
         IF (ABS(PZ(K)) .LE. 1.0E0) GO TO 110
            S = 1.0E0/ABS(PZ(K))
            CALL SSCAL(N,S,PZ,1)
  110    CONTINUE
         L = KIPVT(K)
         T = PZ(L)
         PZ(L) = PZ(K)
         PZ(K) = T
  120 CONTINUE
      S = 1.0E0/SASUM(N,PZ,1)
      CALL SSCAL(N,S,PZ,1)
c
      YNORM = 1.0E0
c
c     solve l*v = y
c
      DO 140 K = 1, N
         L = KIPVT(K)
         T = PZ(L)
         PZ(L) = PZ(K)
         PZ(K) = T
         IF (K .LT. N) CALL SAXPY(N-K,T,PA(K+1,K),1,PZ(K+1),1)
         IF (ABS(PZ(K)) .LE. 1.0E0) GO TO 130
            S = 1.0E0/ABS(PZ(K))
            CALL SSCAL(N,S,PZ,1)
            YNORM = S*YNORM
  130    CONTINUE
  140 CONTINUE
      S = 1.0E0/SASUM(N,PZ,1)
      CALL SSCAL(N,S,PZ,1)
      YNORM = S*YNORM
c
c     solve  u*Pz = v
c
      DO 160 KB = 1, N
         K = N + 1 - KB
         IF (ABS(PZ(K)) .LE. ABS(PA(K,K))) GO TO 150
            S = ABS(PA(K,K))/ABS(PZ(K))
            CALL SSCAL(N,S,PZ,1)
            YNORM = S*YNORM
  150    CONTINUE
         IF (PA(K,K) .NE. 0.0E0) PZ(K) = PZ(K)/PA(K,K)
         IF (PA(K,K) .EQ. 0.0E0) PZ(K) = 1.0E0
         T = -PZ(K)
         CALL SAXPY(K-1,T,PA(1,K),1,PZ(1),1)
  160 CONTINUE
c     make znorm = 1.0
      S = 1.0E0/SASUM(N,PZ,1)
      CALL SSCAL(N,S,PZ,1)
      YNORM = S*YNORM
c
      IF (ANORM .NE. 0.0E0) RCOND = YNORM/ANORM
      IF (ANORM .EQ. 0.0E0) RCOND = 0.0E0
      RETURN
      END
