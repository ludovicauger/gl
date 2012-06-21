      SUBROUTINE DMINV(A,N,D,L,M,WK)

! ROUTINE          DMINV   SUBROUTINE  *****  [EYRE.RETCOF]

! PURPOSE          TO INVERT A REAL MATRIX

! VERSION          3.00,150385,J.R.EYRE
!                  Converted to F90 by Brett Harris (Jun 97)

! DESCRIPTION      ROUTINE TO INVERT A REAL MATRIX.
!                  METHOD: THE STANDARD GAUSS-JORDAN METHOD IS USED.
!                  THE DETERMINANT IS ALSO CALCULATED. A DETERMINANT
!                  OF ZERO INDICATES THAT THE MATRIX IS SINGULAR.

! ARGUMENTS        A      INPUT MATRIX, DESTROYED IN COMPUTATION AND
!                         REPLACED BY RESULTANT INVERSE.
!                  N      ORDER OF MATRIX A
!                  D      RESULTANT DETERMINANT
!                  L      WORK VECTOR OF LENGTH N
!                  M      WORK VECTOR OF LENGTH N

!     ..................................................................

      IMPLICIT NONE

      INTEGER, INTENT(IN)    :: N
      REAL,    INTENT(INOUT) :: A(N,N)
      INTEGER, INTENT(INOUT) :: L(N), M(N)
      REAL,    INTENT(INOUT) :: WK(N)
      REAL,    INTENT(OUT)   :: D

!     ...............................................................

!     If a double precision version of this routine is desired, the
!     KIND of the arguments should be set to 8, or the
!     routine compiled using -r8 option.

!     ...............................................................

      REAL :: biga, hold

      INTEGER :: I, J, K 
      INTEGER :: LOC(2)

      D = 1.0

      DO K=1, N

!       Search for largest element in submatrix A(K:N,K:N)
!       coordinates saved in [L(K),M(K)]

        LOC = MAXLOC(A(K:N,K:N)) + (K-1)
        BIGA = A(LOC(1),LOC(2))
        L(K) = LOC(1)
        M(K) = LOC(2)

!       Interchange rows

        J = L(K)
        IF (J > K) THEN     ! largest element in row > K
          WK(:) = A(K,:)    ! swap A(K,:) = A(J,:)
          A(K,:) = A(J,:)   !      A(J,:) = -A(K,:)
          A(J,:) = -WK(:)
        ENDIF    

!       Interchange columns

        I = M(K)
        IF (I > K) THEN     ! largest element in column > K
          WK(:) = A(:,K)    ! swap A(:,K) = A(:,I)
          A(:,K) = A(:,I)   !      A(:,I) = -A(:,K)
          A(:,I) = -WK(:)
        ENDIF

!       Divide column by minus pivot (value of pivot element is
!       contained in BIGA)

        IF (BIGA == 0.0) THEN
          D = 0.0
          RETURN
        ENDIF

        DO I=1, N
          IF (I /= K) A(I,K) = -A(I,K)/BIGA 
        ENDDO

!       Reduce matrix

        DO I=1, N
          HOLD = A(I,K)
          DO J=1, N
            IF ((I /= K) .AND. (J /= K)) THEN
              A(I,J) = HOLD*A(K,J) + A(I,J)
            ENDIF
          ENDDO
        ENDDO

!       Divide row by pivot

        DO J=1, N
          IF (J /= K) A(K,J) = A(K,J)/BIGA
        ENDDO

!       Product of pivots

        D = D*BIGA

!       Replace pivot by reciprocal

        A(K,K) = 1.0/BIGA

      ENDDO

!     Final row and column interchange

      DO K=N-1, 1, -1

        I = L(K)
        IF (I > K) THEN
          WK(:) = A(:,K)          ! swap A(:,K) = -A(:,I)
          A(:,K) = -A(:,I)        !      A(:,I) = A(:,K)
          A(:,I) = WK(:)
        ENDIF

        J = M(K)
        IF (J > K) THEN
          WK(:) = A(K,:)          ! swap A(J,:) = A(K,:)
          A(K,:) = -A(J,:)        !      A(K,:) = -A(J,:)
          A(J,:) = WK(:)
        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE DMINV
