!     MATRIX ALGEBRA ROUTINES.

!     J.R.EYRE.  28/1/91.

!     Vectorized by M Hamrud (Aug 96)
!     Converted to F90 (but are therefore redundant) B.Harris (Jun 97)

!     DMPROD: MATRIX PRODUCT: F=A.B
      SUBROUTINE DMPROD(A,B,F,NI,NJ,NK)

      IMPLICIT NONE

      INTEGER, INTENT(IN)  :: NI, NJ, NK
      REAL,    INTENT(IN)  :: A(NI,NJ), B(NJ,NK)
      REAL,    INTENT(OUT) :: F(NI,NK)

      F = MATMUL(A,B)

      RETURN
      END

!     DMTRAN: MATRIX TRANSPOSE: D = A-TRANSPOSE
      SUBROUTINE DMTRAN(A,D,NI,NJ)

      IMPLICIT NONE

      INTEGER, INTENT(IN)  :: NI, NJ
      REAL,    INTENT(IN)  :: A(NI,NJ)
      REAL,    INTENT(OUT) :: D(NJ,NI)

      D = TRANSPOSE(A)

      RETURN
      END

!     DMADD: MATRIX ADDITION: A = A + X
      SUBROUTINE DMADD(A,X,NI,NJ)

      IMPLICIT NONE

      INTEGER, INTENT(IN)    :: NI, NJ
      REAL,    INTENT(IN)    :: X(NI,NJ)
      REAL,    INTENT(INOUT) :: A(NI,NJ)

      A = A + X

      RETURN
      END

!     DMSUB: MATRIX SUBTRACTION: A = A - X
      SUBROUTINE DMSUB(A,X,NI,NJ)

      IMPLICIT NONE

      INTEGER, INTENT(IN)    :: NI, NJ
      REAL,    INTENT(IN)    :: X(NI,NJ)
      REAL,    INTENT(INOUT) :: A(NI,NJ)

      A = A - X

      RETURN
      END

!     DMCOPY: MATRIX COPY: X = A
      SUBROUTINE DMCOPY(A,X,NI,NJ)

      IMPLICIT NONE

      INTEGER, INTENT(IN)  :: NI, NJ
      REAL,    INTENT(IN)  :: A(NI,NJ)
      REAL,    INTENT(OUT) :: X(NI,NJ)

      X = A

      RETURN
      END
