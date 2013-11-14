      SUBROUTINE MACHAR(IBETA,IT,IRND,NGRD,MACHEP,NEGEP,IEXP,MINEXP,    &
     &                  MAXEXP,EPS,EPSNEG,XMIN,XMAX)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!-----------------------------------------------------------------------
!     This Fortran 77 subroutine is intended to determine the parameters
!     of the floating-point arithmetic system specified below.  The
!     determination of the first three uses an extension of an algorithm
!    due to M. Malcolm, CACM 15 (1972), pp. 949-951, incorporating some,
!     but not all, of the improvements suggested by M. Gentleman and S.
!     Marovich, CACM 17 (1974), pp. 276-277.  An earlier version of this
!     program was published in the book Software Manual for the
!     Elementary Functions by W. J. Cody and W. Waite, Prentice-Hall,
!     Englewood Cliffs, NJ, 1980.  The present version is documented in
!     W. J. Cody, "MACHAR: A subroutine to dynamically determine machine
!     parameters," TOMS 14, December, 1988.
!
!     Parameter values reported are as follows:
!
!       IBETA   - the radix for the floating-point representation
!       IT      - the number of base IBETA digits in the floating-point
!                 significand
!       IRND    - 0 if floating-point addition chops
!                 1 if floating-point addition rounds, but not in the
!                   IEEE style
!                 2 if floating-point addition rounds in the IEEE style
!                 3 if floating-point addition chops, and there is
!                   partial underflow
!                 4 if floating-point addition rounds, but not in the
!                   IEEE style, and there is partial underflow
!                 5 if floating-point addition rounds in the IEEE style,
!                   and there is partial underflow
!       NGRD    - the number of guard digits for multiplication with
!                 truncating arithmetic.  It is
!                 0 if floating-point arithmetic rounds, or if it
!                   truncates and only  IT  base  IBETA digits
!                   participate in the post-normalization shift of the
!                   floating-point significand in multiplication;
!                 1 if floating-point arithmetic truncates and more
!                   than  IT  base  IBETA  digits participate in the
!                   post-normalization shift of the floating-point
!                   significand in multiplication.
!       MACHEP  - the largest negative integer such that
!                 1.0+FLOAT(IBETA)**MACHEP .NE. 1.0, except that
!                 MACHEP is bounded below by  -(IT+3)
!       NEGEPS  - the largest negative integer such that
!                 1.0-FLOAT(IBETA)**NEGEPS .NE. 1.0, except that
!                 NEGEPS is bounded below by  -(IT+3)
!       IEXP    - the number of bits (decimal places if IBETA = 10)
!                 reserved for the representation of the exponent
!                 (including the bias or sign) of a floating-point
!                 number
!       MINEXP  - the largest in magnitude negative integer such that
!                 FLOAT(IBETA)**MINEXP is positive and normalized
!       MAXEXP  - the smallest positive power of  BETA  that overflows
!       EPS     - the smallest positive floating-point number such
!                 that  1.0+EPS .NE. 1.0. In particular, if either
!                 IBETA = 2  or  IRND = 0, EPS = FLOAT(IBETA)**MACHEP.
!                 Otherwise,  EPS = (FLOAT(IBETA)**MACHEP)/2
!       EPSNEG  - A small positive floating-point number such that
!                 1.0-EPSNEG .NE. 1.0. In particular, if IBETA = 2
!                 or  IRND = 0, EPSNEG = FLOAT(IBETA)**NEGEPS.
!                 Otherwise,  EPSNEG = (IBETA**NEGEPS)/2.  Because
!                 NEGEPS is bounded below by -(IT+3), EPSNEG may not
!                 be the smallest number that can alter 1.0 by
!                 subtraction.
!       XMIN    - the smallest non-vanishing normalized floating-point
!                 power of the radix, i.e.,  XMIN = FLOAT(IBETA)**MINEXP
!       XMAX    - the largest finite floating-point number.  In
!                 particular  XMAX = (1.0-EPSNEG)*FLOAT(IBETA)**MAXEXP
!                 Note - on some machines  XMAX  will be only the
!                 second, or perhaps third, largest number, being
!                 too small by 1 or 2 units in the last digit of
!                 the significand.
!
!     Latest revision - December 4, 1987
!
!     Author - W. J. Cody
!              Argonne National Laboratory
!
      IMPLICIT NONE
!-----------------------------------------------------------------------
!     .. Scalar Arguments ..
      REAL(KIND=JPRB) :: EPS
      REAL(KIND=JPRB) :: EPSNEG
      REAL(KIND=JPRB) :: XMAX
      REAL(KIND=JPRB) :: XMIN
      INTEGER(KIND=JPIM) :: IBETA
      INTEGER(KIND=JPIM) :: IEXP
      INTEGER(KIND=JPIM) :: IRND
      INTEGER(KIND=JPIM) :: IT
      INTEGER(KIND=JPIM) :: MACHEP
      INTEGER(KIND=JPIM) :: MAXEXP
      INTEGER(KIND=JPIM) :: MINEXP
      INTEGER(KIND=JPIM) :: NEGEP
      INTEGER(KIND=JPIM) :: NGRD
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: A, B, BETA, BETAH, BETAIN, ONE, T, TEMP, TEMP1,   &
     &                  TEMPA, TWO, Y, Z, ZERO
      INTEGER(KIND=JPIM) :: I, ITEMP, IZ, J, K, MX, NXRES
!     .. Statement Functions ..
      REAL(KIND=JPRB) :: CONV
!     .. Statement Function definitions ..
!-----------------------------------------------------------------------
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      CONV(I) = REAL(I,KIND=JPRB)
      IF (LHOOK) CALL DR_HOOK('MACHAR',0,ZHOOK_HANDLE)
!     .. Executable Statements ..
      ONE = CONV(1)
      TWO = ONE + ONE
      ZERO = ONE - ONE
!-----------------------------------------------------------------------
!     Determine IBETA, BETA ala Malcolm.
!-----------------------------------------------------------------------
      A = ONE
   20 A = A + A
      TEMP = A + ONE
      TEMP1 = TEMP - A
      IF (TEMP1-ONE.EQ.ZERO) GO TO 20
      B = ONE
   40 B = B + B
      TEMP = A + B
      ITEMP = INT(TEMP-A)
      IF (ITEMP.EQ.0) GO TO 40
      IBETA = ITEMP
      BETA = CONV(IBETA)
!-----------------------------------------------------------------------
!     Determine IT, IRND.
!-----------------------------------------------------------------------
      IT = 0
      B = ONE
   60 IT = IT + 1
      B = B*BETA
      TEMP = B + ONE
      TEMP1 = TEMP - B
      IF (TEMP1-ONE.EQ.ZERO) GO TO 60
      IRND = 0
      BETAH = BETA/TWO
      TEMP = A + BETAH
      IF (TEMP-A.NE.ZERO) IRND = 1
      TEMPA = A + BETA
      TEMP = TEMPA + BETAH
      IF ((IRND.EQ.0) .AND. (TEMP-TEMPA.NE.ZERO)) IRND = 2
!-----------------------------------------------------------------------
!     Determine NEGEP, EPSNEG.
!-----------------------------------------------------------------------
      NEGEP = IT + 3
      BETAIN = ONE/BETA
      A = ONE
      DO 80 I = 1, NEGEP
         A = A*BETAIN
   80 CONTINUE
      B = A
  100 TEMP = ONE - A
      IF (TEMP-ONE.NE.ZERO) GO TO 120
      A = A*BETA
      NEGEP = NEGEP - 1
      GO TO 100
  120 NEGEP = -NEGEP
      EPSNEG = A
!-----------------------------------------------------------------------
!     Determine MACHEP, EPS.
!-----------------------------------------------------------------------
      MACHEP = -IT - 3
      A = B
  140 TEMP = ONE + A
      IF (TEMP-ONE.NE.ZERO) GO TO 160
      A = A*BETA
      MACHEP = MACHEP + 1
      GO TO 140
  160 EPS = A
!-----------------------------------------------------------------------
!     Determine NGRD.
!-----------------------------------------------------------------------
      NGRD = 0
      TEMP = ONE + EPS
      IF ((IRND.EQ.0) .AND. (TEMP*ONE-ONE.NE.ZERO)) NGRD = 1
!-----------------------------------------------------------------------
!     Determine IEXP, MINEXP, XMIN.
!
!     Loop to determine largest I and K = 2**I such that
!         (1/BETA) ** (2**(I))
!     does not underflow.
!     Exit from loop is signaled by an underflow.
!-----------------------------------------------------------------------
      I = 0
      K = 1
      Z = BETAIN
      T = ONE + EPS
      NXRES = 0
  180 Y = Z
      Z = Y*Y
!-----------------------------------------------------------------------
!     Check for underflow here.
!-----------------------------------------------------------------------
      A = Z*ONE
      TEMP = Z*T
      IF ((A+A.EQ.ZERO) .OR. (ABS(Z).GE.Y)) GO TO 200
      TEMP1 = TEMP*BETAIN
      IF (TEMP1*BETA.EQ.Z) GO TO 200
      I = I + 1
      K = K + K
      GO TO 180
  200 IF (IBETA.EQ.10) GO TO 220
      IEXP = I + 1
      MX = K + K
      GO TO 280
!-----------------------------------------------------------------------
!     This segment is for decimal machines only.
!-----------------------------------------------------------------------
  220 IEXP = 2
      IZ = IBETA
  240 IF (K.LT.IZ) GO TO 260
      IZ = IZ*IBETA
      IEXP = IEXP + 1
      GO TO 240
  260 MX = IZ + IZ - 1
!-----------------------------------------------------------------------
!     Loop to determine MINEXP, XMIN.
!     Exit from loop is signaled by an underflow.
!-----------------------------------------------------------------------
  280 XMIN = Y
      Y = Y*BETAIN
!-----------------------------------------------------------------------
!     Check for underflow here.
!-----------------------------------------------------------------------
      A = Y*ONE
      TEMP = Y*T
      IF (((A+A).EQ.ZERO) .OR. (ABS(Y).GE.XMIN)) GO TO 300
      K = K + 1
      TEMP1 = TEMP*BETAIN
      IF ((TEMP1*BETA.NE.Y) .OR. (TEMP.EQ.Y)) THEN
         GO TO 280
      ELSE
         NXRES = 3
         XMIN = Y
      END IF
  300 MINEXP = -K
!-----------------------------------------------------------------------
!     Determine MAXEXP, XMAX.
!-----------------------------------------------------------------------
      IF ((MX.GT.K+K-3) .OR. (IBETA.EQ.10)) GO TO 320
      MX = MX + MX
      IEXP = IEXP + 1
  320 MAXEXP = MX + MINEXP
!     -----------------------------------------------------------------
!     Adjust IRND to reflect partial underflow.
!     -----------------------------------------------------------------
      IRND = IRND + NXRES
!     -----------------------------------------------------------------
!     Adjust for IEEE-style machines.
!     -----------------------------------------------------------------
      IF (IRND.GE.2) MAXEXP = MAXEXP - 2
!     -----------------------------------------------------------------
!     Adjust for machines with implicit leading bit in binary
!     significand, and machines with radix point at extreme
!     right of significand.
!     -----------------------------------------------------------------
      I = MAXEXP + MINEXP
      IF ((IBETA.EQ.2) .AND. (I.EQ.0)) MAXEXP = MAXEXP - 1
      IF (I.GT.20) MAXEXP = MAXEXP - 1
      IF (A.NE.Y) MAXEXP = MAXEXP - 2
      XMAX = ONE - EPSNEG
      IF (XMAX*ONE.NE.XMAX) XMAX = ONE - BETA*EPSNEG
      XMAX = XMAX/(BETA*BETA*BETA*XMIN)
      I = MAXEXP + MINEXP + 3
      IF (I.LE.0) GO TO 360
      DO 340 J = 1, I
         IF (IBETA.EQ.2) XMAX = XMAX + XMAX
         IF (IBETA.NE.2) XMAX = XMAX*BETA
  340 CONTINUE
  360 CONTINUE
      IF (LHOOK) CALL DR_HOOK('MACHAR',1,ZHOOK_HANDLE)
      RETURN
!     ---------- LAST CARD OF MACHAR ----------
      ENDSUBROUTINE MACHAR
