      FUNCTION RANDOM(IY)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!     random is a uniform random number generator based  on  theory  and
!    suggestions  given  in  d.e.knuth (1969),  vol  2.  the integer  iy
!  should be initialized to an arbitrary integer prior to the first call
!   to random.the calling program should  not  alter  the  value  of  iy
!   between subsequent calls to random.values of random will be returned
!     in the interval (0,1).
!
      IMPLICIT NONE
!
      REAL(KIND=JPRB) :: RANDOM
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: IY
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: HALFM, S
      INTEGER(KIND=JPIM) :: IA, IC, ITWO, M, M2, MIC
!     .. Data statements ..
      DATA                             M2, ITWO/0, 2/
!     .. Executable Statements ..
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('RANDOM',0,ZHOOK_HANDLE)
      IF (M2.EQ.0) THEN
!
!        if first entry, compute machine integer word length
!
         M = 1
   20    M2 = M
         M = ITWO*M2
         IF (M.GT.M2) GO TO 20
         HALFM = M2
!
!        compute multiplier and increment for linear congruential method
!
         IA = 8*INT(HALFM*ATAN(1.0_JPRB)/8.0_JPRB) + 5
         IC = 2*INT(HALFM*(0.5_JPRB-SQRT(3.0_JPRB)/6.0_JPRB)) + 1
         MIC = (M2-IC) + M2
!
!        s is the scale factor for converting to floating point
!
         S = 0.5_JPRB/HALFM
      END IF
!
!        compute next random number
!
      IY = IY*IA
!
!     the following statement is for computers which do not allow
!     integer overflow on addition
!
      IF (IY.GT.MIC) IY = (IY-M2) - M2
!
      IY = IY + IC
!
!     the following statement is for computers where the
!     word length for addition is greater than for multiplication
!
      IF (IY/2.GT.M2) IY = (IY-M2) - M2
!
!     the following statement is for computers where integer
!     overflow affects the sign bit
!
      IF (IY.LT.0) IY = (IY+M2) + M2
      RANDOM = REAL(IY,KIND=JPRB)*S
      IF (LHOOK) CALL DR_HOOK('RANDOM',1,ZHOOK_HANDLE)
      ENDFUNCTION RANDOM
