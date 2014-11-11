      SUBROUTINE DATX(N,DA,DX,INCX,DY,INCY)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!       dy := da*dx
!
!     .. Scalar Arguments ..
      REAL(KIND=JPRB) :: DA
      INTEGER(KIND=JPIM) :: INCX
      INTEGER(KIND=JPIM) :: INCY
      INTEGER(KIND=JPIM) :: N
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: DX(*)
      REAL(KIND=JPRB) :: DY(*)
!     .. Local Scalars ..
      INTEGER(KIND=JPIM) :: I, IX, IY, M, MP1
!     .. Executable Statements ..
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DATX',0,ZHOOK_HANDLE)
      IF (N.LE.0)  THEN
        IF (LHOOK) CALL DR_HOOK('DATX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      IF (DA.EQ.0.0E0)  THEN
        IF (LHOOK) CALL DR_HOOK('DATX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      IF (INCX.EQ.1 .AND. INCY.EQ.1) GO TO 40
!
!       unequal increments or equal increments .ne. one
!
      IX = 1
      IY = 1
      IF (INCX.LT.0) IX = (-N+1)*INCX + 1
      IF (INCY.LT.0) IY = (-N+1)*INCY + 1
      DO 20 I = 1, N
         DY(IY) = DA*DX(IX)
         IX = IX + INCX
         IY = IY + INCY
   20 CONTINUE
      IF (LHOOK) CALL DR_HOOK('DATX',1,ZHOOK_HANDLE)
      RETURN
!
!       code for both increments equal to 1
!
   40 M = MOD(N,4)
      IF (M.EQ.0) GO TO 80
      DO 60 I = 1, M
         DY(I) = DA*DX(I)
   60 CONTINUE
      IF (N.LT.4)  THEN
        IF (LHOOK) CALL DR_HOOK('DATX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
   80 MP1 = M + 1
      DO 100 I = MP1, N, 4
         DY(I) = DA*DX(I)
         DY(I+1) = DA*DX(I+1)
         DY(I+2) = DA*DX(I+2)
         DY(I+3) = DA*DX(I+3)
  100 CONTINUE
      IF (LHOOK) CALL DR_HOOK('DATX',1,ZHOOK_HANDLE)
      ENDSUBROUTINE DATX
