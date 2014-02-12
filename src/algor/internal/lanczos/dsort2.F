      SUBROUTINE DSORT2(N,ARRAY1,ARRAY2)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!     .... Sort array1 and array2 into increasing order for array1
!
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: N
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: ARRAY1(0:N-1)
      REAL(KIND=JPRB) :: ARRAY2(0:N-1)
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: TEMP
      INTEGER(KIND=JPIM) :: I, IGAP, J
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('DSORT2',0,ZHOOK_HANDLE)
      IGAP = N/2
   20 IF (IGAP.GT.0) THEN
         DO 60 I = IGAP, N - 1
            J = I - IGAP
   40       IF (J.GE.0 .AND. ARRAY1(J).GT.ARRAY1(J+IGAP)) THEN
               TEMP = ARRAY1(J)
               ARRAY1(J) = ARRAY1(J+IGAP)
               ARRAY1(J+IGAP) = TEMP
               TEMP = ARRAY2(J)
               ARRAY2(J) = ARRAY2(J+IGAP)
               ARRAY2(J+IGAP) = TEMP
            ELSE
               GO TO 60
            END IF
            J = J - IGAP
            GO TO 40
   60    CONTINUE
      ELSE
         IF (LHOOK) CALL DR_HOOK('DSORT2',1,ZHOOK_HANDLE)
         RETURN
      END IF
      IGAP = IGAP/2
      GO TO 20
      IF (LHOOK) CALL DR_HOOK('DSORT2',1,ZHOOK_HANDLE)
      ENDSUBROUTINE DSORT2
