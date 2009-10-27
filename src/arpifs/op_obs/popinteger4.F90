     SUBROUTINE POPINTEGER4(kx)

      USE PARKIND1  ,ONLY : JPIM, JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      USE YOEADBUFFER

      IMPLICIT NONE
 
      INTEGER(KIND=JPIM), INTENT(OUT) :: kx
      INTEGER(KIND=JPIM) :: i_adi4ilbuf 
      LOGICAL :: ll_adi4inlbuf 

      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK('POPINTEGER4',0,ZHOOK_HANDLE)

      IF (i_adi4ilbuf /= -1) THEN
         i_adi4ilbuf = -1
         ll_adi4inlbuf = .FALSE.
      ENDIF
      IF (adi4ibuf <= 1) THEN
         CALL POPINTEGER4ARRAY(adi4buf, 512)
         adi4ibuf = 512
         kx = adi4buf(512)
      ELSE
         adi4ibuf = adi4ibuf-1
         kx = adi4buf(adi4ibuf)
      ENDIF

      IF (LHOOK) CALL DR_HOOK('POPINTEGER4',1,ZHOOK_HANDLE)
     END SUBROUTINE POPINTEGER4
