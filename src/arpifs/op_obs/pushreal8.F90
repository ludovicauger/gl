!======================= REAL*8 =========================
!      BLOCK DATA REALS8
!      REAL(KIND=JPRB) :: adr8buf(512), adr8lbuf(512)
!      INTEGER(KIND=JPIM) :: adr8ibuf,adr8ilbuf
!      LOGICAL :: adr8inlbuf
!      COMMON /adr8fbuf/adr8buf,adr8lbuf,
!     +       adr8ibuf,adr8ilbuf,adr8inlbuf
!      DATA adr8ibuf/1/
!      DATA adr8ilbuf/-1/
!      DATA adr8inlbuf/.FALSE./
!      END

     SUBROUTINE PUSHREAL8(PX)

      USE PARKIND1  ,ONLY : JPIM, JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      USE YOEADBUFFER

      IMPLICIT NONE

      REAL(KIND=JPRB), INTENT(IN) ::  PX

      INTEGER(KIND=JPIM) :: I_ADR8ILBUF
      LOGICAL :: LL_ADR8INLBUF

      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK('PUSHREAL8',0,ZHOOK_HANDLE)

      IF (I_ADR8ILBUF /= -1) THEN
         I_ADR8ILBUF = -1
         LL_ADR8INLBUF = .FALSE.
      ENDIF
      IF (ADR8IBUF >= 512) THEN
         ADR8BUF(512) = PX
         CALL PUSHREAL8ARRAY(ADR8BUF, 512)
         ADR8IBUF = 1
      ELSE
         ADR8BUF(ADR8IBUF) = PX
         ADR8IBUF = ADR8IBUF+1
      ENDIF

      IF (LHOOK) CALL DR_HOOK('PUSHREAL8',1,ZHOOK_HANDLE)
     END SUBROUTINE PUSHREAL8
