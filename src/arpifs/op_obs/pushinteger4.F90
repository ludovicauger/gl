!======================= INTEGER*4 =========================:
!      BLOCK DATA INTEGERS4
!     INTEGER(KIND=JPIM) :: adi4buf(512), adi4lbuf(512)
!     INTEGER(KIND=JPIM) :: adi4ibuf,adi4ilbuf
!     LOGICAL :: adi4inlbuf
!      COMMON /adi4fbuf/adi4buf,adi4lbuf,
!    +       adi4ibuf,adi4ilbuf,adi4inlbuf
!     DATA adi4ibuf/1/
!     DATA adi4ilbuf/-1/
!     DATA adi4inlbuf/.FALSE./
!     END

     SUBROUTINE PUSHINTEGER4(KM)

      USE PARKIND1  ,ONLY : JPIM, JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      USE YOEADBUFFER

      IMPLICIT NONE

      INTEGER(KIND=JPIM), INTENT(IN) :: KM

      INTEGER(KIND=JPIM) :: I_ADI4ILBUF
      LOGICAL :: LL_ADI4INLBUF

      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK('PUSHINTEGER4',0,ZHOOK_HANDLE)

!     IF (I_ADI4ILBUF /= -1) THEN
         I_ADI4ILBUF = -1
         LL_ADI4INLBUF = .FALSE.
!     ENDIF
      IF (ADI4IBUF >= 512) THEN
         ADI4BUF(512) = KM
         CALL PUSHINTEGER4ARRAY(ADI4BUF, 512)
         ADI4IBUF = 1
      ELSE
         ADI4BUF(ADI4IBUF) = KM
         ADI4IBUF = ADI4IBUF+1
      ENDIF

      IF (LHOOK) CALL DR_HOOK('PUSHINTEGER4',1,ZHOOK_HANDLE)
     END SUBROUTINE PUSHINTEGER4
