      SUBROUTINE BUUNP(KBPW,KSOURC,KDEST,KWPT,KBPT,KSIZE,KERR)
C
C**** *BUUNP*
C
C
C     PURPOSE.
C     --------
C          PURPOSE OF THIS ROUTINE IS TO UNPACK BIT STRING OF
C     KSIZE BITS, STARTED AT WORD KWPT OF ARRAY KSOURC AFTER
C     SKIPPING KBPT BITS. RESULT IS PUT INTO KDEST.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *BUUNP(KBPW,KSOURC,KDEST,KWPT,KBPT,KSIZE,KERR)*
C
C        INPUT :
C                 *KBPW*      - NUMBER OF BITS IN COMPUTER WORD
C                 *KSOURC*    - SOURCE (CONTINUOUS BIT STRING OF
C                               ARBITRARY LENGTH)
C                 *KWPT*      - WORD POINTER
C                 *KBPT*      - BIT POINTER
C                 *KSIZE*     - NUMBER OF BITS TO BE EXTRACTED
C        OUTPUT:
C                 *KDEST*     - DESTINATION
C                 *KERR*      - RETURN ERROR CODE
C
C     METHOD.
C     -------
C
C            NONE.
C
C
C     EXTERNALS.
C     ----------
C
C
C          GBYTE     - UNPACK BIT PATTERN
C
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       15/01/91.
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
C
      DIMENSION KSOURC(*)
C
C     ------------------------------------------------------------------
C*          1.   EXTRACT BIT PATTERN.
C                --------------------
      IF (LHOOK) CALL DR_HOOK('BUUNP',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUUNP',1,ZHOOK_HANDLE)
      IF(KERR.GT.0) RETURN
C
      IF(KSIZE.GT.KBPW) THEN
         KERR=13
         WRITE(KNTN,*)' BUUNP :'
         CALL BUERR(KERR)
         IF (LHOOK) CALL DR_HOOK('BUUNP',1,ZHOOK_HANDLE)
         RETURN
      END IF
C
      CALL GBYTE(KSOURC(KWPT),KDEST,KBPT,KSIZE)
C
      IF (LHOOK) CALL DR_HOOK('BUUNP',1,ZHOOK_HANDLE)
      RETURN
      END
