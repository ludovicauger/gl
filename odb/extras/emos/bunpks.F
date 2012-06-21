      SUBROUTINE BUNPKS(KBPW,KSOURC,KDEST,KWPT,KBPT,KSIZE,KSKIPB,K,KERR)
C
C**** *BUNPKS*
C
C
C     PURPOSE.
C     --------
C          PURPOSE OF THIS ROUTINE IS TO UNPACK BIT STRING OF
C     KSIZE BITS, STARTED AT WORD KWPT OF ARRAY KSOURC AFTER
C     SKIPPING KBPT BITS. RESULT IS PUT INTO KDEST. AT THE END
C     POINTERS KWPT AND KBPT ARE ADJUSTED.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *BUNPKS(KBPW,KSOURC,KDEST,KWPT,KBPT,KSIZE,KSKIPB,K,KERR)*
C
C        INPUT :
C            *KBPW*      - NUMBER OF BITS PER COMPUTER WORD
C            *KSOURC*    - SOURCE (CONTINUOUS BIT STRING OF
C                          ARBITRARY LENGTH)
C            *KWPT*      - WORD POINTER
C            *KBPT*      - BIT POINTER
C            *KSIZE*     - NUMBER OF BITS TO BE EXTRACTED
C            *KSKIPB*    - NUMBER OF BITS TO SKIP BETWEEN ELEMENTS
C            *K*         - ITERATION
C        OUTPUT:
C            *KDEST*     - DESTINATION
C            *KERR*      - RETURN ERROR CODE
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
C          GBYTES     - UNPACK BIT PATTERN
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
      DIMENSION KSOURC(*),KDEST(*)
C
C     ------------------------------------------------------------------
C*          1.   EXTRACT BIT PATTERN.
C                --------------------
      IF (LHOOK) CALL DR_HOOK('BUNPKS',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      IF(KERR.NE.0 .AND. LHOOK) CALL DR_HOOK('BUNPKS',1,ZHOOK_HANDLE)
      IF(KERR.NE.0) RETURN
C
      IF(KSIZE.GT.KBPW) THEN
         KERR=13
         CALL BUERR(KERR)
         IF (LHOOK) CALL DR_HOOK('BUNPKS',1,ZHOOK_HANDLE)
         RETURN
      END IF
C
      CALL GBYTES(KSOURC(KWPT),KDEST,KBPT,KSIZE,KSKIPB,K)
C
C     ------------------------------------------------------------------
C*          1.1  UPDATE WORD AND BIT POINTERS.
C                -----------------------------
 110  CONTINUE
C
      KBPT = KBPT + K*(KSIZE+KSKIPB)
C
      IF(KBPT.GE.KBPW) THEN
         IW  = KBPT/ KBPW
         KBPT= KBPT - IW * KBPW
         KWPT= KWPT +IW
      END IF
C
      IF (LHOOK) CALL DR_HOOK('BUNPKS',1,ZHOOK_HANDLE)
      RETURN
      END
