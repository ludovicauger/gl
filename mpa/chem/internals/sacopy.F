!     ######spl
      SUBROUTINE SACOPY (NROW, NCOL, A, NROWA, B, NROWB)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
C     ##################################################
      REAL A, B
      INTEGER NROW, NCOL, NROWA, NROWB
      DIMENSION A(NROWA,NCOL), B(NROWB,NCOL)
C-----------------------------------------------------------------------
C Call sequence input -- NROW, NCOL, A, NROWA, NROWB
C Call sequence output -- B
C COMMON block variables accessed -- None
C
C Subroutines called by SACOPY.. CH_SCOPY
C Function routines called by SACOPY.. None
C-----------------------------------------------------------------------
C This routine copies one rectangular array, A, to another, B,
C where A and B may have different row dimensions, NROWA and NROWB.
C The data copied consists of NROW rows and NCOL columns.
C-----------------------------------------------------------------------
      INTEGER IC
C
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('SACOPY',0,ZHOOK_HANDLE)
      DO 20 IC = 1,NCOL
        CALL CH_SCOPY (NROW, A(1,IC), 1, B(1,IC), 1)
 20     CONTINUE
C
      IF (LHOOK) CALL DR_HOOK('SACOPY',1,ZHOOK_HANDLE)
      RETURN
      END SUBROUTINE SACOPY
