      SUBROUTINE PBCREX(KUNIT,KARRAY,KINLEN,KOUTLEN,KRET)
C
C---->
C**** PBCREX
C
C     PURPOSE
C     _______
C
C     Reads next CREX product from a file.
C
C     INTERFACE
C     _________
C
C     CALL PBCREX(KUNIT,KARRAY,KINLEN,KOUTLEN,KRET)
C
C
C     Input parameters
C     ________________
C
C     KUNIT   - unit number for the file returned from PBOPEN
C     KARRAY  - FORTRAN array big enough to hold the CREX product
C     KINLEN  - size in BYTES of the FORTRAN array
C
C
C     Output parameters
C     ________________
C
C     KOUTLEN - size in BYTES of the CREX product read	
C     KRET    - 0  if a CREX product has been successfully read
C              -1  if end-of-file is hit before a CREX product is read
C              -2  if file read error is generated
C              -3  if the size of KARRAY is not sufficient for the
C                  CREX product
C
C
C     Common block usage
C     __________________
C
C     None.
C
C
C     Method
C     ______
C
C     Calls CREXRD.
C
C
C     Externals
C     _________
C
C     CREXRD - Read next CREX product.
C
C
C     AUTHOR
C     ______
C
C     J.D.Chambers       ECMWF
C
C
C     MODIFICATIONS
C     _____________
C
C     None.
C
C******************************************************************************
C----<
C
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
C
C     Subroutine arguments
C
      INTEGER KARRAY(1)
      INTEGER KUNIT,KINLEN,KOUTLEN,KRET
C
C     Local arguments
C
      INTEGER NREAD, IRET
C
C Get the CREX product
C
      CALL CREXRD( KARRAY, KINLEN, NREAD, IRET, KUNIT )
C
C Escape if the user buffer is too small to hold even the early sections of
C the product or EOF encountered
C
      IF (LHOOK) CALL DR_HOOK('PBCREX',0,ZHOOK_HANDLE)
      IF( IRET.EQ.-4 ) THEN
        KOUTLEN = NREAD
        KRET    = -1
        IF (LHOOK) CALL DR_HOOK('PBCREX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
C
C Escape if no CREX product is found in the file
C
      IF( IRET.EQ.-1 ) THEN
        KOUTLEN = 0
        KRET    = -1
        IF (LHOOK) CALL DR_HOOK('PBCREX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
C
C Escape if file read error
C
      IF( (IRET.EQ.-2) .OR. (IRET.EQ.-5) ) THEN
        KOUTLEN = 0
        KRET    = -2
        IF (LHOOK) CALL DR_HOOK('PBCREX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
C
C Check if the array is big enough for the CREX product
C
      IF( IRET.EQ.-3 ) THEN
        KOUTLEN = NREAD
        KRET    = -3
        IF (LHOOK) CALL DR_HOOK('PBCREX',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
C
C Set success code if product retrieved
C
      IF( NREAD.GE.0 )  THEN
        KOUTLEN = NREAD
        KRET    = 0
      ENDIF
C
      IF (LHOOK) CALL DR_HOOK('PBCREX',1,ZHOOK_HANDLE)
      RETURN 
      END
