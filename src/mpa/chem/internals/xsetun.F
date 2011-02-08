!     ######spl
      SUBROUTINE XSETUN (LUN)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
C     #######################
C-----------------------------------------------------------------------
C This routine resets the logical unit number for messages.
C
C Subroutines called by XSETUN.. None
C Function routines called by XSETUN.. LUNSAV
C-----------------------------------------------------------------------
      INTEGER LUN, JUNK, LUNSAV
C
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('XSETUN',0,ZHOOK_HANDLE)
      IF (LUN .GT. 0) JUNK = LUNSAV (LUN,.TRUE.)
      IF (LHOOK) CALL DR_HOOK('XSETUN',1,ZHOOK_HANDLE)
      RETURN
C----------------------- End of Subroutine XSETUN ----------------------
      END
