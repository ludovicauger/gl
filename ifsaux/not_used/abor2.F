      SUBROUTINE ABOR2(CDTEXT)

      IMPLICIT LOGICAL (L)

      CHARACTER(LEN=*) :: CDTEXT

      ILEN=LEN(CDTEXT)
      WRITE(*,'(TR1,A)') 'ABOR2 CALLED'
      IF(ILEN.LE.512) THEN
        WRITE(*,'(TR1,A)') CDTEXT
        WRITE(*,'(TR1,A,TR1,A)') 'ABORT!! ',CDTEXT
      ELSE
        WRITE(*,'(TR1,A,TR1,A)') 'ABORT!! ',
     &   'ABOR2 CALLED WITHOUT TEXT STRING'
      ENDIF

      CLOSE(6)
      CLOSE(20)
#ifdef VPP
      CALL ERRTRA
      STOP 2
#else
      CALL ABORT
#endif

      RETURN
      END SUBROUTINE ABOR2
