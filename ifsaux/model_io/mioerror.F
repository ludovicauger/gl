      SUBROUTINE MIOERROR(KSTATUS)
C
C**** *MIOERROR   -  CHECKS ERROR STATUS FROM QIO
C
C        *DAVID *DENT        *ECMWF*       21/5/93
C
C     PURPOSE.
C     --------
C            THIS ROUTINE IS USED TO INTERFACE TO THE MODEL IO PACKAGE.
C     IT WILL CHECK THE RETURN STATUS FROM A QIO CALL AND ABORT
C     WITH A MESSAGE.
C
C**   INTERFACE.
C     ----------
C
C         *CALL MIOERROR(KSTATUS)*
C
C           *KSTATUS*   -  RETURN STATUS FROM AQWAIT
C
C     METHOD.
C     -------
C
C     N.B.  Some error codes are harmless and are allowed:
C           1202  asking for more data than exists on file
C
C
C     EXTERNALS.
C     ----------
C
C     REFERENCE.
C     ----------
C      SEE THE AQIO MANUAL FOR DETAILS OF THE CODES
C
C     MODIFICATIONS.
C     --------------
C
C-----------------------------------------------------------------------
C
C
      IF(KSTATUS.LT.0.AND.KSTATUS.NE.-1202) THEN
         PRINT *,' MIOERROR: STATUS ',KSTATUS
         IF(KSTATUS.EQ.-5034) PRINT *,' SDS overflow is not permitted'
         CALL ABORT('ABORT CALLED BY MIOERROR')
      ENDIF
C
      RETURN
      END
