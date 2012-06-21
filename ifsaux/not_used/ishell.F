      INTEGER FUNCTION ISHELL(TEXT)
      IMPLICIT LOGICAL (L)
      CHARACTER*(*) TEXT
C
C  ISHELL - CRAY routine
C  ISHELL - Executes a UNICOS shell command
C
C  INTRODUCE A PROPER ISHELL ROUTINE HERE
C
#if defined ( RS6K ) || defined ( DEC )
      CALL SYSTEM(TEXT)
      ISHELL=0
#else
      CALL SYSTEM(TEXT)
      ISHELL=0
#endif
C
      END
