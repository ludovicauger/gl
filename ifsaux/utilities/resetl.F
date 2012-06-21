      SUBROUTINE RESETL(LPA,KDIM,LPVALUE)
C
C****   *RESETL* RESET ARRAY LPA(KDIM) TO LPVALUE
C
C        M.HAMRUD 30/01/85
C
C     *OLYMPUS* *RESETL* MODIFIED FOR *DOCTOR* SYSTEM
C
C**   INTERFACE.
C     ----------
C
C        *CALL* *RESETL(LPA,KDIM,LPVALUE)*
C           *LPA* LOGICAL ARRAY TO BE SET TO *LPVALUE*
C           *KDIM* DIMENSION OF LPA
C
      LOGICAL LPA,LPVALUE
      DIMENSION LPA(KDIM)
C
C     ----------------------------------------------------------------
C
C*       1.    RESET LPA.
C              ---------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      LPA(J)=LPVALUE
  110 CONTINUE
C
      RETURN
      END
