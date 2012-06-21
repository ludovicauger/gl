      SUBROUTINE RESETI(KA,KDIM,KVALUE)
C
C****   *RESETI* RESET ARRAY KA(KDIM) TO KVALUE
C
C        M.HAMRUD 30/01/85
C
C     *OLYMPUS* *RESETI* MODIFIED FOR *DOCTOR* SYSTEM
C
C**   INTERFACE.
C     ----------
C
C        *CALL* *RESETI(KA,KDIM,KVALUE)*
C           *KA* INTEGER ARRAY TO BE SET TO *KVALUE*
C           *KDIM* DIMENSION OF KA
C
      DIMENSION KA(KDIM)
C
C     ----------------------------------------------------------------
C
C*       1.    RESET KA.
C              ---------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      KA(J)=KVALUE
  110 CONTINUE
C
      RETURN
      END
