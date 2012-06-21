      SUBROUTINE RESETH(HPA,KDIM,HPVALUE)
C
C****   *RESETH* RESET ARRAY HPA(KDIM) TO HPVALUE
C
C        M.HAMRUD 30/01/85
C
C     *OLYMPUS* *RESETH* MODIFIED FOR *DOCTOR* SYSTEM
C
C**   INTERFACE.
C     ----------
C
C        *CALL* *RESETH(HPA,KDIM,HPVALUE)*
C           *HPA* HOLLORITH ARRAY TO BE SET TO *HPVALUE*
C           *KDIM* DIMENSION OF HPA
C
      DIMENSION HPA(KDIM)
C
C     ----------------------------------------------------------------
C
C*       1.    RESET HPA.
C              ---------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      HPA(J)=HPVALUE
  110 CONTINUE
C
      RETURN
      END
