      SUBROUTINE SIGNI(KA,KDIM)
C
C**** *SIGNI* - SCALE REAL ARRAY BY CONSTANT
C
C        M.HAMRUD     30/01/85.
C
C     *OLYMPUS* *SIGNI* MODIFIED FOR *DOCTOR*
C
C**   INTERFACE.
C     ----------
C
C           *CALL* *SIGNI(KA,KDIM)*
C              *KA* - ARRAY THAT WILL CHANGE SIGN
C              *KDIM* - DIMENSION OF KA
C
      DIMENSION KA(KDIM)
C
C     -------------------------------------------------------------------
C
C*       1.    CHANGE SIGN OF ARRAY.
C              ---------------------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      KA(J)=-KA(J)
  110 CONTINUE
C
      RETURN
      END
