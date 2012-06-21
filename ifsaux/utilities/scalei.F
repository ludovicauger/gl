      SUBROUTINE SCALEI(KA,KDIM,KC)
C
C**** *SCALEI* - SCALE INTEGER ARRAY BY CONSTANT
C
C        M.HAMRUD     30/01/85.
C
C     *OLYMPUS* *SCALEI* MODIFIED FOR *DOCTOR*
C
C**   INTERFACE.
C     ----------
C
C           *CALL* *SCALEI(KA,KDIM,KC)*
C              *KA* - ARRAY TO BE SCALED BY *KC*
C              *KDIM* - DIMENSION OF KA
C              *KC* - CONSTANT FOR SCALING
C
      DIMENSION KA(KDIM)
C
C     -------------------------------------------------------------------
C
C*       1.    SCALE ARRAY.
C              ------------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      KA(J)=KA(J)*KC
  110 CONTINUE
C
      RETURN
      END
