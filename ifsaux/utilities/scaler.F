      SUBROUTINE SCALER(PA,KDIM,PC)
C
C**** *SCALER* - SCALE REAL ARRAY BY CONSTANT
C
C        M.HAMRUD     30/01/85.
C
C     *OLYMPUS* *SCALER* MODIFIED FOR *DOCTOR*
C
C**   INTERFACE.
C     ----------
C
C           *CALL* *SCALER(PA,KDIM,PC)*
C              *PA* - ARRAY TO BE SCALED BY *PC*
C              *KDIM* - DIMENSION OF PA
C              *PC* - CONSTANT FOR SCALING
C
      DIMENSION PA(KDIM)
C
C     -------------------------------------------------------------------
C
C*       1.    SCALE ARRAY.
C              ------------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      PA(J)=PA(J)*PC
  110 CONTINUE
C
      RETURN
      END
