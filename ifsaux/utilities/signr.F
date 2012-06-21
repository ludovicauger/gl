      SUBROUTINE SIGNR(PA,KDIM)
C
C**** *SIGNR* - SCALE REAL ARRAY BY CONSTANT
C
C        M.HAMRUD     30/01/85.
C
C     *OLYMPUS* *SIGNR* MODIFIED FOR *DOCTOR*
C
C**   INTERFACE.
C     ----------
C
C           *CALL* *SIGNR(PA,KDIM)*
C              *PA* - ARRAY THAT WILL CHANGE SIGN
C              *KDIM* - DIMENSION OF PA
C
      DIMENSION PA(KDIM)
C
C     -------------------------------------------------------------------
C
C*       1.    CHANGE SIGN OF ARRAY.
C              ---------------------
C
  100 CONTINUE
C
      DO 110 J=1,KDIM
      PA(J)=-PA(J)
  110 CONTINUE
C
      RETURN
      END
