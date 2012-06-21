      SUBROUTINE COPYI(KA1,KA2,KDIM)
C
C**** *COPYI* - COPY ONE INTEGER ARRAY INTO ANOTHER.
C
C          J. K. GIBSON     5/2/80.
C
C          OLYMPUS *COPYI* MODIFIED FOR DOCTOR SYSTEM
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *COPYI(KA1,KA2,KDIM)*
C
C               *KA1*    - ARRAY TO BE COPIED.
C               *KA2*    - RESULT ARRAY.
C               *KDIM*   - NUMBER OF VALUES TO BE COPIED.
C
      IMPLICIT LOGICAL(L), INTEGER(H), CHARACTER*8(Y)
      DIMENSION KA1(1),KA2(1)
      DATA ITWO/2/
C
C     ------------------------------------------------------------------
C
C*         1.     COPY ARRAY.
C                 ---- ------
C
  100 CONTINUE
C
      DO 111 J=1,KDIM
      KA2(J)=KA1(J)
  111 CONTINUE
C
      RETURN
      END
