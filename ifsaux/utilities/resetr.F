      SUBROUTINE RESETR(PA,KDIM,PVAL)
C
C**   *SUBROUTINE* *RESETR*  RESET REAL ARRAY PA(KDIM) TO PVAL.
C
C
      DIMENSION PA(KDIM)
C
   10 CONTINUE
C
C     ----------------------------------------------------------------
C
C*        1.       RESET PA.
C                  ----- ---
  100 CONTINUE
      DO 190 JK=1,KDIM
      PA(JK)=PVAL
  190 CONTINUE
C
C     ----------------------------------------------------------------
C
      RETURN
      END
