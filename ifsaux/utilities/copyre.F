      SUBROUTINE COPYRE(PA,PB,KLEN)
C
C**   *SUBROUTINE* *COPYRE*  COPY *KLEN* REAL VALUES FROM
C                            *PA* TO *PB*.
C
      DIMENSION PA(1),PB(1)
C
   10 CONTINUE
C
C     ----------------------------------------------------------------
C
C*        1.       COPY PA INTO PB.
C                  ---- -- ---- ---
  100 CONTINUE
      DO 190 JK=1,KLEN
      PB(JK)=PA(JK)
  190 CONTINUE
C
C     ----------------------------------------------------------------
C
      RETURN
      END
