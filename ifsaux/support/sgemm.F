      SUBROUTINE SGEMM(CHA,CHB,NRP,NCP,M,
     &                  S1,SA,IAC,SB,IBC,
     &                  S2,SC,ICC)
C
      REAL SA(*),SB(*),SC(*)
C
      CALL DGEMM(CHA,CHB,NRP,NCP,M,S1,SA,IAC,SB,IBC,S2,SC,ICC)
C
      RETURN
      END
