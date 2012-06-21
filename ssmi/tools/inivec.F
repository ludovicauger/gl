C......................................................................
C
      SUBROUTINE INIVEC ( N, R, V )
C
C......................................................................
C initialise les elements du tableau V de dimension N a la valeur R.
C
      DIMENSION V(N)
      DO 1 I=1,N
        V(I)=R
1     CONTINUE
      RETURN
      END
