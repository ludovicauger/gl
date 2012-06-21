      SUBROUTINE WHENFLT(N, X, INCX, TARGET, KINDEX, NN)
C
C    WHENFLT searches an real vector for all elements that are greater
C    than or equal to an real target.
C
C    N      Integer.     (input)
C           Number of elements to be searched.
C
C    X      Real array containing the vector to be searched.
C           (input)
C
C    INCX   Integer.     (input)
C           Increment between elements of the searched array.
C
C    TARGET Real value searched for in the array.     (input)
C
C    KINDEX Integer array containing the indices of the found targets in
C           the array.     (output)
C           The maximum length of kindex is n.
C
C    NN     Integer.     (output)
C           Number of values put in the kindex array.
C
      IMPLICIT LOGICAL (L)
       REAL X(INCX*(N-1)+1),TARGET
       INTEGER KINDEX(N)
C
      ICNT=0
      DO 1 I=1,N
        IF (X(INCX*(I-1)+1).LT.TARGET) THEN
          ICNT=ICNT+1
          KINDEX(ICNT)=I
        ENDIF
1     CONTINUE
      NN=ICNT
      END
