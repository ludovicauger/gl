      SUBROUTINE MORTHODM ( V, AV, BV, HES1, MITER, NEQ, ITS )
C
C**** *MORTHODM*   - Routine to orthogonalize a vector 
C                  
C
C     Purpose.
C     --------
C        Orthonormalize a vector v(.,its) with respect to the B 
C        inner product and then determine Av(1,its) and Bv(.,its). 
C        The B operator is the symmetric positive operator in Ax=cBx
C**   Interface.
C     ----------
C        *CALL* *MORTHO( V, AV, BV, HES1, MITER, NEQ, ITS )
C
C        Explicit arguments :
C        --------------------
C        input  : v,av,bv,hes1,neq,its
C        output : hes1,av,bv
C
C        Implicit arguments :
C        --------------------
C        None
C
C     Method.
C     -------
C        See documentation
C
C     Externals.
C     ----------
C        None
C
C     Reference.
C     ----------
C        See documentation
C
C     Author.
C     -------
C        Martin van Gijzen *Utrecht University*
C
C     Modifications.
C     --------------
C        Original : 95-10-5
C        Mike Fisher 97-10-05 : Distributed memory version
C
c**********************************************************************
c
      USE YOM_DISTRIBUTED_VECTORS

      INTEGER          NEQ, ITS, MITER
      REAL             HES1(MITER,MITER),ZWORK1(NEQ),ZWORK2(NEQ)
      TYPE (distributed_vector), DIMENSION(MITER) :: V,AV,BV
C
C...     BLAS:
      REAL             T
      INTEGER          J
c
c...     Orthogonalize the new basis vector:

      DO J = 1, ITS-1
         T = DOT_PRODUCT(BV(J),V(ITS))
         V(ITS)%local(:) = V(ITS)%local(:) - T*V(J)%local(:)
      ENDDO
c    
c...     Normalize in B-norm:
      CALL OPM( NEQ, V(ITS), BV(ITS) )
      T = DOT_PRODUCT(BV(ITS),V(ITS))

      IF ( T .LE. 0. ) THEN 
         WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
         STOP 
      ELSE IF ( T .LE. 1.D-12 ) THEN
         WRITE(0,*) ' NEARLY DEPENDENT BASIS-VECTORS '
         T = 1./SQRT( T )
         V(ITS)%local(:) = T*V(ITS)%local(:)
         DO J = 1, ITS-1
            T = DOT_PRODUCT(BV(J),V(ITS))
            V(ITS)%local(:) = V(ITS)%local(:) - T*V(J)%local(:)
         ENDDO
         CALL OPM( NEQ, V(ITS), BV(ITS) )
         T = DOT_PRODUCT(BV(ITS),V(ITS))
      END IF
      IF ( T .LE. 0. ) THEN
         WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
         STOP
      END IF
      T = 1./SQRT( T )
      V (ITS)%local(:) = T*V (ITS)%local(:)
      BV(ITS)%local(:) = T*BV(ITS)%local(:)
c
c...     Compute Av
c
      ZWORK1(:) = V(ITS)
      CALL OPK( NEQ, ZWORK1, ZWORK2 )
      AV(ITS) = ZWORK2(:)
c
c...     Compute next row and column of projected matrix
      DO J = 1, ITS
         HES1(J,ITS) = DOT_PRODUCT(V(J),AV(ITS))
      ENDDO
         
      RETURN
c
      END
