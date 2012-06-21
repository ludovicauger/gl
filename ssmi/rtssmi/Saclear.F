      SUBROUTINE SACLEAR(PARRAY,KLEN)
C
C**** *ACLEAR* -  CLEAR AN ARRAY.
C
C     PURPOSE.
C     --------
C          TO SET ALL ELEMENTS OF AN ARRAY TO ZERO.
C
C**   INTERFACE.
C     ----------
C          *CALL* *ACLEAR(PARRAY,KLEN)*
C               *PARRAY* - INPUT/OUTPUT: ARRAY TO BE CLEARED
C               *KLEN*  -  INPUT: NUMBER OF ELEMENTS TO BE CLEARED.
C
C     METHOD.
C     -------
C          EASY.
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     REFERENCE.
C     ----------
C          NONE.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        23/8/90.
C
C     MODIFICATIONS.
C     --------------
C          NONE.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
      REAL PARRAY(*)
C
C     -----------------------------------------------------------------
C*         1.   CLEAR ARRAY.
C               ----- -----
 100  CONTINUE
      DO 110 J=1,KLEN
           PARRAY(J)=0.
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



