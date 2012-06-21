      SUBROUTINE ACOPY(PAIN,PAOUT,KLEN)
C
C**** *ACOPY* -  COPY ONE ARRAY TO ANOTHER.
C
C     PURPOSE.
C     --------
C          TO COPY ALL ELEMENTS OF ONE ARRAY TO ANOTHER.
C
C**   INTERFACE.
C     ----------
C          *CALL* *ACOPY(PAIN,PAOUT,KLEN)*
C               *PAIN*  -  INPUT ARRAY
C               *PAOUT* -  OUTPUT ARRAY
C               *KLEN*  -  INPUT: NUMBER OF ELEMENTS TO BE COPIED.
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
C          J.R.EYRE       *ECMWF*        7/12/90.
C
C     MODIFICATIONS.
C     --------------
C          NONE.
C
      REAL PAIN(KLEN),PAOUT(KLEN)
      INTEGER KLEN
C
C     -----------------------------------------------------------------
C*         1.   COPY ARRAY.
C               ---- -----
 100  CONTINUE
      DO 110 J=1,KLEN
           PAOUT(J)=PAIN(J)
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



