        SUBROUTINE EUCLID ( N, X, Y, PS )
        IMPLICIT NONE
        INTEGER I,N
        REAL X(N), Y(N)
        REAL PS
        PS=0.
          DO I=1,N
            PS=PS+X(I)*Y(I)
          ENDDO
        RETURN
        END
      SUBROUTINE GRTEST(SIMUL,SCALAI,KDIM,PX,PF,PG,PDX,KNTES
     S                  ,PTRA,KTRA,
     .                   IWNAG, LIWNAG, WNAG, LWNAG )
C
C**** *GRTEST*  - Routine which tests the correctness of the gradient
C
C     Purpose.
C     --------
C           Evaluate the correctness of the gradient using the Taylor
C     formula.
C
C**   Interface.
C     ----------
C        *CALL* *GRTEST(SIMUL,SCALAI,KDIM,PX,PF,PG,PDX,KNTES,PTRA,KTRA)
C
C        Explicit arguments :
C        --------------------
C        SIMUL  : EXTERNAL
C        SCALAI : EXTERNAL
C        KDIM   : DIMENSION OF THE PROBLEM
C        PX     : POINT AT WHICH THE GRADIENT IS TESTED
C        PF     : COST FUNCTION AT THIS POINT
C        PG     : GRADIENT AT THIS POINT
C        PDX    : INITIAL PERTURBATION FOR THE TEST
C        KNTES  : NUMBER OF TESTS
C        PTRA   : WORKING AREA
C        KTRA   : SIZE OF THIS AREA (AT LEAST 2*KDIM)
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
C        ECMWF Research Department documentation of the IFS
C
C     Author.
C     -------
C        Mats Hamrud and Philippe Courtier  *ECMWF*
C
C     Modifications.
C     --------------
C        Original : 87-10-15
C     ------------------------------------------------------------------
C
      REAL PX(KDIM),PG(KDIM),PTRA(KTRA)
      EXTERNAL SIMUL,SCALAI
      INTEGER  IWNAG(LIWNAG)
      REAL  WNAG(LWNAG)
C      -----------------------------------------------------------
C
C*       1.    Initializations.
C              ----------------
C
 100  CONTINUE
C
C*    1.1 VARIOUS CHECKS
 110  CONTINUE
      IO=6
      INDIC=2
      ZGNORM=0.
      ZF=0.
      ZTES=0.
      WRITE(UNIT=IO,FMT='('' TEST OF THE GRADIENT '')')
      IF(KTRA.LT.2*KDIM) THEN
         WRITE(UNIT=IO,FMT='('' NOT ENOUGH SPACE '')')
         CALL ABORT(' GRTEST ')
      ENDIF
      IF(PDX.LE.0.) THEN
         WRITE(UNIT=IO,FMT='('' ERROR PDX '',E13.7)') PDX
         CALL ABORT(' GRTEST ')
      ENDIF
C
C*    1.2 COMPUTATION OF THE NORM OF THE GRADIENT
 120  CONTINUE
      CALL SCALAI(KDIM,PG,PG,ZGNORM)
      WRITE(UNIT=IO,FMT='('' COST FUNCTION  = '',E15.9,
     S '' SQUARE OF THE NORM OF THE GRADIENT = '',E15.9)')
     S PF,ZGNORM
      IF(ZGNORM.LE.0.) ZGNORM=1.
C      -----------------------------------------------------------
C
C*       2.    MAIN LOOP.
C              ----------
C
 200  CONTINUE
      ZALP=PDX
      DO 2000 JT=0,KNTES
C
C*    2.1 NEW POINT
 210  CONTINUE
      DO 215 J=1,KDIM
      PTRA(J)=PX(J)-ZALP*PG(J)
 215  CONTINUE
C
C*    2.2 CALL TO THE SIMULATOR
 220  CONTINUE
ccc      CALL SIMUL(INDIC,KDIM,PTRA(1),ZF,PTRA(KDIM+1))
C
      indic=0
      call SIMUL ( INDIC, KDIM, PTRA(1), ZF, PTRA(KDIM+1),
     .                   IWNAG, LIWNAG, WNAG, LWNAG )
C
      WRITE (6,*) '***GRTEST: Xo , DX, AND GRADIENT at Xo and Xo+Dx:'
      DO I=1,KDIM
        WRITE (6,'(4E18.10)') PX(I),PTRA(I)-PX(I),PG(I),PTRA(KDIM+I)
      ENDDO
C
C
C*    2.3 COMPUTES TEST AND PRINT
 230  CONTINUE
      ZTES1=ZTES
      ZTES=(ZF-PF)/(-ZALP*ZGNORM)
      WRITE(UNIT=IO,FMT='('' ALPHA = '',E9.3,'' TEST = '',E20.14,
     S '' COST FUNCTIONS = '',E20.14,1X,E20.14)')
     S ZALP,ZTES,ZF,PF
      IF(ZTES.LT.0..AND.ZTES1.NE.0.) THEN
         WRITE(UNIT=IO,FMT='('' END OF TEST , TEST NEGATIVE'')')
         GOTO 243
      ENDIF
C
      ZALP=ZALP*10.
 2000 CONTINUE
 243  CONTINUE
      RETURN
      END
