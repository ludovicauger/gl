      SUBROUTINE MINIMA(PDIS,KDIR,KDIRSUR2,KNBMIN,KMIN,PRES1)
!*******************************************************************************
!     LOOKS FOR MINIMA IN THE TABLE PDIS(KDIR)
!     BY COMPARING VALUES TWO AT A TIME
!     POINTS FOR WHICH D>RSCAMDI ARE DISCARDED
!     INPUT : PDIS    TABLE OF DISTANCES D
!     OUTPUT: KNBMIN  NUMBER OF MINIMA FOUND
!             KMIN    TABLE CONTAINING THE INDICES OF
!                     MINIMA
!*******************************************************************************

      USE PARERSCA , ONLY : JPDIRMAX
      USE YOMERSCA , ONLY : RSCAMDI

      DIMENSION PDIS(KDIR),KMIN(KDIRSUR2),ZDISM(JPDIRMAX)

      ILOW = 0
      ZRESLIM = 2.*PRES1
      DO J = 1, KDIR
        IF( PDIS(J).LT.ZRESLIM ) ILOW = ILOW + 1
      ENDDO
      ILOW = MIN(ILOW,KDIR)
      ILOW = ILOW/4

      DO J = 1, KDIR
        ZDISM(J) = 0.
        DO JNB = -ILOW, ILOW
          INDX = MOD( J+JNB-1 + KDIR, KDIR ) + 1
          ZDISM(J) = ZDISM(J) + PDIS(INDX)
        ENDDO
      ENDDO

      IMAXI=KNBMIN
      KNBMIN=0
      I=2
10    CONTINUE
      IF(I.GT.IMAXI-1)GOTO 20
      IF(PDIS(I+1).eq.RSCAMDI)THEN
        I=I+3
        GOTO 10
      ELSEIF(PDIS(I).eq.RSCAMDI)THEN
        I=I+2
        GOTO 10
      ELSEIF(PDIS(I-1).eq.RSCAMDI)THEN
        I=I+1
        GOTO 10
      ELSE
        IF(ZDISM(I).LT.ZDISM(I-1).AND.ZDISM(I).LE.ZDISM(I+1))THEN
          KNBMIN=KNBMIN+1
          KMIN(KNBMIN)=I
        ENDIF
        I=I+1
      ENDIF
      GOTO 10

!  PDIS(IMAXI) MINIMUM ?

20    CONTINUE
      IF(PDIS(IMAXI).ne.RSCAMDI)THEN
        IF(ZDISM(1).GE.ZDISM(IMAXI))THEN
          IF(ZDISM(IMAXI-1).GT.ZDISM(IMAXI))THEN
            KNBMIN=KNBMIN+1
            KMIN(KNBMIN)=IMAXI
          ENDIF
        ENDIF
      ENDIF

!  PDIS(1)  MINIMUM ?

      IF(PDIS(1).ne.RSCAMDI)THEN
        IF(ZDISM(IMAXI).GT.ZDISM(1))THEN
          IF(ZDISM(2).GE.ZDISM(1))THEN
            KNBMIN=KNBMIN+1
            KMIN(KNBMIN)=1
          ENDIF
        ENDIF
      ENDIF
      IF(KNBMIN.GE.KDIRSUR2)THEN
        CALL ABORT('KNBMIN.GE.KDIRSUR2')
      ENDIF
      RETURN
      END SUBROUTINE MINIMA
