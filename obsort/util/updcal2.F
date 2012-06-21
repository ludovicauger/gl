      SUBROUTINE UPDCAL2(KD0,KM0,KY0,KINC,KD1,KM1,KY1)
      implicit none
      integer, intent(in)   :: KD0,KM0,KY0
      integer, intent(in)   :: KINC
      integer, intent(out)  :: KD1,KM1,KY1
! === END OF INTERFACE BLOCK ===      
C
C**** *UPDCAL*
C
C     PURPOSE.
C     --------
C
C     Updates the calendar values.
C
C**   INTERFACE.
C     ----------
C
C     CALL UPDCAL(KD0,KM0,KY0,KINC,KD1,KM1,KY1)
C          KD0,KM0,KY0 : initial date
C          KINC        : number of days to increment (or decrement)
C          KD1,KM1,KY1 : final date
C
C     METHOD.
C     -------
C
C     Increases day by day the date, updates if necessary the month and the
C     year.
C     Now also decrease is possible.
C
C     EXTERNALS.
C     ----------
C
C         NONE
C
C     AUTHORS.
C     --------
C
C         M. DEQUE    JAN 91 .
C         S. SAARINEN JUN 96 : Decrement feature added
C
      INTEGER ILMO(12), JM, JD
C
C*
C     1. LENGTH OF THE MONTHS.
C     ------------------------
C
100   CONTINUE
C
      DO 101 JM=1,12
               ILMO(JM)=31
         IF(JM.EQ.4.OR.JM.EQ.6.OR.JM.EQ.9.OR.JM.EQ.11)
     $         ILMO(JM)=30
         IF(JM.EQ.2)THEN
c-- non-Y2K compliant leap year check:
c     IF(MOD(KY0,4).EQ.0)THEN  ---> removed by S.Saarinen 17-Sep-1998
c-- Y2K compliant leap year check follows:
            IF ( MOD(KY0,400).EQ.0 .or.
     $          (MOD(KY0,  4).EQ.0 .and. 
     $           MOD(KY0,100).NE.0) ) THEN
               ILMO(JM)=29
            ELSE
               ILMO(JM)=28
            ENDIF
         ENDIF
101   CONTINUE
      KD1=KD0
      KM1=KM0
      KY1=KY0
C
C*
C     2. LOOP ON THE DAYS.
C     --------------------
C
200   CONTINUE
C
      if (KINC .ge. 0) then
         DO 201 JD=1,KINC
            KD1=KD1+1
            IF(KD1.LE.ILMO(KM1)) GO TO 201
            KD1=1
            KM1=KM1+1
            IF(KM1.LE.12)GO TO 201
            KM1=1
            KY1=KY1+1
c-- Y2K compliant leap year check follows:
            IF ( MOD(KY1,400).EQ.0 .or.
     $          (MOD(KY1,  4).EQ.0 .and. 
     $           MOD(KY1,100).NE.0) ) THEN
               ILMO(2)=29
            ELSE
               ILMO(2)=28
            ENDIF
 201     CONTINUE
      else                      ! Decrement
         DO 202 JD=KINC,-1,-1
            KD1=KD1-1
            IF(KD1.GT.0) GO TO 202
            KM1=KM1-1
C           IF(KM1.LT.0) THEN
            IF(KM1.LE.0) THEN
               KM1=12
               KY1=KY1-1
            ENDIF
c-- Y2K compliant leap year check follows:
            IF ( MOD(KY1,400).EQ.0 .or.
     $          (MOD(KY1,  4).EQ.0 .and. 
     $           MOD(KY1,100).NE.0) ) THEN
               ILMO(2)=29
            ELSE
               ILMO(2)=28
            ENDIF
            KD1=ILMO(KM1)
 202     CONTINUE
      endif

      RETURN
      END SUBROUTINE UPDCAL2




