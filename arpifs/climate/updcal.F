      SUBROUTINE UPDCAL(KD0,KM0,KY0,KINC,KD1,KM1,KY1,KLMO,KULOUT)

!**** *UPDCAL*

!     PURPOSE.
!     --------

!     Updates the calendar values.

!**   INTERFACE.
!     ----------

!     CALL UPDCAL(KD0,KM0,KY0,KINC,KD1,KM1,KY1,KLMO,KULOUT)
!          KD0,KM0,KY0 : initial date
!          KINC        : number of days to increment
!          KD1,KM1,KY1 : final date
!          KLMO        : length of the 12 months
!          KULOUT      : output unit

!     METHOD.
!     -------

!     Increases day by day the date, updates if necessary the month and the
!     year.

!     EXTERNALS.
!     ----------

!         NONE

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 91 .
!         Modified 96-07 M. DEQUE Backward increment. of date (Nudging)

      INTEGER KLMO(12)

!*
!     1. LENGTH OF THE MONTHS.
!     ------------------------


      DO JM=1,12
        KLMO(JM)=31
        IF(JM.EQ.4.OR.JM.EQ.6.OR.JM.EQ.9.OR.JM.EQ.11)
     &   KLMO(JM)=30
        IF(JM.EQ.2)THEN
          IF(MOD(KY0,4).EQ.0)THEN
            KLMO(JM)=29
          ELSE
            KLMO(JM)=28
          ENDIF
        ENDIF
      ENDDO
      KD1=KD0
      KM1=KM0
      KY1=KY0

!*
!     2. LOOP ON THE DAYS.
!     --------------------


      IF(KINC.GE.0) THEN
        DO JD=1,KINC
          KD1=KD1+1
          IF(KD1.LE.KLMO(KM1)) GO TO 201
          KD1=1
          KM1=KM1+1
          IF(KM1.LE.12)GO TO 201
          KM1=1
          KY1=KY1+1
          KLMO(2)=28
          IF(MOD(KY1,4).EQ.0)KLMO(2)=29
  201     continue
        ENDDO
      ELSE
        DO JD=1,-KINC
          KD1=KD1-1
          IF(KD1.GT.0) GO TO 202
          KM1=1+MOD(KM1+10,12)
          KLMO(2)=28
          IF(MOD(KY1,4).EQ.0)KLMO(2)=29
          KD1=KLMO(KM1)
          IF(KM1.EQ.12)KY1=KY1-1
  202     continue
        ENDDO
      ENDIF
      WRITE(KULOUT,9000)KY1,KM1,KD1
9000  FORMAT('  DATE=',3I5)
      RETURN
      END SUBROUTINE UPDCAL


