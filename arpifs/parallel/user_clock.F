      REAL FUNCTION USER_CLOCK()
      INTEGER    :: IFIRST=0
      SAVE ZUSER_REF

!   Returns system clock converted to micro-seconds

!PORT        CALL SYSTEM_CLOCK(ICOUNT,ICOUNT_RATE,ICOUNT_MAX)
!PORT        IF(ICOUNT.NE.HUGE(0)) THEN
!PORT          ZUSER      = FLOAT(ICOUNT) * 1.E6 / FLOAT(ICOUNT_RATE)
!PORT        ELSE
!PORT          ZUSER = 0.0
!PORT        ENDIF    
!PORT        IF(IFIRST.EQ.0) then
!PORT          IFIRST=1
!PORT          ZUSER_REF=ZUSER
!PORT          ZUSER=0.0
!PORT        ELSE
!PORT          ZUSER=ZUSER-ZUSER_REF
!PORT        ENDIF

      ZUSER=TIMEF()
      USER_CLOCK=ZUSER

      RETURN
      END


