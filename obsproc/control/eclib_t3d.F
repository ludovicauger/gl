#ifdef T3D
      function f_getenv(a,b)
      implicit none
      integer f_getenv
      character*(*) a, b
      character(len=len(b)) btmp
      character*(*) bdefault
      parameter (bdefault = '<dummy>')
      integer :: blen = 0
      call mpei_cgetenv(a,bdefault,btmp,blen)
      if (btmp == bdefault .and. blen == len(bdefault)) then
        f_getenv = 0
      else
        b = btmp
        f_getenv = blen
      endif
      end

      function IYMD2C(KYMD)
!          THIS FUNCTION RETURNS THE CENTURY DAY GIVEN AN INTEGER YYMMDD
!          WHERE YY IS THE YEAR
!                MM IS THE MONTH
!                DD IS THE DAY
      IYMD2C=IDAT2C(MOD(KYMD,100),MOD(KYMD/100,100),KYMD/10000)
      RETURN
      END

      FUNCTION IDAT2C(KD,KM,KY)

!             THIS FUNCTION RETURNS CENTURY DAY GIVEN
!             KD        DAY
!             KM        MONTH
!             KY        YEAR (19XX OR XX)

!----------------------------------------------------------------------

      DIMENSION IDAYS(12),JDAYS(12)
      DATA IDAYS/0,31,59,90,120,151,181,212,243,273,304,334/
      DATA JDAYS/0,31,60,91,121,152,182,213,244,274,305,335/
      IY=MOD(KY,100)
      IYDAY=IDAYS(KM)+KD
      IF (MOD(IY,4).EQ.0) IYDAY=JDAYS(KM)+KD
      ILY=(IY-1)/4
      IDAT2C=IY*365+ILY+IYDAY
      RETURN
      END FUNCTION IDAT2C

      function IC2YMD(KCD)
!          THIS FUNCTION RETURNS AN INTEGER YYMMDD GIVEN THE CENTURY DAY
!          WHERE YY IS THE YEAR
!                MM IS THE MONTH
!                DD IS THE DAY
      CALL CD2DAT(KCD,ID,IM,IY)
      IC2YMD=ID+(IM+(IY-1900)*100)*100
      RETURN
      END FUNCTION IDAT2C

      function IDAT2Y(KD,KM,KY)

!             THIS FUNCTION RETURNS THE YEARDAY, GIVEN
!             KD        DAY
!             KM        MONTH
!             KY        YESR

!----------------------------------------------------------------------

      DIMENSION IDAYS(12),JDAYS(12)
      DATA IDAYS/0,31,59,90,120,151,181,212,243,273,304,334/
      DATA JDAYS/0,31,60,91,121,152,182,213,244,274,305,335/
      IDAT2Y=IDAYS(KM)+KD
      IF (MOD(KY,4).EQ.0) IDAT2Y=JDAYS(KM)+KD
      RETURN
      END FUNCTION IDAT2C

      subroutine CD2DAT(KCD,KD,KM,KY)

!             THIS SUBROUTINE CONVERTS
!             KCD       CENTURY DATE
!             BACK TO
!             KD        DAY
!             KM        MONTH
!             KY        YEAR (IN THE FORM 19XX)

!----------------------------------------------------------------------

      DIMENSION IDAYS(12),JDAYS(12)
      DATA IDAYS/0,31,59,90,120,151,181,212,243,273,304,334/
      DATA JDAYS/0,31,60,91,121,152,182,213,244,274,305,335/
!             FIND APPROXIMATE YEAR
      KY=KCD/365
      NDAYS=MOD(KCD,365)
!             SUBTRACT 1 DAY FOR EACH LEAP YEAR
      ILY=(KY-1)/4
      NDAYS=NDAYS-ILY
      IF (NDAYS.GT.0) GO TO 10
!             ADD A YEAR IF NECCESSARY TO COMPENSATE FOR L.Y. DAYS
      NDAYS=NDAYS+365
      KY=KY-1
      IF (MOD(KY,4).EQ.0) NDAYS=NDAYS+1
   10 CONTINUE
!             CORRECT YEAR FOR CENTURY
      KY=KY+1900
!             TEST FOR CURRENT YEAR LEAP YEAR
      IF (MOD(KY,4).EQ.0) GO TO 30
!             NON LEAP YEAR
      DO J=1,11
        IF (IDAYS(J+1).GE.NDAYS) GO TO 25
      ENDDO
      J=12
   25 CONTINUE
      KM=J
      KD=NDAYS-IDAYS(J)
      RETURN
!----------------------------------------------------------------------
!             LEAP YEAR
   30 CONTINUE
      DO J=1,11
        IF (JDAYS(J+1).GE.NDAYS) GO TO 45
      ENDDO
      J=12
   45 CONTINUE
      KM=J
      KD=NDAYS-JDAYS(J)
      RETURN
      END FUNCTION IDAT2C

      subroutine YD2DAT(KYD,KY,KM,KD)

!             THIS SUBROUTINE, GIVEN
!             KYD       YEAR DAY
!             KY        YEAR (19XX OR XX)
!             RETURNS
!             KY        YEAR (IN SAME FORM AS RECEIVED)
!             KM        MONTH
!             KD        DAY

!----------------------------------------------------------------------

      DIMENSION IDAYS(12),JDAYS(12)
      DATA IDAYS/0,31,59,90,120,151,181,212,243,273,304,334/
      DATA JDAYS/0,31,60,91,121,152,182,213,244,274,305,335/

!             TEST FOR LEAP YEAR AND BRANCH IF TRUE.

      IF (MOD(KY,4).EQ.0) GO TO 30
!             NON LEAP YEAR
      DO J=1,11
        IF (IDAYS(J+1).GE.KYD) GO TO 20
      ENDDO
      J=12
   20 CONTINUE
      KM=J
      KD=KYD-IDAYS(J)
      RETURN
!             LEAP YEAR
   30 CONTINUE
      DO J=1,11
        IF (JDAYS(J+1).GE.KYD) GO TO 50
      ENDDO
      J=12
   50 CONTINUE
      KM=J
      KD=KYD-JDAYS(J)
      RETURN
      END FUNCTION IDAT2C
#else
      subroutine eclib_t3d()
      print *,'ECLIB_T3D: This routine should never be called'
      stop '* Error *'
      end
#endif


