SUBROUTINE GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KN,PVALUES,CDVALS,KDIM1,KDIM2,&
                   &KY,KM,KD,KH,KMIN,KS,CDSTID,KSTID,&
                   &PLAT,PLON,PALT                    )

!**** SUBROUTINE GETREPP - GET REPORT'S PARAMETERS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REPORT'S PARAMETERS EXTRACTION

!**   INTERFACE
!     ---------

!        CALL GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KN,PVALUES,CDVALS,KDIM1,KDIM2,
!                     KY,KM,KD,KH,KMIN,KS,CDSTID,KSTID,
!                     PLAT,PLON,PALT)
!     WHERE:
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR CODE TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDTYP = BUFR CODE TYPE SQ. NO.
!            KN      = BUFR REPORT SQ. NO.
!            PVALUES = EXPANDED VALUES
!            CDVALS  = EXPANDED VALUES (CH)
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KY      = YEAR
!            KM      = MONTH
!            KD      = DAY
!            KH      = HOUR
!            KMIN    = MINUTE
!            KS      = SECONDE
!            KSID    = STATION ID.
!            PLAT    = LAT.
!            PLON    = LON.
!            PALT    = ALT.

!        GETREPP IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        BUFR REPORT PARAMETERS: LAT., LON., DATE, TIME ETC. ARE
!     EXTRACTED.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------
!     2000-07-05 Elias Holm: Set Vostok altitude to 3488m for ERA
!     2000-08-30 Sami Saarinen: Station id 99999 regenerated for ERA
!                               Vostok assignment bug fixed for ERA

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBYEAPOS ,NBMONPOS ,NBDAYPOS ,NBHOUPOS ,&
            &NBMINPOS ,NBSECPOS ,NBLATPOS ,NBLONPOS ,NBALTPOS ,&
            &NBSIDPOS ,NBWBLPOS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBSSSTD1 ,NBOTUPAS ,&
            &NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,NBUSSTTS ,NBUSSTTD ,&
            &NBUSSTTM ,NBUSSTTE ,NBOTSATS ,NBSSTHT1 ,NBSSTHT2 ,&
            &NBSSTHT3 ,NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB ,&
            &NBUSSTTR ,NBUSSTWPE
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC
USE YOMLIM   , ONLY : RLON360  ,RLON0
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBCDSQNO
INTEGER_M :: KBCDTYP
INTEGER_M :: KBOBTYP
INTEGER_M :: KBOTSQNO
INTEGER_M :: KD
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KH
INTEGER_M :: KM
INTEGER_M :: KMIN
INTEGER_M :: KN
INTEGER_M :: KS
INTEGER_M :: KSTID
INTEGER_M :: KY

!     DUMMY REAL SCALARS
REAL_B :: PALT
REAL_B :: PLAT
REAL_B :: PLON

CHARACTER*(*)CDSTID

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

REAL_B ::PVALUES(KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IALT, IBL, ICHAR, IDAY, IHOUR, ILATB, ILEN,&
             &ILM, ILN1, ILN2, ILONB, IMIN, IMONTH, IPOS, &
             &ISEC, IST, ISTID, ISTWBL, IYEAR, KBP, KVAL, &
             &KVAR
INTEGER_M :: IZLAT, IZLON

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLBLANK, CLSTID1, CLSTID2

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG
REAL_B :: ZLAT, ZLON






!-----------------------------------------------------------------------

#include "stmfun2.h"
!*

!        1.             PRESET
!                       ------

!*
!-----------------------------------------------------------------------

!        2.             GET GENERAL OBSERVATION INFO.
!                       -----------------------------
!                       FROM BUFR REPORT
!                       ----------------


!*          2.1         OBSERVATION POSITION


!*          2.1.1       LATITUDE

ILATB = NBLATPOS(KBCDSQNO,KBOTSQNO)
IF(ILATB == NMDI)                      THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' STATION LAT. POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
PLAT  = RMDI
IF(.NOT.(PVALUES(ILATB,KN) >= RDWMLIM.AND.&
         &PVALUES(ILATB,KN) <= RUPMLIM     )) THEN
  PLAT  = PVALUES(ILATB,KN)
ENDIF

!*          2.1.2       LONGITUDE

ILONB = NBLONPOS(KBCDSQNO,KBOTSQNO)
IF(ILONB == NMDI)                      THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' STATION LON. POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
PLON  = RMDI
IF(.NOT.(PVALUES(ILONB,KN) >= RDWMLIM.AND.&
         &PVALUES(ILONB,KN) <= RUPMLIM     )) THEN
  PLON  = PVALUES(ILONB,KN)
  IF(PLON == RLON360) PLON=RLON0
ENDIF

!*          2.2         YEAR, MONTH, HOUR, MINUTE AND SECONDE

IYEAR = NBYEAPOS(KBCDSQNO,KBOTSQNO)
IMONTH= NBMONPOS(KBCDSQNO,KBOTSQNO)
IDAY  = NBDAYPOS(KBCDSQNO,KBOTSQNO)
IHOUR = NBHOUPOS(KBCDSQNO,KBOTSQNO)
IMIN  = NBMINPOS(KBCDSQNO,KBOTSQNO)
ISEC  = NBSECPOS(KBCDSQNO,KBOTSQNO)

!*          2.2.1       YEAR: 4 DIGIT NUMBER IS EXPECTED, IF NOT
!                             IT ABORTS

IF(IYEAR == NMDI)                      THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' YEAR POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
KY  = NMDI
IF(.NOT.(PVALUES(IYEAR,KN) >= RDWMLIM.AND.&
         &PVALUES(IYEAR,KN) <= RUPMLIM     )) THEN
  KY  = NINT(PVALUES(IYEAR,KN))
!       KY  = MOD(KY,100)
  IF(KY < 1000)     THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' YEAR NOT 4 DIGIT NUMBER'')')
    WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
    WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
    CALL ABOR1('SUBROUTINE GETREPP')
  ENDIF
ENDIF

!*          2.2.2       MONTH

IF(IMONTH == NMDI)                     THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' MONTH POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
KM  = NMDI
IF(.NOT.(PVALUES(IMONTH,KN) >= RDWMLIM.AND.&
         &PVALUES(IMONTH,KN) <= RUPMLIM     )) THEN
  KM  = NINT(PVALUES(IMONTH,KN))
ENDIF

!*          2.2.3       DAY

IF(IDAY   == NMDI)                     THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' DAY POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
KD  = NMDI
IF(.NOT.(PVALUES(IDAY,KN) >= RDWMLIM.AND.&
         &PVALUES(IDAY,KN) <= RUPMLIM     )) THEN
  KD  = NINT(PVALUES(IDAY,KN))
ENDIF


!*          2.2.4       HOUR

IF(IHOUR  == NMDI)                     THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' HOUR POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
KH  = NMDI
IF(.NOT.(PVALUES(IHOUR,KN) >= RDWMLIM.AND.&
         &PVALUES(IHOUR,KN) <= RUPMLIM     )) THEN
  KH  = NINT(PVALUES(IHOUR,KN))
ENDIF

!*          2.2.5       MINUTE

IF(IMIN   == NMDI)                     THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' MINUTE POSITION NOT DEFINED FOR:'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETREPP')
ENDIF
KMIN= NMDI
IF(.NOT.(PVALUES(IMIN,KN) >= RDWMLIM.AND.&
         &PVALUES(IMIN,KN) <= RUPMLIM     )) THEN
  KMIN= NINT(PVALUES(IMIN,KN))
ENDIF

!*          2.2.6       SECONDE (IN SOME OBS. TYPES IT DOES NOT
!                       EXIST)

KS  = NMDI
IF(ISEC /= NMDI)                    THEN
  IF(.NOT.(PVALUES(ISEC,KN) >= RDWMLIM.AND.&
   &PVALUES(ISEC,KN) <= RUPMLIM     )) THEN
    KS  = NINT(PVALUES(ISEC,KN))
  ENDIF
ENDIF

!*          2.3         STATION ID

ISTWBL= NBWBLPOS(KBCDSQNO,KBOTSQNO)
ISTID = NBSIDPOS(KBCDSQNO,KBOTSQNO)
CDSTID = '        '
KSTID = -1

!*          2.3.1       LAND SURFACE OBS.

IF(KBOBTYP == NBOTLSUR)                      THEN
  IF(ISTID  /= NMDI.AND.ISTWBL /= NMDI     )                      THEN

    IBL=NMDI
    IF(.NOT.(PVALUES(ISTWBL,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTWBL,KN) <= RUPMLIM     )) THEN
      IBL    = NINT(PVALUES(ISTWBL,KN))
    ENDIF

    IST=NMDI
    IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
      IST    = NINT(PVALUES(ISTID ,KN))
    ENDIF

    IF(IBL /= NMDI.AND.IST /= NMDI)   THEN
      KSTID  = IBL*1000 + IST
      IF (KSTID == 99999) THEN
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR LAND SURFACE OBS. HAS'',&
         &'' MEANINGLESS STATION ID 99999'')')
        IF (PLAT < 0) THEN
          CDSTID(1:1) = 's'    ! stands for sOUTHERN HEMISPHERE
        ELSE
          CDSTID(1:1) = 'n'    ! stands for nORTHERN HEMISPHERE
        ENDIF
        ZLAT = ABS(PLAT)
        IZLAT = 10 * ZLAT
        WRITE(CDSTID(2:4),'(I3.3)') IZLAT
        IF (PLON < 0) THEN
          CDSTID(8:8) = 'w'    ! stands for wESTERN BLOCK
        ELSE
          CDSTID(8:8) = 'e'    ! stands for eASTERN BLOCK
        ENDIF
        ZLON = ABS(PLON)
        IF (ZLON < 100) THEN
          IZLON = 10 * ZLON
        ELSE
          IZLON = ZLON
        ENDIF
        WRITE(CDSTID(5:7),'(I3.3)') IZLON
        WRITE(NOUT,'('' TEMPORARY STATION ID="'',A8,&
         &''" HAD BEEN GENERATED USING THE (LAT,LON) BELOW'')') CDSTID
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ELSE
        WRITE(CDSTID,'(3X,I5.5)') KSTID
      ENDIF
    ELSE
      WRITE(NOUT,'(''0WARNING IN GETREPP'')')
      WRITE(NOUT,'('' BUFR LAND SURFACE OBS. HAS'',&
       &'' MISSING STATION ID'')')
      WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
      WRITE(NOUT,'('' LON.= '',F10.2)') PLON
    ENDIF
  ELSE
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',&
     &'' FOR LAND SURFACE OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')
  ENDIF
ENDIF

!*          2.3.2       SEA SURFACE OBS.

IF(KBOBTYP == NBOTSSUR)                      THEN

!*          2.3.2.1     DRIBUS

  IF(KBCDTYP == NBSSSTD1)                      THEN
    IF(ISTID /= NMDI)                            THEN
      IF(.NOT.(PVALUES(ISTID,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID,KN) <= RUPMLIM     )) THEN
        KSTID=NINT(PVALUES(ISTID,KN))
        WRITE(CDSTID,'(3X,I5.5)') KSTID
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR DRIBU HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ENDIF

!*          2.3.2.2     SHIPS

  ELSE
    IF(ISTID /= NMDI)                            THEN
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        ICHAR=NINT(PVALUES(ISTID,KN))
        ILEN=MOD(ICHAR,1000)
        IPOS=ICHAR/1000

        IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
        IF(IBL > 1.AND.IBL <= 8) THEN
          CLBLANK= '        '
          ILN1   = 9-IBL
          ILN2   = IBL-1
          CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID,KN)(1:ILN2)
          KSTID  = 0
        ELSE
          CDSTID = CDVALS(ISTID,KN)(1:8)
          KSTID  = 0
        ENDIF
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR SHIP HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*          2.3.3       UPPERAIR SOUNDINGS

IF(KBOBTYP == NBOTUPAS)                  THEN

!*          2.3.3.1     LAND PILOT

  IF(KBCDTYP == NBUSSTPI)                  THEN
    IF(ISTID  /= NMDI.AND.ISTWBL /= NMDI     )                      THEN
      IBL=NMDI
      IF(.NOT.(PVALUES(ISTWBL,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTWBL,KN) <= RUPMLIM     )) THEN
        IBL    = NINT(PVALUES(ISTWBL,KN))
      ENDIF

      IST=NMDI
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        IST    = NINT(PVALUES(ISTID ,KN))
      ENDIF

      IF(IBL /= NMDI.AND.IST /= NMDI)   THEN
        KSTID  = IBL*1000 + IST
        WRITE(CDSTID,'(3X,I5.5)') KSTID
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR LAND PILOT HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ELSE
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
      WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',&
       &'' FOR LAND PILOT OBS.'')')
      CALL ABOR1('SUBROUTINE GETREPP')
    ENDIF

!*          2.3.3.2     SHIP PILOT

  ELSEIF(KBCDTYP == NBUSSTPS)             THEN
    IF(ISTID /= NMDI)                            THEN
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        ICHAR=NINT(PVALUES(ISTID,KN))
        ILEN =MOD(ICHAR,1000)
        IPOS =ICHAR/1000

        IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
        IF(IBL > 1.AND.IBL <= 8) THEN
          CLBLANK= '        '
          ILN1   = 9-IBL
          ILN2   = IBL-1
          CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID,KN)(1:ILN2)
          KSTID  = 0
        ELSE
          CDSTID = CDVALS(ISTID,KN)(1:8)
          KSTID  = 0
        ENDIF
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR SHIP PILOT HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ENDIF

!*          2.3.3.3     WIND PROFILERS

  ELSEIF(KBCDTYP == NBUSSTWP  .OR.&
        &KBCDTYP == NBUSSTWPE      )          THEN
    IF(ISTID  /= NMDI.AND.ISTWBL /= NMDI     )                      THEN

      IBL=NMDI
      IF(.NOT.(PVALUES(ISTWBL,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTWBL,KN) <= RUPMLIM     )) THEN
        IBL    = NINT(PVALUES(ISTWBL,KN))
      ENDIF

      IST=NMDI
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        IST    = NINT(PVALUES(ISTID ,KN))
      ENDIF

      IF(IBL /= NMDI.AND.IST /= NMDI)   THEN
        KSTID  = IBL*1000 + IST
        WRITE(CDSTID,'(3X,I5.5)') KSTID
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR WIND PROFILER HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ELSE
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
      WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',&
       &'' FOR WIND PROFILER OBS.'')')
      CALL ABOR1('SUBROUTINE GETREPP')
    ENDIF

!*          2.3.3.4     LAND TEMP

  ELSEIF(KBCDTYP == NBUSSTTE)             THEN
    IF(ISTID  /= NMDI.AND.ISTWBL /= NMDI     )                      THEN

      IBL=NMDI
      IF(.NOT.(PVALUES(ISTWBL,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTWBL,KN) <= RUPMLIM     )) THEN
        IBL    = NINT(PVALUES(ISTWBL,KN))
      ENDIF

      IST=NMDI
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        IST    = NINT(PVALUES(ISTID ,KN))
      ENDIF

      IF(IBL /= NMDI.AND.IST /= NMDI)   THEN
        KSTID  = IBL*1000 + IST
        WRITE(CDSTID,'(3X,I5.5)') KSTID
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR LAND TEMP HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ELSE
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
      WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',&
       &'' FOR LAND TEMP OBS.'')')
      CALL ABOR1('SUBROUTINE GETREPP')
    ENDIF

!*          2.3.3.5     SHIP TEMP

  ELSEIF(KBCDTYP == NBUSSTTS)             THEN
    IF(ISTID /= NMDI)                            THEN
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        ICHAR=NINT(PVALUES(ISTID,KN))
        ILEN =MOD(ICHAR,1000)
        IPOS =ICHAR/1000

        IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
        IF(IBL > 1.AND.IBL <= 8) THEN
          CLBLANK= '        '
          ILN1   = 9-IBL
          ILN2   = IBL-1
          CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID,KN)(1:ILN2)
          KSTID  = 0
        ELSE
          CDSTID = CDVALS(ISTID,KN)(1:8)
          KSTID  = 0
        ENDIF
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR SHIP TEMP HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ENDIF

!*          2.3.3.6     DROP TEMP

  ELSEIF(KBCDTYP == NBUSSTTD)             THEN
    IF(ISTID /= NMDI)                            THEN
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        ICHAR=NINT(PVALUES(ISTID,KN))
        ILEN =MOD(ICHAR,1000)
        IPOS =ICHAR/1000

        IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
        IF(IBL > 1.AND.IBL <= 8) THEN
          CLBLANK= '        '
          ILN1   = 9-IBL
          ILN2   = IBL-1
          CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID,KN)(1:ILN2)
          KSTID  = 0
        ELSE
          CDSTID = CDVALS(ISTID,KN)(1:8)
          KSTID  = 0
        ENDIF
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR DROP TEMP HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ENDIF

!*          2.3.3.7     MOBILE TEMP

  ELSEIF(KBCDTYP == NBUSSTTM)             THEN
    IF(ISTID /= NMDI)                            THEN
      IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
       &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
        ICHAR=NINT(PVALUES(ISTID,KN))
        ILEN =MOD(ICHAR,1000)
        IPOS =ICHAR/1000

        IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
        IF(IBL > 1.AND.IBL <= 8) THEN
          CLBLANK= '        '
          ILN1   = 9-IBL
          ILN2   = IBL-1
          CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID,KN)(1:ILN2)
          KSTID  = 0
        ELSE
          CDSTID = CDVALS(ISTID,KN)(1:8)
          KSTID  = 0
        ENDIF
      ELSE
        WRITE(NOUT,'(''0WARNING IN GETREPP'')')
        WRITE(NOUT,'('' BUFR MOBILE TEMP HAS'','' MISSING STATION ID'')')
        WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
        WRITE(NOUT,'('' LON.= '',F10.2)') PLON
      ENDIF
    ENDIF
  ENDIF

!*          2.3.3.8     ROCOB TEMP

ELSEIF(KBCDTYP == NBUSSTTR)             THEN
  IF(ISTID  /= NMDI.AND.ISTWBL /= NMDI     )                      THEN

    IBL=NMDI
    IF(.NOT.(PVALUES(ISTWBL,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTWBL,KN) <= RUPMLIM     )) THEN
      IBL    = NINT(PVALUES(ISTWBL,KN))
    ENDIF

    IST=NMDI
    IF(.NOT.(PVALUES(ISTID ,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTID ,KN) <= RUPMLIM     )) THEN
      IST    = NINT(PVALUES(ISTID ,KN))
    ENDIF

    IF(IBL /= NMDI.AND.IST /= NMDI)   THEN
      KSTID  = IBL*1000 + IST
      WRITE(CDSTID,'(3X,I5.5)') KSTID
    ELSE
      WRITE(NOUT,'(''0WARNING IN GETREPP'')')
      WRITE(NOUT,'('' BUFR ROCOB TEMP HAS'','' MISSING STATION ID'')')
      WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
      WRITE(NOUT,'('' LON.= '',F10.2)') PLON
    ENDIF
  ELSE
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',&
     &'' FOR ROCOB TEMP OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')
  ENDIF
ENDIF

!*          2.3.6       AIREP

IF(KBOBTYP == NBOTAIRE)                  THEN
  IF(ISTID /= NMDI)                        THEN
    IF(.NOT.(PVALUES(ISTID,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTID,KN) <= RUPMLIM     )) THEN
      ICHAR = NINT(PVALUES(ISTID,KN))
      ILEN  = MOD(ICHAR,1000)
      IPOS  = ICHAR/1000

      CLBLANK='        '
      IF(ILEN < 8)                                THEN
        ILM=8-ILEN
        CLSTID1=CLBLANK(1:ILM) // CDVALS(ISTID,KN)(1:ILEN)
      ELSE
        CLSTID1=CDVALS(ISTID,KN)(1:8)
      ENDIF

      IBL=INDEX(CLSTID1,' ')
      IF(IBL > 1.AND.IBL <= 8)                 THEN
        ILN1=9-IBL
        ILN2=IBL-1
        CLSTID2=CLBLANK(1:ILN1) // CLSTID1(1:ILN2)
      ELSE
        CLSTID2=CLSTID1
      ENDIF
      CDSTID = CLSTID2
      KSTID  = 0
    ELSE
      WRITE(NOUT,'(''0WARNING IN GETREPP'')')
      WRITE(NOUT,'('' BUFR AIREP HAS'','' MISSING STATION ID'')')
      WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
      WRITE(NOUT,'('' LON.= '',F10.2)') PLON
    ENDIF
  ENDIF
ENDIF

!*          2.3.7       SATOB

IF(KBOBTYP == NBOTSATO)                      THEN
  IF(ISTID /= NMDI)                            THEN
    IF(.NOT.(PVALUES(ISTID,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTID,KN) <= RUPMLIM     )) THEN
      KSTID=NINT(PVALUES(ISTID,KN))
      WRITE(CDSTID,'(5X,I3.3)') KSTID
    ELSE
      WRITE(NOUT,'(''0WARNING IN GETREPP'')')
      WRITE(NOUT,'('' BUFR SATOB HAS'','' MISSING STATION ID'')')
      WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
      WRITE(NOUT,'('' LON.= '',F10.2)') PLON
    ENDIF
  ENDIF
ENDIF

!*          2.3.9       PAOB

IF(KBOBTYP == NBOTPAOB)                      THEN
  KSTID  = 0
  CDSTID = '    PAOB'
ENDIF

!*          2.3.10      SCATERROMETER

IF(KBOBTYP == NBOTERS1)                      THEN
  IF(ISTID /= NMDI)                            THEN
    IF(.NOT.(PVALUES(ISTID,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTID,KN) <= RUPMLIM     )) THEN
      KSTID=NINT(PVALUES(ISTID,KN))
      WRITE(CDSTID,'(3X,I5.5)') KSTID
    ELSE
      WRITE(NOUT,'(''0WARNING IN GETREPP'')')
      WRITE(NOUT,'('' BUFR SCATERROMETER HAS'','' MISSING STATION ID'')')
      WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
      WRITE(NOUT,'('' LON.= '',F10.2)') PLON
    ENDIF
  ENDIF
ENDIF

!*          2.3.11      SATELLITE SOUNDING

IF(KBOBTYP == NBOTSATS)                      THEN
  IF(ISTID /= NMDI)                            THEN
    IF(.NOT.(PVALUES(ISTID,KN) >= RDWMLIM.AND.&
     &PVALUES(ISTID,KN) <= RUPMLIM     )) THEN
      KSTID=NINT(PVALUES(ISTID,KN))
      WRITE(CDSTID,'(I8)') KSTID
    ELSE
      WRITE(NOUT,'(''0WARNING IN GETREPP'')')
      WRITE(NOUT,'('' BUFR SATELLITE SOUNDING HAS'',&
       &'' MISSING STATION ID'')')
      WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
      WRITE(NOUT,'('' LON.= '',F10.2)') PLON
    ENDIF

!*          2.3.11.1    ABORT IT

  ELSE
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',&
     &'' FOR SATELLITE SOUNDING OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')
  ENDIF
ENDIF

!*          2.4         STATION ALTITUDE

IALT  = NBALTPOS(KBCDSQNO,KBOTSQNO)
PALT  = RMDI
IF(IALT /= NMDI)                     THEN
  IF(.NOT.(PVALUES(IALT,KN) >= RDWMLIM.AND.&
   &PVALUES(IALT,KN) <= RUPMLIM     )) THEN
    PALT  = PVALUES(IALT,KN)
    IF(CDSTID == '   89606') PALT = 3488._JPRB   ! CORRECT VOSTOK ALTITUDE
  ENDIF

!*          2.4.1       IF SEA SURFACE SET IT TO 0

ELSEIF(KBOBTYP == NBOTSSUR)                      THEN
  PALT  = _ZERO_

!*          2.4.2       IF LAND SURFACE ABORT IT

ELSEIF(KBOBTYP == NBOTLSUR)                      THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
  WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',&
   &'' FOR LAND SURFACE OBS.'')')
  CALL ABOR1('SUBROUTINE GETREPP')

!*          2.4.3       IF UPPERAIR SEE IF SEA OR LAND

ELSEIF(KBOBTYP == NBOTUPAS)                      THEN

!*          2.4.3.1     IF LAND PILOT ABORT IT

  IF(KBCDTYP == NBUSSTPI)                      THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',&
     &'' FOR LAND UPPERAIR OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')

!*          2.4.3.2     IF SEA PILOT SET IT TO 0

  ELSEIF(KBCDTYP == NBUSSTPS)                  THEN
    PALT  = _ZERO_

!*          2.4.3.3     IF LAND TEMP ABORT IT

  ELSEIF(KBCDTYP == NBUSSTTE)                  THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',&
     &'' FOR LAND TEMP OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')

!*          2.4.3.4     IF SHIP/DROP/MOBILE TEMP ABORT IT

  ELSEIF(KBCDTYP == NBUSSTTS.OR.&
   &KBCDTYP == NBUSSTTD.OR.&
   &KBCDTYP == NBUSSTTM    )              THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',&
     &'' FOR SHIP/DROP/MOBILE TEMP OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')

!*          2.4.3.5     IF ROCOB TEMP SET IT TO 0

  ELSEIF(KBCDTYP == NBUSSTTR)                  THEN
    PALT  = _ZERO_
  ENDIF

!*          2.4.4       IF SATELLITE SOUDING SEE IF HIGH RES. TOVS

ELSEIF(KBOBTYP == NBOTLSUR)                      THEN

!*          2.4.4.1     IF HIGH RES. TOVS ABORT IT

  IF(KBCDTYP == NBSSTHT1.OR.&
   &KBCDTYP == NBSSTHT2.OR.  &
   &KBCDTYP == NBSSTHT3    )                       THEN  
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
    WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',&
     &'' FOR HIGH RES. TOVS OBS.'')')
    CALL ABOR1('SUBROUTINE GETREPP')
  ENDIF
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE GETREPP
