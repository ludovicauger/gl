      SUBROUTINE GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KN,PVALUES,CDVALS,KDIM1,KDIM2,
     &                   KY,KM,KD,KH,KMIN,KS,CDSTID,KSTID,
     &                   PLAT,PLON,PALT                    )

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


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBYEAPOS ,NBMONPOS ,NBDAYPOS ,NBHOUPOS ,
     &            NBMINPOS ,NBSECPOS ,NBLATPOS ,NBLONPOS ,NBALTPOS ,
     &            NBSIDPOS ,NBWBLPOS
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBSSSTD1 ,NBOTUPAS ,
     &            NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,NBUSSTTS ,NBUSSTTD ,
     &            NBUSSTTM ,NBUSSTTE ,NBOTSATS ,NBSSTHT1 ,NBSSTHT2 ,
     &            NBSSTHT3 ,NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB ,
     &            NBUSSTTR
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC
      USE YOMLIM   , ONLY : RLON360  ,RLON0
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDSTID

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

      REAL
     & PVALUES(KDIM1,KDIM2) 

!-----------------------------------------------------------------------

#include "stmfun.h"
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
      IF(ILATB.EQ.NMDI)                      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' STATION LAT. POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      PLAT  = RMDI
      IF(.NOT.(PVALUES(ILATB,KN).GE.RDWMLIM.AND.
     &         PVALUES(ILATB,KN).LE.RUPMLIM     )) THEN
        PLAT  = PVALUES(ILATB,KN)
      ENDIF

!*          2.1.2       LONGITUDE

      ILONB = NBLONPOS(KBCDSQNO,KBOTSQNO)
      IF(ILONB.EQ.NMDI)                      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' STATION LON. POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      PLON  = RMDI
      IF(.NOT.(PVALUES(ILONB,KN).GE.RDWMLIM.AND.
     &         PVALUES(ILONB,KN).LE.RUPMLIM     )) THEN
        PLON  = PVALUES(ILONB,KN)
        IF(PLON.EQ.RLON360) PLON=RLON0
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

      IF(IYEAR.EQ.NMDI)                      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' YEAR POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      KY  = NMDI
      IF(.NOT.(PVALUES(IYEAR,KN).GE.RDWMLIM.AND.
     &         PVALUES(IYEAR,KN).LE.RUPMLIM     )) THEN
        KY  = NINT(PVALUES(IYEAR,KN))
!       KY  = MOD(KY,100)
        IF(KY.LT.1000)     THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' YEAR NOT 4 DIGIT NUMBER'')')
          WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
          WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
          CALL ENDRUN
        ENDIF
      ENDIF

!*          2.2.2       MONTH

      IF(IMONTH.EQ.NMDI)                     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' MONTH POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      KM  = NMDI
      IF(.NOT.(PVALUES(IMONTH,KN).GE.RDWMLIM.AND.
     &         PVALUES(IMONTH,KN).LE.RUPMLIM     )) THEN
        KM  = NINT(PVALUES(IMONTH,KN))
      ENDIF

!*          2.2.3       DAY

      IF(IDAY  .EQ.NMDI)                     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' DAY POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      KD  = NMDI
      IF(.NOT.(PVALUES(IDAY,KN).GE.RDWMLIM.AND.
     &         PVALUES(IDAY,KN).LE.RUPMLIM     )) THEN
        KD  = NINT(PVALUES(IDAY,KN))
      ENDIF


!*          2.2.4       HOUR

      IF(IHOUR .EQ.NMDI)                     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' HOUR POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      KH  = NMDI
      IF(.NOT.(PVALUES(IHOUR,KN).GE.RDWMLIM.AND.
     &         PVALUES(IHOUR,KN).LE.RUPMLIM     )) THEN
        KH  = NINT(PVALUES(IHOUR,KN))
      ENDIF

!*          2.2.5       MINUTE

      IF(IMIN  .EQ.NMDI)                     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' MINUTE POSITION NOT DEFINED FOR:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' BUFR SUB TYPE :'',I10)') KBCDTYP
        CALL ENDRUN
      ENDIF
      KMIN= NMDI
      IF(.NOT.(PVALUES(IMIN,KN).GE.RDWMLIM.AND.
     &         PVALUES(IMIN,KN).LE.RUPMLIM     )) THEN
        KMIN= NINT(PVALUES(IMIN,KN))
      ENDIF

!*          2.2.6       SECONDE (IN SOME OBS. TYPES IT DOES NOT
!                       EXIST)

      KS  = NMDI
      IF(ISEC.NE.NMDI)                    THEN
        IF(.NOT.(PVALUES(ISEC,KN).GE.RDWMLIM.AND.
     &   PVALUES(ISEC,KN).LE.RUPMLIM     )) THEN
          KS  = NINT(PVALUES(ISEC,KN))
        ENDIF
      ENDIF

!*          2.3         STATION ID

      ISTWBL= NBWBLPOS(KBCDSQNO,KBOTSQNO)
      ISTID = NBSIDPOS(KBCDSQNO,KBOTSQNO)
      CDSTID = '        '

!*          2.3.1       LAND SURFACE OBS.

      IF(KBOBTYP.EQ.NBOTLSUR)                      THEN  
        IF(ISTID .NE.NMDI.AND.
     &   ISTWBL.NE.NMDI     )                      THEN
!
          IBL=NMDI
          IF(.NOT.(PVALUES(ISTWBL,KN).GE.RDWMLIM.AND.
     &     PVALUES(ISTWBL,KN).LE.RUPMLIM     )) THEN
            IBL    = NINT(PVALUES(ISTWBL,KN))
          ENDIF
!
          IST=NMDI
          IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &     PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
            IST    = NINT(PVALUES(ISTID ,KN))
          ENDIF
!
          IF(IBL.NE.NMDI.AND.IST.NE.NMDI)   THEN
             KSTID  = IBL*1000 + IST
             WRITE(CDSTID,'(3X,I5.5)') KSTID
          ELSE
             WRITE(NOUT,'(''0WARNING IN GETREPP'')')
             WRITE(NOUT,'('' BUFR LAND SURFACE OBS. HAS'',
     &                    '' MISSING STATION ID'')')
             WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
             WRITE(NOUT,'('' LON.= '',F10.2)') PLON
          ENDIF
        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',
     &     '' FOR LAND SURFACE OBS.'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          2.3.2       SEA SURFACE OBS.

      IF(KBOBTYP.EQ.NBOTSSUR)                      THEN  

!*          2.3.2.1     DRIBUS

        IF(KBCDTYP.EQ.NBSSSTD1)                      THEN 
          IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID,KN).LE.RUPMLIM     )) THEN
              KSTID=NINT(PVALUES(ISTID,KN))
              WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0WARNING IN GETREPP'')')
               WRITE(NOUT,'('' BUFR DRIBU HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ENDIF

!*          2.3.2.2     SHIPS

        ELSE  
          IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              ICHAR=NINT(PVALUES(ISTID,KN))
              ILEN=MOD(ICHAR,1000)
              IPOS=ICHAR/1000
!
              IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
              IF(IBL.GT.1.AND.IBL.LE.8) THEN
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
               WRITE(NOUT,'('' BUFR SHIP HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*          2.3.3       UPPERAIR SOUNDINGS

      IF(KBOBTYP.EQ.NBOTUPAS)                  THEN  

!*          2.3.3.1     LAND PILOT

        IF(KBCDTYP.EQ.NBUSSTPI)                  THEN  
          IF(ISTID .NE.NMDI.AND.
     &     ISTWBL.NE.NMDI     )                      THEN
            IBL=NMDI
            IF(.NOT.(PVALUES(ISTWBL,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTWBL,KN).LE.RUPMLIM     )) THEN
              IBL    = NINT(PVALUES(ISTWBL,KN))
            ENDIF
!
            IST=NMDI
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              IST    = NINT(PVALUES(ISTID ,KN))
            ENDIF
!
            IF(IBL.NE.NMDI.AND.IST.NE.NMDI)   THEN
              KSTID  = IBL*1000 + IST
              WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0WARNING IN GETREPP'')')
               WRITE(NOUT,'('' BUFR LAND PILOT HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',
     &       '' FOR LAND PILOT OBS.'')')
            CALL ENDRUN
          ENDIF

!*          2.3.3.2     SHIP PILOT

        ELSEIF(KBCDTYP.EQ.NBUSSTPS)             THEN  
          IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              ICHAR=NINT(PVALUES(ISTID,KN))
              ILEN =MOD(ICHAR,1000)
              IPOS =ICHAR/1000

              IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
              IF(IBL.GT.1.AND.IBL.LE.8) THEN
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
               WRITE(NOUT,'('' BUFR SHIP PILOT HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ENDIF

!*          2.3.3.3     WIND PROFILER

        ELSEIF(KBCDTYP.EQ.NBUSSTWP)             THEN  
          IF(ISTID .NE.NMDI.AND.
     &     ISTWBL.NE.NMDI     )                      THEN
!
            IBL=NMDI
            IF(.NOT.(PVALUES(ISTWBL,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTWBL,KN).LE.RUPMLIM     )) THEN
              IBL    = NINT(PVALUES(ISTWBL,KN))
            ENDIF
!
            IST=NMDI
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              IST    = NINT(PVALUES(ISTID ,KN))
            ENDIF
!
            IF(IBL.NE.NMDI.AND.IST.NE.NMDI)   THEN
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0WARNING IN GETREPP'')')
               WRITE(NOUT,'('' BUFR WIND PROFILER HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',
     &       '' FOR WIND PROFILER OBS.'')')
            CALL ENDRUN
          ENDIF

!*          2.3.3.4     LAND TEMP

        ELSEIF(KBCDTYP.EQ.NBUSSTTE)             THEN  
          IF(ISTID .NE.NMDI.AND.
     &     ISTWBL.NE.NMDI     )                      THEN
!
            IBL=NMDI
            IF(.NOT.(PVALUES(ISTWBL,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTWBL,KN).LE.RUPMLIM     )) THEN
              IBL    = NINT(PVALUES(ISTWBL,KN))
            ENDIF
!
            IST=NMDI
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              IST    = NINT(PVALUES(ISTID ,KN))
            ENDIF
!
            IF(IBL.NE.NMDI.AND.IST.NE.NMDI)   THEN
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0WARNING IN GETREPP'')')
               WRITE(NOUT,'('' BUFR LAND TEMP HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',
     &       '' FOR LAND TEMP OBS.'')')
            CALL ENDRUN
          ENDIF

!*          2.3.3.5     SHIP TEMP

        ELSEIF(KBCDTYP.EQ.NBUSSTTS)             THEN  
          IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              ICHAR=NINT(PVALUES(ISTID,KN))
              ILEN =MOD(ICHAR,1000)
              IPOS =ICHAR/1000

              IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
              IF(IBL.GT.1.AND.IBL.LE.8) THEN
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
               WRITE(NOUT,'('' BUFR SHIP TEMP HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ENDIF

!*          2.3.3.6     DROP TEMP

        ELSEIF(KBCDTYP.EQ.NBUSSTTD)             THEN  
          IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              ICHAR=NINT(PVALUES(ISTID,KN))
              ILEN =MOD(ICHAR,1000)
              IPOS =ICHAR/1000

              IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
              IF(IBL.GT.1.AND.IBL.LE.8) THEN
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
               WRITE(NOUT,'('' BUFR DROP TEMP HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ENDIF

!*          2.3.3.7     MOBILE TEMP

        ELSEIF(KBCDTYP.EQ.NBUSSTTM)             THEN  
          IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              ICHAR=NINT(PVALUES(ISTID,KN))
              ILEN =MOD(ICHAR,1000)
              IPOS =ICHAR/1000

              IBL=INDEX(CDVALS(ISTID,KN)(1:ILEN),' ')
              IF(IBL.GT.1.AND.IBL.LE.8) THEN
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
               WRITE(NOUT,'('' BUFR MOBILE TEMP HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ENDIF
        ENDIF

!*          2.3.3.8     ROCOB TEMP

        ELSEIF(KBCDTYP.EQ.NBUSSTTR)             THEN  
          IF(ISTID .NE.NMDI.AND.
     &     ISTWBL.NE.NMDI     )                      THEN
!
            IBL=NMDI
            IF(.NOT.(PVALUES(ISTWBL,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTWBL,KN).LE.RUPMLIM     )) THEN
              IBL    = NINT(PVALUES(ISTWBL,KN))
            ENDIF
!
            IST=NMDI
            IF(.NOT.(PVALUES(ISTID ,KN).GE.RDWMLIM.AND.
     &       PVALUES(ISTID ,KN).LE.RUPMLIM     )) THEN
              IST    = NINT(PVALUES(ISTID ,KN))
            ENDIF
!
            IF(IBL.NE.NMDI.AND.IST.NE.NMDI)   THEN
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0WARNING IN GETREPP'')')
               WRITE(NOUT,'('' BUFR ROCOB TEMP HAS'',
     &                      '' MISSING STATION ID'')')
               WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
               WRITE(NOUT,'('' LON.= '',F10.2)') PLON
            ENDIF
          ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',
     &       '' FOR ROCOB TEMP OBS.'')')
            CALL ENDRUN
          ENDIF
      ENDIF

!*          2.3.6       AIREP

      IF(KBOBTYP.EQ.NBOTAIRE)                  THEN  
        IF(ISTID.NE.NMDI)                        THEN
          IF(.NOT.(PVALUES(ISTID,KN).GE.RDWMLIM.AND.
     &     PVALUES(ISTID,KN).LE.RUPMLIM     )) THEN
            ICHAR = NINT(PVALUES(ISTID,KN))
            ILEN  = MOD(ICHAR,1000)
            IPOS  = ICHAR/1000

            CLBLANK='        '
            IF(ILEN.LT.8)                                THEN
              ILM=8-ILEN
              CLSTID1=CLBLANK(1:ILM) // CDVALS(ISTID,KN)(1:ILEN)
            ELSE
              CLSTID1=CDVALS(ISTID,KN)(1:8)
            ENDIF

            IBL=INDEX(CLSTID1,' ')
            IF(IBL.GT.1.AND.IBL.LE.8)                 THEN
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
            WRITE(NOUT,'('' BUFR AIREP HAS'',
     &                   '' MISSING STATION ID'')')
            WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
            WRITE(NOUT,'('' LON.= '',F10.2)') PLON
          ENDIF
        ENDIF
      ENDIF

!*          2.3.7       SATOB

      IF(KBOBTYP.EQ.NBOTSATO)                      THEN  
        IF(ISTID.NE.NMDI)                            THEN
          IF(.NOT.(PVALUES(ISTID,KN).GE.RDWMLIM.AND.
     &     PVALUES(ISTID,KN).LE.RUPMLIM     )) THEN
            KSTID=NINT(PVALUES(ISTID,KN))
            WRITE(CDSTID,'(5X,I3.3)') KSTID
          ELSE
            WRITE(NOUT,'(''0WARNING IN GETREPP'')')
            WRITE(NOUT,'('' BUFR SATOB HAS'',
     &                   '' MISSING STATION ID'')')
            WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
            WRITE(NOUT,'('' LON.= '',F10.2)') PLON
          ENDIF
        ENDIF
      ENDIF

!*          2.3.9       PAOB

      IF(KBOBTYP.EQ.NBOTPAOB)                      THEN  
        KSTID  = 0
        CDSTID = '    PAOB'
      ENDIF

!*          2.3.10      SCATERROMETER

      IF(KBOBTYP.EQ.NBOTERS1)                      THEN
        IF(ISTID.NE.NMDI)                            THEN
          IF(.NOT.(PVALUES(ISTID,KN).GE.RDWMLIM.AND.
     &     PVALUES(ISTID,KN).LE.RUPMLIM     )) THEN
            KSTID=NINT(PVALUES(ISTID,KN))
            WRITE(CDSTID,'(3X,I5.5)') KSTID
          ELSE
            WRITE(NOUT,'(''0WARNING IN GETREPP'')')
            WRITE(NOUT,'('' BUFR SCATERROMETER HAS'',
     &                   '' MISSING STATION ID'')')
            WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
            WRITE(NOUT,'('' LON.= '',F10.2)') PLON
          ENDIF
        ENDIF
      ENDIF

!*          2.3.11      SATELLITE SOUNDING

      IF(KBOBTYP.EQ.NBOTSATS)                      THEN
        IF(ISTID.NE.NMDI)                            THEN
          IF(.NOT.(PVALUES(ISTID,KN).GE.RDWMLIM.AND.
     &     PVALUES(ISTID,KN).LE.RUPMLIM     )) THEN
            KSTID=NINT(PVALUES(ISTID,KN))
            WRITE(CDSTID,'(I8)') KSTID
          ELSE
            WRITE(NOUT,'(''0WARNING IN GETREPP'')')
            WRITE(NOUT,'('' BUFR SATELLITE SOUNDING HAS'',
     &                   '' MISSING STATION ID'')')
            WRITE(NOUT,'('' LAT.= '',F10.2)') PLAT
            WRITE(NOUT,'('' LON.= '',F10.2)') PLON
          ENDIF

!*          2.3.11.1    ABORT IT

        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED'',
     &     '' FOR SATELLITE SOUNDING OBS.'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          2.4         STATION ALTITUDE

      IALT  = NBALTPOS(KBCDSQNO,KBOTSQNO)
      PALT  = RMDI
      IF(IALT.NE.NMDI)                     THEN
        IF(.NOT.(PVALUES(IALT,KN).GE.RDWMLIM.AND.
     &   PVALUES(IALT,KN).LE.RUPMLIM     )) THEN
          PALT  = PVALUES(IALT,KN)
        ENDIF

!*          2.4.1       IF SEA SURFACE SET IT TO 0.

      ELSEIF(KBOBTYP.EQ.NBOTSSUR)                      THEN
        PALT  = 0.

!*          2.4.2       IF LAND SURFACE ABORT IT

      ELSEIF(KBOBTYP.EQ.NBOTLSUR)                      THEN  
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
        WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',
     &   '' FOR LAND SURFACE OBS.'')')
        CALL ENDRUN

!*          2.4.3       IF UPPERAIR SEE IF SEE OR LAND

      ELSEIF(KBOBTYP.EQ.NBOTUPAS)                      THEN  

!*          2.4.3.1     IF LAND PILOT ABORT IT

        IF(KBCDTYP.EQ.NBUSSTPI)                      THEN  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',
     &     '' FOR LAND UPPERAIR OBS.'')')
          CALL ENDRUN

!*          2.4.3.2     IF PILOT SET IT TO 0

        ELSEIF(KBCDTYP.EQ.NBUSSTPS)                  THEN  
          PALT  = 0.

!*          2.4.3.3     IF LAND TEMP ABORT IT

        ELSEIF(KBCDTYP.EQ.NBUSSTTE)                  THEN  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',
     &     '' FOR LAND TEMP OBS.'')')
          CALL ENDRUN

!*          2.4.3.4     IF SHIP/DROP/MOBILE TEMP ABORT IT

        ELSEIF(KBCDTYP.EQ.NBUSSTTS.OR.
     &   KBCDTYP.EQ.NBUSSTTD.OR.
     &   KBCDTYP.EQ.NBUSSTTM    )              THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',
     &     '' FOR SHIP/DROP/MOBILE TEMP OBS.'')')
          CALL ENDRUN

!*          2.4.3.5     IF ROCOB TEMP SET IT TO 0

        ELSEIF(KBCDTYP.EQ.NBUSSTTR)                  THEN  
          PALT  = 0.
        ENDIF

!*          2.4.4       IF SATELLITE SOUDING SEE IF HIGH RES. TOVS

      ELSEIF(KBOBTYP.EQ.NBOTLSUR)                      THEN  

!*          2.4.4.1     IF HIGH RES. TOVS ABORT IT

        IF(KBCDTYP.EQ.NBSSTHT1.OR.
     &   KBCDTYP.EQ.NBSSTHT2.OR.  
     &   KBCDTYP.EQ.NBSSTHT3    )                       THEN  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
          WRITE(NOUT,'('' ALTITUDE POSITION NOT DEFINED'',
     &     '' FOR HIGH RES. TOVS OBS.'')')
          CALL ENDRUN
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE GETREPP
