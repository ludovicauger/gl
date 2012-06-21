      SUBROUTINE SIMSYIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   PSIMREP,KSIMREP,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SIMSYIN - PROCESS INPUT SIMULATED SYNOP OBS.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT INPUT SIMULATED SYNOP OBS.

!**   INTERFACE
!     ---------

!        CALL SIMSYIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                     PSIMREP,KSIMREP,
!                     LDMESAGE,LDTAKEN,
!                     PREPORT,KREPORT,KREPLEN,KREPSQN,
!                     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                       KBODYETL )
!     WHERE:
!            KCOBTYP = SIM./CMA OBS. TYPE
!            KCCDTYP = SIM./CMA CODE TYPE
!            KCOTSQNO= SIM./CMA OBS. TYPE SQ. NO.
!            KCCDSQNO= SIM./CMA CODE TYPE SQ. NO.
!            PSIMREP = SIM. OBS. REPORT
!            KSIMREP = SIM. OBS. REPORT
!            LDMESAGE= OUTPUT MESSAGE SWITCH
!            LDTAKEN = SIM. OBS. REPORT TAKEN (CMA REPORT CREATED)
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            KREPLEN = CMA REPORT LENGTH
!            KREPSQN = CMA REPORT SEQUENCE NO.
!            PHEADER = CMA REPORT HEADER
!            KHEADER = CMA REPORT HEADER
!            KHEADERL= CMA HEADER LENGTH
!            KHEADFL = CMA HEADER FIXED PART LENGTH
!            KHEADOL = CMA HEADER OPTIONAL PART LENGTH
!            PBODYE  = CMA REPORT BODY ENTRY
!            KBODYE  = CMA REPORT BODY ENTRY
!            KBODYEL = CMA BODY ENTRY LENGTH
!            KBODYEFL= CMA BODY ENTRY FIXED PART LENGTH
!            KBODYERL= CMA BODY ENTRY RUN DEPAENDENT PART LENGTH
!            KBODYETL= CMA BODY ENTRY TYPE DEPAENDENT PART LENGTH

!        SIMSYIN IS CALLED BY SUBROUTINE SCANSIM

!     METHOD
!     ------

!        THE CMA SYNOP RECORD IS BUILT UP FROM THE INPUT SIM. OBS.
!     ARRAY.

!     EXTERNALS
!     ---------

!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        SYNOPOHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        SYNOPBE  - CREATE A CMA SYNOP REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMSIM   , ONLY : NMXSRL
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSILAT   ,NSILON   ,NSIALT   ,
     &            NSIDAT   ,NSITIM   ,NSIPPP   ,NSIUVL   ,NSIUER   ,
     &            NSIVVL   ,NSIVER   ,NSIHVL   ,NSIHER   ,NSITVL   ,
     &            NSITER   ,NSITDVL  ,NSITDER
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RPAPM    ,RKELVN   ,
     &            RTT      ,R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RTWAT    ,RTICE    ,RMDI     ,RMDISIM  ,
     &            EPSMAC   ,RREDPEW1 ,RNLATLIM ,RSLATLIM ,RWLONLIM ,
     &            RELONLIM
      USE YOMNMCOD , ONLY : NPRESCD  ,NPRESVC  ,NHEIGVC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMMKCMA , ONLY : LTENDCOR ,LERRPERS ,NMKCMVSE
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
      USE YOMOERR  , ONLY : RHERRY   ,RHERR2   ,RHERR3
      USE YOMLIM   , ONLY : RRHLIM   ,RRHTLIM
      USE YOMERR   , ONLY : LRHERRMO
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PSIMREP(NMXSRL     )

     & ,PREPORT(NMXCRL     ) , PHEADER(NMXHEL     ) , PBODYE(NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KSIMREP(NMXSRL     )

     & ,KREPORT(NMXCRL     ) , KHEADER(NMXHEL     ) , KBODYE(NMXBEL)

     & ,ISTIDST(          8)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

!*
!-----------------------------------------------------------------------

!        1.             GENERAL OBSERVATION INFO.
!                       -------------------------


!*          1.1         GET OBS. PARAMETERS FROM "HEADER"

      ZLAT   = RMDI
      ZLON   = RMDI
      ZALT   = RMDI
      IYEAR  = NMDI
      IMONTH = NMDI
      IDAY   = NMDI
      IHOUR  = NMDI
      IMIN   = NMDI
      ISEC   = NMDI
      CLSTID = 'SIM SYNO'
      ISTID  = 0

      IF(PSIMREP(NSILAT).NE.RMDISIM)      THEN
        ZLAT   = PSIMREP(NSILAT)
      ENDIF
      IF(PSIMREP(NSILON).NE.RMDISIM)      THEN
        ZLON   = PSIMREP(NSILON)
      ENDIF

      IF(PSIMREP(NSIALT).NE.RMDISIM)      THEN
        ZALT   = PSIMREP(NSIALT)
      ENDIF

      IF(PSIMREP(NSIDAT).NE.RMDISIM)      THEN
        IYEAR  =  NINT(PSIMREP(NSIDAT)) / 10000
        IYEAR  =  MOD(IYEAR,100)
        IMONTH = (NINT(PSIMREP(NSIDAT))/  100)       -
     &   (NINT(PSIMREP(NSIDAT))/10000)*100
        IDAY   =  NINT(PSIMREP(NSIDAT))              -
     &   (NINT(PSIMREP(NSIDAT))/  100)*  100
      ENDIF
      IF(PSIMREP(NSITIM).NE.RMDISIM)      THEN
        IHOUR  = NINT(PSIMREP(NSITIM)) / 10000
        IMIN   = (NINT(PSIMREP(NSITIM))/  100)       -
     &   (NINT(PSIMREP(NSITIM))/10000)*100
        ISEC   =  NINT(PSIMREP(NSITIM))              -
     &   (NINT(PSIMREP(NSITIM))/  100)*  100
      ENDIF

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

      IF(ZLAT  .EQ.RMDI.OR.
     &   ZLON  .EQ.RMDI    )                 THEN
        WRITE(NOUT,'(''0SIMSYIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0SIMSYIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SIMSYIN; LON. VALUE OUT OF RANGE:'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM.: '',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM.: '',F10.2)') RELONLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDI.OR.
     &   IMONTH.EQ.NMDI.OR.
     &   IDAY  .EQ.NMDI.OR.
     &   IHOUR .EQ.NMDI.OR.
     &   IMIN  .EQ.NMDI.OR.
     &   ISEC  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0SIMSYIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' BUFR YEAR   : '',I10)')   IYEAR
        WRITE(NOUT,'('' BUFR MONTH  : '',I10)')   IMONTH
        WRITE(NOUT,'('' BUFR DAY    : '',I10)')   IDAY
        WRITE(NOUT,'('' BUFR HOUR   : '',I10)')   IHOUR
        WRITE(NOUT,'('' BUFR MINUTE : '',I10)')   IMIN
        WRITE(NOUT,'('' BUFR SECONDE: '',I10)')   ISEC
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.3       SYNOPTIC DATE/TIME AND EXACT TIME

      IOBDATE = 0
      IOBTIME = 0
      CALL OBSDTTM(IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,
     &             IOBDATE,IOBTIME)

!*          1.1.4       TIME DIFFERENCE; IF 3D VAR CHECK IF TIME
!                       DIFFERENCE WITHIN DATA TIME WINDOW

      ITMO100 = IOBTIME / 100
      ZTIMDIF = 0.
      CALL TIMDIF(IOBDATE,ITMO100,ZTIMDIF)

      ZLEFTTM = REAL(NTBMAR)
      ZRIGHTM = REAL(NTFMAR)
      IF(ZTIMDIF.LT.ZLEFTTM.OR.
     &   ZTIMDIF.GT.ZRIGHTM    )      THEN
        WRITE(NOUT,'(''0SIMSYIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.5       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.6       GET ?


!*          1.2         REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)

      IDTFLG = 0
      ITMFLG = 0
      ILTFLG = 0
      ILNFLG = 0
      IALFLG = 0
!*
!-----------------------------------------------------------------------

!        2.             OBSERVATION VARIABLES AND THEIR FLAGS
!                       -------------------------------------

      IPOS    = NSIMHEL

!*          2.1         PRESSURE/PRESSURE TENDENCY AND THEIR FLAGS


!*          2.1.1       PRESSURE AND ITS FLAGS

      ZPRES   = RMDI
      IPFLG   = 0
      IPRESCD = NMDI
      IF(PSIMREP(IPOS+NSIPPP ).NE.RMDISIM)   THEN
        ZPRES  = PSIMREP(IPOS+NSIPPP )
      ENDIF

!*          2.1.3       PRESSURE TENDENCY AND ITS FLAGS

      ZPREST  = RMDI
      IPTFLG  = 0

!*          2.2         WIND COMPONENTS

      ZUSIM   = RMDI
      ZVSIM   = RMDI
      IUUFLG  = 0
      IVVFLG  = 0
      ZUSERR  = RMDI
      ZVSERR  = RMDI
      IF(PSIMREP(IPOS+NSIUVL ).NE.RMDISIM)   THEN
        ZUSIM  = PSIMREP(IPOS+NSIUVL )
      ENDIF
      IF(PSIMREP(IPOS+NSIVVL ).NE.RMDISIM)   THEN
        ZVSIM  = PSIMREP(IPOS+NSIVVL )
      ENDIF
      IF(PSIMREP(IPOS+NSIUER ).NE.RMDISIM)   THEN
        ZUSERR = PSIMREP(IPOS+NSIUER )
      ENDIF
      IF(PSIMREP(IPOS+NSIVER ).NE.RMDISIM)   THEN
        ZVSERR = PSIMREP(IPOS+NSIVER )
      ENDIF

!*          2.3         AIR TEMPERATURE

      ZTEMP   = RMDI
      ITEMFLG = 0
      ZTEMPER = RMDI
      IF(PSIMREP(IPOS+NSITVL ).NE.RMDISIM)   THEN
        ZTEMP  = PSIMREP(IPOS+NSITVL )
      ENDIF
      IF(PSIMREP(IPOS+NSITER ).NE.RMDISIM)   THEN
        ZTEMPER= PSIMREP(IPOS+NSITER )
      ENDIF

!*          2.4         SURFACE TEMPERATURE

      ZSTEMP  = RMDI
      ISTEMFLG= 0

!*          2.5         GET CLOUDS
!                       ZN  - TOTAL CLOUD COVER
!                       ZNH - AMOUNT OF LOWEST SIGNIFICANT CLOUD LAYER
!                       ZCL - LOW CLOUD TYPE (WMO CODE 0513)
!                       ZH  - HEIGHT ABOVE SURFACE OF BASE OF
!                             LOWEST CLOUD
!                       ZCM - MEDIUM CLOUD TYPE (WMO CODE 0515)
!                       ZCH - HIGH CLOUD TYPE (WMO CODE 0509)

      ZN      = RMDI
      ZNH     = RMDI
      ZCL     = RMDI
      ZH      = RMDI
      ZCM     = RMDI
      ZCH     = RMDI
      INFLG   = 0
      INHFLG  = 0
      ICLFLG  = 0
      IHFLG   = 0
      ICMFLG  = 0
      ICHFLG  = 0

!*          2.6         DEW POINT

      ZDEWP   = RMDI
      IDPFLG  = 0
      ZDEWPER = RMDI
      IF(PSIMREP(IPOS+NSITDVL).NE.RMDISIM)   THEN
        ZDEWP  = PSIMREP(IPOS+NSITDVL)
      ENDIF
      IF(PSIMREP(IPOS+NSITDER).NE.RMDISIM)   THEN
        ZDEWPER= PSIMREP(IPOS+NSITDER)
      ENDIF

!*          2.7         SNOW

      ZSNOW   = RMDI
      ISNFLG  = 0

!*          2.8         RAIN

      ZRAIN   = RMDI
      IRAFLG  = 0
      ZRAPR   = RMDI
      IRPFLG  = 0

!*          2.9         GEOPOTENTIAL

      ZGEOP   = RMDI
      IGFLG   = 0
      ZGEOPER = RMDI
      IF(PSIMREP(IPOS+NSIHVL ).NE.RMDISIM)   THEN
        ZGEOP  = PSIMREP(IPOS+NSIHVL )
      ENDIF
      IF(PSIMREP(IPOS+NSIHER ).NE.RMDISIM)   THEN
        ZGEOPER= PSIMREP(IPOS+NSIHER )
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             CMA OBSERVATION HEADER
!                       ----------------------


!*          3.0         STATISTICS

      KREPSQN = KREPSQN + 1

!*          3.1         GET THE REPORT'S HEADER WITH DEFAULT VALUES

      CALL GETHEAD(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KHEADER,PHEADER,KHEADFL ,KHEADOL ,KHEADERL)

!*          3.2         DEFINE FIXED HEADER PART PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          3.2.1       SET OBSERVATION CHARACTERISTICS
!                       (OBSERVATION CODE TYPE)

      IOBCHAR = 0
      CALL OBSCHAR('CODE TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,KCCDTYP)

!*          3.2.2       SET OBSERVATION CHARACTERISTICS
!                       (INSTRUMENT TYPE)


!*          3.2.2.1     SET INSTRUMENT SPECIFICATION AND FIND OUT
!                       INSTRUMENT TYPE

      INSSPEC = 0
      INSTYP  = 0
      IAIRFP  = NMDI
      ISCHAN  = NMDI
      ISINS   = NMDI
      ISDPT   = NMDI
      IBOBTYP = NMDI
      IBCDTYP = NMDI
      IBOTSQNO= NMDI
      IBCDSQNO= NMDI
      CALL OBINSSP(ZLAT,ZLON,
     &             KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &             ISTID,IAIRFP,ISCHAN,ISINS,ISDPT,
     &             INSSPEC,INSTYP)

!*          3.2.2.2     SET INSTRUMENT TYPE IN OBSERVATION
!                       CHARACTERISTICS 

      CALL OBSCHAR('INST TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,INSTYP)

!*          3.2.3       SET REPORT'S (RDB) FLAGS

      IOBSFL = 0
      CALL OBSFLG(ILTFLG,ILNFLG,IDTFLG,ITMFLG,IALFLG,
     &            IOBSFL                             )

!*          3.2.4       LAT/LON CONVERTION TO RADIANCE

      ZLATCM = ZLAT * RADIANS
      ZLONCM = ZLON * RADIANS

!*          3.3         FILL UP FIXED HEADER PART WITH AVAILABLE
!                       INFORMATIONS

      CALL FILFHDR(KHEADER          ,PHEADER          ,KHEADERL        ,
     &             KHEADER(NCMRLN  ),KHEADER(NCMIRLN ),
     &             KHEADER(NCMHLN  ),KHEADER(NCMIHLN ),
     &             KHEADER(NCMHFLN ),KHEADER(NCMFHILN),
     &             KHEADER(NCMFHCLN),KHEADER(NCMOHILN),
     &             KHEADER(NCMBLN  ),KHEADER(NCMBILN ),
     &             KHEADER(NCMBFL  ),KHEADER(NCMBFIL ),
     &             KHEADER(NCMBRL  ),KHEADER(NCMBRIL ),
     &             KHEADER(NCMBTL  ),KHEADER(NCMBTIL ),
     &             KREPSQN          ,KCOBTYP          ,IOBCHAR         ,
     &             ZLATCM           ,ZLONCM           ,ZALT            ,
     &             IOBDATE          ,IOBTIME          ,
     &             ISTIDST(       1),ISTIDST(       2),ISTIDST(      3),
     &             ISTIDST(       4),ISTIDST(       5),ISTIDST(      6),
     &             ISTIDST(       7),ISTIDST(       8),
     &             KHEADER(NCMNLV  ),
     &             IOBSFL           ,KHEADER(NCMRST  ),KHEADER(NCMREV1),
     &             PHEADER(NCMMOR  ),
     &             KHEADER(NCMBOX  ),
     &             PHEADER(NCMTLA  ),PHEADER(NCMTLO  )                 )

!*          3.4         DEFINE OPTIONAL PART HEADER PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          3.4.1       IN CASE OF SYNOP ONLY OPTIONAL INFO.
!                       IS INSTRUMENT SPECIFICATION (ALREADY FOUND)


!*          3.5         FILL UP OPTIONAL HEADER PART

      ZDUMMY = RMDI
      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL SYNOPOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &              KHEADER ,PHEADER         ,KHEADERL,
     &              INSSPEC ,KHEADER(IEV2WR )                  )

!*          3.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)
!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OTPUT TO CMA)
!                       -------------------------------

      INOBDYE = 0
      ZWEIGHT = 1.
      ZPREFL  = RMDI

!*          4.0         CHECK IF PRESSURE PRESENT; WIND AND
!                       TEMPERATURE BODIES ARE DONE ANYWAY BUT ASSIGN
!                       VERTICAL COOORDINATE AS HEIGHT

      IF(ZPRES.EQ.RMDI.AND.
     &   ZALT .EQ.RMDI     )      THEN
        WRITE(NOUT,'(''0SIMSYIN; PRESSURE AND'',
     &   '' STATITION HEIGHT ARE NOT AVAILABLE,'',
     &   '' HENCE BODY NOT CREATED'')')
        WRITE(NOUT,'('' LAT.   : '',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.   : '',F10.2)') ZLON
        GO TO 5
      ENDIF

      ZPRESUC = ZPRES
      ZPRESAU = ZPRES

!*          4.0.1       VERTICAL COORDINATE

      ZVERCO = ZPRES
      IVECFL = IPFLG
      IVERCO = NPRESVC

!*          4.1         PRESSURE TENDENCY CORRECTION

      IF(LTENDCOR)      THEN
        LLSHIP  = .FALSE.
        LLTEND  = .FALSE.
        LLSHIPC = .FALSE.

!*          4.1.1       SEE IF PRESSURE/HEIGHT PRESENT

        IF(ZPRES.EQ.RMDI)                           GO TO 420

!*          4.1.2       WIND COMPONENTS AND FLAGS

        ZUWIND  = RMDI
        IUWINDF = 0
        ZVWIND  = RMDI
        IVWINDF = 0

!*          4.1.3       SHIP COMPONENTS AND FLAGS

        ZSHPPU  = RMDI
        IUSHIPF = 0
        ZSHIPV  = RMDI
        IVSHIPF = 0

!*          4.1.4       DO CORRECTION

        IF(IPRESCD.EQ.NPRESCD( 1).OR.
     &   IPRESCD.EQ.NPRESCD( 2).OR.
     &   IPRESCD.EQ.NPRESCD( 5).OR.
     &   IPRESCD.EQ.NPRESCD( 6).OR.
     &   IPRESCD.EQ.NPRESCD( 7).OR.
     &   IPRESCD.EQ.NPRESCD( 8).OR.
     &   IPRESCD.EQ.NPRESCD( 9)    )          THEN  
          IF(ZPRES.NE.RMDI)                       THEN
            CALL PTENDCOR(LLSHIP,LLTEND,LLSHIPC,ZLAT,ZLON,ZTIMDIF,
     &       ZSHPPU,IUSHIPF,ZSHIPV,IVSHIPF,
     &       ZPRES,ZPREST,IPTFLG,
     &       ZUWIND,IUWINDF,ZVWIND,IVWINDF           )
            ZPRESAU = ZPRES
            ZVERCO  = ZPRES
          ENDIF
        ENDIF

!*          4.1.5       REDIFINE THE PERSISTENCE ERROR WEIGHT

        IF(LLTEND)      THEN
          ZWEIGHT = ZWEIGHT / RREDPEW1
        ENDIF
      ENDIF

!*          4.2         10m U COMPONENT

 420  CONTINUE
      ZU     = RMDI
      ZUPERR = RMDI
      ZUOERR = RMDI
      ZUFERR = RMDI
      IF(NMKCMVSE( 56,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 430  
      IF(ZUSIM.NE.RMDI)            THEN
        ZU     = ZUSIM
        IVFLG  = IUUFLG
        IVNM   = NVNUMB( 56)

!*          4.2.1       PERSISTENCE ERROR

        IF(LERRPERS)              THEN
          CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZUPERR)
        ENDIF
        IF(ZUPERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMSYIN; PERSISTENCE ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 430
        ENDIF

!*          4.2.2       OBSERVATION ERROR

        IF(ZUSERR.EQ.RMDI)        THEN
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &     ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZUOERR)
        ELSE
          ZUOERR = ZUSERR
        ENDIF
        IF(ZUOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMSYIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 430
        ENDIF

!*          4.2.3       FINAL OBSERVATION ERROR

        CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.2.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZU      ,
     &   ZUOERR  ,ZUPERR  ,ZUFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.3         10m V COMPONENT

 430  CONTINUE
      ZV     = RMDI
      ZVPERR = RMDI
      ZVOERR = RMDI
      ZVFERR = RMDI
      IF(NMKCMVSE( 57,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 440  
      IF(ZVSIM.NE.RMDI)           THEN
        ZV     = ZVSIM
        IVFLG  = IVVFLG
        IVNM   = NVNUMB( 57)

!*          4.3.1       PERSISTENCE ERROR

        IF(LERRPERS)              THEN
          CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZVPERR)
        ENDIF
        IF(ZVPERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMSYIN; PERSISTENCE ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 440
        ENDIF

!*          4.3.2       OBSERVATION ERROR

        IF(ZVSERR.EQ.RMDI)       THEN
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &     ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZVOERR)
        ELSE
          ZVOERR = ZVSERR
        ENDIF
        IF(ZVOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMSYIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 440
        ENDIF

!*          4.2.3       FINAL OBSERVATION ERROR

        CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.3.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZV      ,
     &   ZVOERR  ,ZVPERR  ,ZVFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.4         2m TEMPERATURE

 440  CONTINUE
      ZTPERR = RMDI
      ZTOERR = RMDI
      ZTFERR = RMDI
      IF(NMKCMVSE( 10,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 450
      IF(ZTEMP.NE.RMDI)           THEN
        IVFLG  = ITEMFLG
        IVNM   = NVNUMB( 10)

!*          4.4.1       PERSISTENCE ERROR

        IF(LERRPERS)              THEN
          CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZTPERR)
        ENDIF
        IF(ZTPERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMSYIN; PERSISTENCE ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 450
        ENDIF

!*          4.4.2       OBSERVATION ERROR

        IF(ZTEMPER.EQ.RMDI)       THEN
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &     ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZTOERR)
        ELSE
          ZTOERR = ZTEMPER
        ENDIF
        IF(ZTOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMSYIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 450
        ENDIF

!*          4.4.3       FINAL OBSERVATION ERROR

        CALL FINOERR(ZTPERR,ZTOERR,ZTFERR)

!*          4.4.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZTEMP   ,
     &   ZTOERR  ,ZTPERR  ,ZTFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.5         DEW POINT

 450  CONTINUE
      IF(NMKCMVSE( 11,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 460
      IF(ZDEWP.NE.RMDI)           THEN
        IVFLG  = IDPFLG
        IVNM   = NVNUMB( 11)

!*          4.5.1       PERSISTENCE ERROR (THERE IS NOT ONE)

        ZDPPERR = RMDI

!*          4.5.2       OBSERVATION ERROR (THERE IS NOT ONE)

        ZDPOERR = RMDI

!*          4.5.3       FINAL OBSERVATION ERROR

        ZDPFERR = RMDI

!*          4.5.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZDEWP   ,
     &   ZDPOERR ,ZDPPERR ,ZDPFERR ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.6         RELATIVE HUMIDITY

 460  CONTINUE
      ZRH = RMDI
      IF(NMKCMVSE(  7,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 470
      IF(ZTEMP.NE.RMDI.AND.ZDEWP.NE.RMDI)           THEN

        ZRH    = FOEEWM ( ZDEWP ) / FOEEWM ( ZTEMP )

        IVFLG  = MAX(ITEMFLG,IDPFLG)
        IVNM   = NVNUMB(  7)

!*          4.6.1       PERSISTENCE ERROR (THERE IS NOT ONE)

        ZRHPERR = 0.

!*          4.6.2       OBSERVATION ERROR

        IF(LRHERRMO)       THEN
          ZRHOERR = -0.0015 * ZTEMP + 0.54
          ZRHOERR = MIN(0.18,MAX(0.06,ZRHOERR))
        ELSE
          ZRHOERR = RHERRY
          IF(ZRH  .LT.RRHLIM )  ZRHOERR = RHERR2
          IF(ZTEMP.LT.RRHTLIM)  ZRHOERR = RHERR3
        ENDIF

!*          4.6.3       FINAL OBSERVATION ERROR

        ZRHFERR = 0.
        CALL FINOERR(ZRHPERR,ZRHOERR,ZRHFERR)

!*          4.6.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZRH     ,
     &   ZRHOERR ,ZRHPERR ,ZRHFERR ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.7         PRESSURE TENDENCY

 470  CONTINUE
      IF(NMKCMVSE( 13,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 480
      IF(ZPREST.NE.RMDI)           THEN
        IVFLG  = IPTFLG
        IVNM   = NVNUMB( 13)

!*          4.7.1       PERSISTENCE ERROR (THERE IS NOT ONE)

        ZPTPERR = RMDI

!*          4.7.2       OBSERVATION ERROR (THERE IS NOT ONE)

        ZPTOERR = RMDI

!*          4.7.3       FINAL OBSERVATION ERROR

        ZPTFERR = RMDI

!*          4.7.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,NPRESVC ,ZPRESUC ,RMDI    ,ZPREST  ,
     &   ZPTOERR ,ZPTPERR ,ZPTFERR ,IPFLG   ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.8         SNOW

 480  CONTINUE
      IF(NMKCMVSE( 25,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 490
      IF(ZSNOW.NE.RMDI)           THEN
        IVFLG  = ISNFLG
        IVNM   = NVNUMB( 25)

!*          4.8.1       PERSISTENCE ERROR (THERE IS NOT ONE)

        ZSNPERR = RMDI

!*          4.8.2       OBSERVATION ERROR (THERE IS NOT ONE)

        ZSNOERR = RMDI

!*          4.8.3       FINAL OBSERVATION ERROR (THERE IS NOT ONE)

        ZSNFERR = RMDI

!*          4.8.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZSNOW   ,
     &   ZSNOERR ,ZSNPERR ,ZSNFERR ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.9          RAIN

 490  CONTINUE

!*          4.9.1        6HR RAIN FALL

      ZRAIN6HR = RMDI
      IRA6FLG  = 0
      IF(ZRAIN.NE.RMDI.AND.
     &   ZRAPR.NE.RMDI     )           THEN
        ZRAIN6HR = ZRAIN*6./ZRAPR
        IRA6FLG  = MAX(IRAFLG,IRPFLG)
      ENDIF

!*          4.9.2        SPLIT RAIN INFO. INTO LIQUED/SOLID PART

      ZRAINSD = RMDI
      IRSDFLG = 0
      ZRAINLQ = RMDI
      IRLQFLG = 0
      IF(ZRAIN6HR.NE.RMDI.AND.
     &   ZTEMP   .NE.RMDI     )           THEN

!*          4.9.2.1      ALL THE RAIN INFO. IS A SOLID PART

        IF(ZTEMP.LE.RKELVN-2.)              THEN
          ZRAINSD = ZRAIN6HR
          IRSDFLG = MAX(IRA6FLG,ITEMFLG)

!*          4.9.2.2      RAIN INFO. IS A MIXTURE OF LIQUED AND SOLID
!                        PARTS

        ELSEIF(ZTEMP.LE.RKELVN+2.)         THEN
          ZI      = 1. - ((ZTEMP-(RKELVN-2.))/4.)
          ZRAINSD = ZRAIN6HR * ZI
          IRSDFLG = MAX(IRA6FLG,ITEMFLG)
          ZRAINLQ = MAX(ZRAIN6HR-ZRAINSD,0.)
          IRLQFLG = MAX(IRA6FLG,ITEMFLG)

!*          4.9.2.3      ALL THE RAIN INFO. IS A LIQUED PART

        ELSE
          ZRAINLQ = ZRAIN6HR
          IRLQFLG = MAX(IRA6FLG,ITEMFLG)
        ENDIF
      ENDIF

!*          4.9.3        SOLID PART (SNOWFALL)

      IF(NMKCMVSE( 46,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 494
      IF(ZRAINSD.NE.RMDI)                     THEN
        IVFLG  = IRSDFLG
        IVNM   = NVNUMB( 46)

!*          4.9.3.1      PERSISTENCE ERROR (THERE IS NOT ONE)

        ZRSPERR = RMDI

!*          4.9.3.2      OBSERVATION ERROR (THERE IS NOT ONE)

        ZRSOERR = RMDI

!*          4.9.3.3      FINAL OBSERVATION ERROR (THERE IS NOT ONE)

        ZRSFERR = RMDI

!*          4.9.3.4      CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZRAINSD ,
     &   ZRSOERR ,ZRSPERR ,ZRSFERR ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.9.4        LIQUED PART (RAIN)

 494  CONTINUE
      IF(NMKCMVSE( 34,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 4100
      IF(ZRAINLQ.NE.RMDI)           THEN
        IVFLG  = IRLQFLG
        IVNM   = NVNUMB( 34)

!*          4.9.4.1      PERSISTENCE ERROR (THERE IS NOT ONE)

        ZRLPERR = RMDI

!*          4.9.4.2      OBSERVATION ERROR (THERE IS NOT ONE)

        ZRLOERR = RMDI

!*          4.9.4.3      FINAL OBSERVATION ERROR (THERE IS NOT ONE)

        ZRLFERR = RMDI

!*          4.9.4.4      CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZRAINLQ ,
     &   ZRLOERR ,ZRLPERR ,ZRLFERR ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.10         RAIN DURATION

 4100 CONTINUE
      IF(NMKCMVSE( 33,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 4110
      IF(NMKCMVSE( 34,KCCDSQNO,KCOBSQNO).EQ.0.OR.
     &   NMKCMVSE( 46,KCCDSQNO,KCOBSQNO).EQ.0    )      GO TO 4110
      IF(ZRAINLQ.EQ.RMDI.AND.
     &   ZRAINSD.EQ.RMDI     )                          GO TO 4110
      IF(ZRAPR.NE.RMDI)           THEN
        IVFLG  = IRPFLG
        IVNM   = NVNUMB( 33)

!*          4.10.1       PERSISTENCE ERROR (THERE IS NOT ONE)

        ZRPPERR = RMDI

!*          4.10.2       OBSERVATION ERROR (THERE IS NOT ONE)

        ZRPOERR = RMDI

!*          4.10.3       FINAL OBSERVATION ERROR (THERE IS NOT ONE)

        ZRPFERR = RMDI

!*          4.10.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZRAPR   ,
     &   ZRPOERR ,ZRPPERR ,ZRPFERR ,IVECFL  ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF

!*          4.11        GEOPOTENTIAL

 4110 CONTINUE
      IF(ZGEOP.EQ.RMDI    )                                 GO TO 5
      IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0.AND.
     &   NMKCMVSE( 47,KCCDSQNO,KCOBSQNO).EQ.0     )         GO TO 5
      IVFLG  = IGFLG
      IVNM   = NVNUMB(  3)

!*          4.11.1      PERSISTENCE ERROR

      ZGPERR  = RMDI
      IF(LERRPERS)              THEN
        CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &   ZWEIGHT,ZGPERR)
      ENDIF
      IF(ZGPERR.EQ.RMDI)        THEN
        WRITE(NOUT,'(''0SIMSYIN; PERSISTENCE ERROR'',
     &   '' NOT ASSIGNED,'',
     &   '' HENCE BODY ENTRY NOT CREATED'')')
        WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
        WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
        WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
        GO TO 5
      ENDIF

!*          4.11.2      OBSERVATION ERROR

      ZGOERR  = RMDI
      IF(ZGEOPER.EQ.RMDISIM)     THEN
        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &   ZLAT,ZLON,
     &   ZPRES,ZPREFL,
     &   ZGOERR)
      ELSE
        ZGOERR = ZGEOPER
      ENDIF
      IF(ZGOERR.EQ.RMDI)        THEN
        WRITE(NOUT,'(''0SIMSYIN; OBSERVATION ERROR'',
     &   '' NOT ASSIGNED,'',
     &   '' HENCE BODY ENTRY NOT CREATED'')')
        WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
        WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
        WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
        GO TO 5
      ENDIF

!*          4.11.3      FINAL OBSERVATION ERROR

      ZGFERR = RMDI
      CALL FINOERR(ZGPERR,ZGOERR,ZGFERR)

!*          4.11.4      CREATE BODY ENTRY

      IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0)              GO TO 4120
      IDATEV2 = 0
      CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &             PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &             PBODYE  ,KBODYE  ,KBODYEL ,
     &             KBODYEFL,KBODYERL,KBODYETL,
     &             IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZGEOP   ,
     &             ZGOERR  ,ZGPERR  ,ZGFERR  ,IPFLG   ,IVFLG   ,
     &             IDATEV2 ,
     &             IPRESCD                                      )

!*          4.12        PRESSURE

 4120 CONTINUE
      IF(NMKCMVSE( 47,KCCDSQNO,KCOBSQNO).EQ.0)              GO TO 5
      IF(IPRESCD.EQ.NPRESCD( 1).OR.
     &   IPRESCD.EQ.NPRESCD( 2)    )          THEN  
        IVFLG  = IPFLG
        IVNM   = NVNUMB( 47)

!*          4.12.1      PERSISTENCE ERROR

        ZPPERR  = RMDI
        IF(LERRPERS)              THEN
          ZPPERR  = ZGPERR*RPAPM
        ENDIF

!*          4.12.2      OBSERVATION ERROR

        ZPOERR  = ZGOERR*RPAPM

!*          4.12.3      FINAL OBSERVATION ERROR

        ZPFERR = RMDI
        CALL FINOERR(ZPPERR,ZPOERR,ZPFERR)

!*          4.12.4      CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SYNOPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,NHEIGVC ,ZGEOP   ,RMDI    ,ZPRES   ,
     &   ZPOERR  ,ZPPERR  ,ZPFERR  ,IPFLG   ,IVFLG   ,
     &   IDATEV2 ,
     &   IPRESCD                                      )
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------

 5    CONTINUE

!*          5.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          5.1.1       LEN. OF REPRT'S INTEGER PART

      IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          5.1.2       REDO HEADER (FIXED PART)

      CALL FILFHDR(KHEADER          ,PHEADER          ,KHEADERL        ,
     &             IREPLEN          ,IREPILE          ,
     &             KHEADER(NCMHLN  ),KHEADER(NCMIHLN ),
     &             KHEADER(NCMHFLN ),KHEADER(NCMFHILN),
     &             KHEADER(NCMFHCLN),KHEADER(NCMOHILN),
     &             KHEADER(NCMBLN  ),KHEADER(NCMBILN ),
     &             KHEADER(NCMBFL  ),KHEADER(NCMBFIL ),
     &             KHEADER(NCMBRL  ),KHEADER(NCMBRIL ),
     &             KHEADER(NCMBTL  ),KHEADER(NCMBTIL ),
     &             KHEADER(NCMONM  ),KHEADER(NCMOTP  ),KHEADER(NCMOCH ),
     &             PHEADER(NCMLAT  ),PHEADER(NCMLON  ),PHEADER(NCMALT ),
     &             KHEADER(NCMDAT  ),KHEADER(NCMETM  ),
     &             KHEADER(NCMSID  ),KHEADER(NCMSID2 ),KHEADER(NCMSID3),
     &             KHEADER(NCMSID4 ),KHEADER(NCMSID5 ),KHEADER(NCMSID6),
     &             KHEADER(NCMSID7 ),KHEADER(NCMSID8 ),
     &             INOBDYE          ,
     &             KHEADER(NCMRFL  ),KHEADER(NCMRST  ),KHEADER(NCMREV1),
     &             PHEADER(NCMMOR  ),
     &             KHEADER(NCMBOX  ),
     &             PHEADER(NCMTLA  ),PHEADER(NCMTLO  )                 )

!*          5.2         RE-STORE HEADER INTO THE REPORT'S ARRAY

      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          5.3         OUTPUT CMA REPORT LENGTH

      KREPLEN = IREPLEN

!*          5.4         CMA REPORT CREATED SWITCH

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        6.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 6    CONTINUE
      IF(LDMESAGE)           THEN
        WRITE(NOUT,'('' LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SIMSYIN
