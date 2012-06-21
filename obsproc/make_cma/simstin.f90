      SUBROUTINE SIMSTIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   PSIMREP,KSIMREP,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SIMSTIN - PROCESS INPUT SIM. SATEM/TOVS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!       SIM. INPUT SATEM/TOVS

!**   INTERFACE
!     ---------

!        CALL SIMSTIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                     PSIMREP,KSIMREP,
!                     LDMESAGE,LDTAKEN,
!                     PREPORT,KREPORT,KREPLEN,KREPSQN,
!                     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                       KBODYETL )
!     WHERE:
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KCOTSQNO= CMA OBS. TYPE SQ. NO.
!            KCCDSQNO= CMA CODE TYPE SQ. NO.
!            PSIMREP = SIM. OBS. REPORT
!            KSIMREP = SIM. OBS. REPORT
!            LDMESAGE= OUTPUT MESSAGE SWITCH
!            LDTAKEN = SIM. OBS. TAKEN (CMA REPORT CREATED) SWITCH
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

!        SIMSTIN IS CALLED BY SUBROUTINE SCANSIM

!     METHOD
!     ------

!        THE CMA SATEM/TOVS RECORD IS BUILT UP FROM THE INPUT SIM. OBS.
!     ARRAYS.


!     EXTERNALS
!     ---------

!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        TOSAOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        TOSABE   - CREATE A CMA TOVS REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXNVO   ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMSIM   , ONLY : NMXSRL
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSILAT   ,NSILON   ,NSIALT   ,
     &            NSIDAT   ,NSITIM   ,NSILEV   ,NSIMBEL  ,NSIPPP   ,
     &            NSIPRL   ,NSITVL   ,NSITER   ,NSITHVL  ,NSITHER  ,
     &            NSIPWVL  ,NSIPWER
      USE YOMCOCTP , ONLY : NSTMCD
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RG       ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RRD      ,RMDI     ,RMDISIM  ,
     &            EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMNMCOD , ONLY : NPRESVC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMMKCMA , ONLY : NMKCMVSE
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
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

      INOLEVS = 0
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
      IF(KCCDTYP.EQ.NSTMCD)     THEN
        CLSTID = 'SIM SATE'
      ELSE
        CLSTID = 'SIM TOVS'
      ENDIF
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
        WRITE(NOUT,'(''0SIMSTIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0SIMSTIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SIMSTIN; LON. VALUE OUT OF RANGE:'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM.: '',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM.: '',F10.2)') RELONLIM
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDI.OR.
     &   IMONTH.EQ.NMDI.OR.
     &   IDAY  .EQ.NMDI.OR.
     &   IHOUR .EQ.NMDI.OR.
     &   IMIN  .EQ.NMDI.OR.
     &   ISEC  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0SIMSTIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 5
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
        WRITE(NOUT,'(''0SIMSTIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

!*          1.1.5       CHECK IF OBS. WANTED

      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,KCOBTYP,KCCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 5

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.7       SATELLITE INSTRUMENT

      ISINS = NMDI

!*          1.1.8       GET DATA PROCESSING TEHNIQUE

      ISDPT  = NMDI

!*          1.2         REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)

      IDTFLG = 0
      ITMFLG = 0
      ILTFLG = 0
      ILNFLG = 0
      IALFLG = 0
!*
!-----------------------------------------------------------------------

!        2.             CMA OBSERVATION HEADER
!                       ----------------------


!*          2.0         STATISTICS

      KREPSQN = KREPSQN + 1

!*          2.1         GET THE REPORT'S HEADER WITH DEFAULT VALUES

      CALL GETHEAD(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KHEADER,PHEADER,KHEADFL ,KHEADOL ,KHEADERL)

!*          2.2         DEFINE FIXED HEADER PART PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          2.2.1       SET OBSERVATION CHARACTERISTICS
!                       (OBSERVATION CODE TYPE)

      IOBCHAR = 0
      CALL OBSCHAR('CODE TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,KCCDTYP)

!*          2.2.2       SET OBSERVATION CHARACTERISTICS
!                       (INSTRUMENT TYPE)


!*          2.2.2.1     SET INSTRUMENT SPECIFICATION AND FIND OUT
!                       INSTRUMENT TYPE

      INSSPEC = 0
      INSTYP  = 0
      IAIRFP  = NMDI
      ISCHAN  = NMDI
      IBOBTYP = NMDI
      IBCDTYP = NMDI
      IBOTSQNO= NMDI
      IBCDSQNO= NMDI  
      CALL OBINSSP(ZLAT,ZLON,
     &             KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &             ISTID,IAIRFP,ISCHAN,ISINS,ISDPT,
     &             INSSPEC,INSTYP)

!*          2.2.2.2     SET INSTRUMENT TYPE IN OBSERVATION
!                       CHARACTERISTICS 

      CALL OBSCHAR('INST TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,INSTYP)

!*          2.2.3       SET REPORT'S (RDB) FLAGS

      IOBSFL = 0
      CALL OBSFLG(ILTFLG,ILNFLG,IDTFLG,ITMFLG,IALFLG,
     &            IOBSFL                             )

!*          2.2.4       LAT/LON CONVERTION TO RADIANCE

      ZLATCM = ZLAT * RADIANS
      ZLONCM = ZLON * RADIANS

!*          2.3         FILL UP FIXED HEADER PART WITH AVAILABLE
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

!*          2.4         DEFINE OPTIONAL PART HEADER PARAMETERS
!                       (AS FAR AS POSSIBLE)


!*          2.4.1       IN CASE OF LAND TEMPS ONLY OPTIONAL INFO.
!                       IS INSTRUMENT SPECIFICATION (ALREADY FOUND)


!*          2.5         FILL UP OPTIONAL HEADER PART

      ZDUMMY = RMDI
      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL TOSAOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &             KHEADER ,PHEADER         ,KHEADERL,
     &             INSSPEC ,KHEADER(IEV2WR )                   )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

      INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        3.             VARIABLES AND THEIR FLAGS EXTRACTION
!                       ------------------------------------

      ZWEIGHT = 1.

!*          3.0         LOOP OVER LEVELS


!*          3.0.1       FIND OUT:
!                       1. HOW MANY LEVELS

      ILEVELS = 0
      IF(PSIMREP(NSILEV ).NE.RMDISIM) THEN
        ILEVELS = NINT(PSIMREP(NSILEV ))
      ENDIF

!*          3.0.2       START THE LOOP OVER LEVELS

      IPOS    = NSIMHEL - NSIMBEL
      DO JLEV = 1 , ILEVELS
        IPOS    = IPOS + NSIMBEL

!*          3.0.3       UPDATE LEVEL COUNTER

        IF(INOLEVS+1.GT.NMXNVO)       THEN
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE SIMSTIN'')')
          WRITE(NOUT,'('' NO. OF LEVELS TOO HIGH'')')
          WRITE(NOUT,'('' EXTRACTION STOPPED'')')
          WRITE(NOUT,'('' LAT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.:'',F10.2)') ZLON
          GO TO 4
        ENDIF

!*          3.1         TOP/REFERENCE LEVEL PRESSURE/FLAGS

        ZTPRES  = RMDI
        ITPFLG  = 0
        ZRPRES  = RMDI
        IRPFLG  = 0
        IPFLG   = 0
        IF(PSIMREP(IPOS+NSIPPP ).NE.RMDISIM)   THEN
          ZTPRES  = PSIMREP(IPOS+NSIPPP )
        ENDIF
        IF(PSIMREP(IPOS+NSIPRL ).NE.RMDISIM)   THEN
          ZRPRES  = PSIMREP(IPOS+NSIPRL )
        ENDIF

!*          3.2         VIRTUAL TEMPERATURE

        ZVTEMP = RMDI
        IVTFLG = 0
        ZVTEMPE= RMDI
        IF(PSIMREP(IPOS+NSITVL ).NE.RMDISIM)   THEN
          ZVTEMP = PSIMREP(IPOS+NSITVL )
        ENDIF
        IF(PSIMREP(IPOS+NSITER ).NE.RMDISIM)   THEN
          ZVTEMPE= PSIMREP(IPOS+NSITER )
        ENDIF

!*          3.3         THICKNESS

        ZTHIC  = RMDI
        ITHIFLG= 0
        ZTHIER = RMDI
        IF(PSIMREP(IPOS+NSITHVL).NE.RMDISIM)   THEN
          ZTHIC  = PSIMREP(IPOS+NSITHVL)
        ENDIF
        IF(PSIMREP(IPOS+NSITHER).NE.RMDISIM)   THEN
          ZTHIER = PSIMREP(IPOS+NSITHER)
        ENDIF

!*          3.4         PWC

        ZPWC   = RMDI
        IPWCFLG= 0
        ZPWCER = RMDI
        IF(PSIMREP(IPOS+NSIPWVL).NE.RMDISIM)   THEN
          ZPWC   = PSIMREP(IPOS+NSIPWVL)
        ENDIF
        IF(PSIMREP(IPOS+NSIPWER).NE.RMDISIM)   THEN
          ZPWCER = PSIMREP(IPOS+NSIPWER)
        ENDIF


!*          3.5         VIRTUAL TEMPERATURE CMA BODY CREATION


!*          3.5.1       CHECK IF PRESSURE/REFERENCE LEVEL PRESSURE
!                       PRESENT

        IF(ZTPRES.EQ.RMDI.OR.
     &   ZRPRES.EQ.RMDI    )               THEN
          WRITE(NOUT,'(''0SIMSTIN; PRESSURE/REFERENCE LEVEL PRESSURE'',
     &     '' NOT PRESENT;'',
     &     '' HENCE, VT BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.:'',F10.2)') ZLON
          GO TO 360
        ENDIF  

!*          3.5.2       VIRTUAL TEMPERATURE RELATED INFO. AND
!                       BODY ENTRY CREATION

        ZVTPERR = RMDI
        ZVTOERR = RMDI
        ZVTFERR = RMDI
        IF(ZVTEMP.NE.RMDI)           THEN

!*          3.5.2.1     VARIABLE NO. AND FLAG

          IVFLG  = IVTFLG
          IVNM   = NVNUMB(  8)

!*          3.5.2.2     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZVTPERR)
!           IF(ZVTPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0SIMSTIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 360
!           ENDIF
!        ENDIF

!*          3.5.2.3     OBSERVATION ERROR

          IF(ZVTEMPE.EQ.RMDI)              THEN
!           CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
!    1                  ZLAT,ZLON,
!    2                  ZTPRES,ZRPRES,
!    3                  ZVTOERR)
          ELSE
            ZVTOERR = ZVTEMPE
          ENDIF
!        IF(ZVTOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0SIMSTIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 360
!        ENDIF

!*          3.5.2.4     FINAL OBSERVATION ERROR

          CALL FINOERR(ZVTPERR,ZVTOERR,ZVTFERR)

!*          3.5.2.5     CREATE BODY ENTRY

          IDATEV2 = 0
          IF(NMKCMVSE(  8,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 360
          CALL TOSABE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZVTEMP  ,
     &     ZVTOERR ,ZVTPERR ,ZVTFERR ,IPFLG   ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          3.6         THICKNESS CMA BODY CREATION

 360    CONTINUE
        ZDZ     = RMDI
        IDZFLG  = 0
        ZDZPERR = RMDI
        ZDZOERR = RMDI
        ZDZFERR = RMDI
        IF(NMKCMVSE(  4,KCCDSQNO,KCOBSQNO).EQ.0)           GO TO 370

!*          3.6.1       THICKNESS INFO. PRESENT

        IF(ZTHIC .NE.RMDI)                      THEN
          ZDZ     = ZTHIC
          IDZFLG  = ITHIFLG
          IVNM  = NVNUMB(  4)

!*          3.6.1.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZDZPERR)
!           IF(ZDZPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0SIMSTIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 370
!           ENDIF
!        ENDIF

!*          3.6.1.2     OBSERVATION ERROR

          IF(ZTHIER.EQ.RMDI)       THEN
!           CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
!    1                  ZLAT,ZLON,
!    2                  ZTPRES,ZRPRES,
!    3                  ZDZOERR)
          ELSE
            ZDZOERR = ZTHIER
          ENDIF
!        IF(ZDZOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0SIMSTIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 370
!        ENDIF

!*          3.6.1.3     FINAL OBSERVATION ERROR

          CALL FINOERR(ZDZPERR,ZDZOERR,ZDZFERR)

!*          3.6.1.4     CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TOSABE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES   ,ZRPRES ,ZDZ     ,
     &     ZDZOERR ,ZDZPERR ,ZDZFERR  ,IPFLG  ,IVFLG   ,
     &     IDATEV2                                      )

!*          3.6.2       CREATE THICKNES INFO.

        ELSEIF(ZVTEMP.NE.RMDI)                      THEN
          ZGORD = RG/RRD  
          ZDZ   = ZVTEMP*(LOG(ZRPRES)-LOG(ZTPRES))/ZGORD
          IDZFLG= MAX(IDZFLG,IVTFLG,ITPFLG,IRPFLG)
          IVFLG = IDZFLG
          IVNM  = NVNUMB(  4)

!*          3.6.2.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZDZPERR)
!           IF(ZDZPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0SIMSTIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 370
!           ENDIF
!        ENDIF

!*          3.6.2.2     OBSERVATION ERROR

!        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
!    1               ZTPRES,ZRPRES,
!    2               ZDZOERR)
!        IF(ZDZOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0SIMSTIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 370
!        ENDIF

!*          3.6.2.3     FINAL OBSERVATION ERROR

          CALL FINOERR(ZDZPERR,ZDZOERR,ZDZFERR)

!*          3.6.2.4     CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TOSABE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES   ,ZRPRES ,ZDZ     ,
     &     ZDZOERR ,ZDZPERR ,ZDZFERR  ,IPFLG  ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          3.7         PWC CMA BODY CREATION

 370    CONTINUE

!*          3.7.1       CHECK IF PRESSURE/REFERENCE LEVEL PRESSURE
!                       PRESENT

        IF(ZTPRES .EQ.RMDI.OR.
     &   ZRPRES.EQ.RMDI    )               THEN
          WRITE(NOUT,'(''0PWCTSIN; PRESSURE/REFERENCE LEVEL'',
     &     '' PRESSURE NOT PRESENT:'',
     &     '' HENCE PWC BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.:'',F10.2)') ZLON
          GO TO 380
        ENDIF

!*          3.7.2       PWC

        ZPWCPERR = RMDI
        ZPWCOERR = RMDI
        ZPWCFERR = RMDI
        IF(ZPWC  .NE.RMDI)           THEN
          IVFLG  = IPWCFLG
          IVNM   = NVNUMB(  6)

!*          3.7.2.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZPWCPERR)
!           IF(ZPWCPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0PWCTSIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                      '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 380
!           ENDIF
!        ENDIF

!*          3.7.2.2     OBSERVATION ERROR

          IF(ZPWCER.EQ.RMDI)         THEN
!           CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
!    1                  ZLAT,ZLON,
!    2                  ZTPRES,ZRPRES,
!    3                  ZPWCOERR)
          ELSE
            ZPWCOERR = ZPWCER  
          ENDIF
!        IF(ZPWCOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0PWCTSIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' LAT.           : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' LON.           : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 380
!        ENDIF

!*          3.7.2.3     FINAL OBSERVATION ERROR

          CALL FINOERR(ZPWCPERR,ZPWCOERR,ZPWCFERR)

!*          3.7.2.4     CREATE BODY ENTRY

          IF(NMKCMVSE(  6,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 380
          IDATEV2 = 0
          CALL TOSABE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZPWC    ,
     &     ZPWCOERR,ZPWCPERR,ZPWCFERR,IPFLG   ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          3.8         UPDATE LEVEL COUNTER

 380    CONTINUE
        INOLEVS = INOLEVS + 1

!*          3.9         CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------

 4    CONTINUE

!*          4.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          4.1.1       LEN. OF REPRT'S INTEGER PART

      IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          4.1.2       REDO HEADER (FIXED PART)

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

!*          4.2         RE-STORE HEADER INTO THE REPORT'S ARRAY

      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          4.3         OUTPUT CMA REPORT LENGTH

      KREPLEN = IREPLEN

!*          4.4         CMA REPORT CREATED SWITCH

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        5.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 5    CONTINUE
      IF(LDMESAGE)           THEN
        WRITE(NOUT,'('' LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SIMSTIN
