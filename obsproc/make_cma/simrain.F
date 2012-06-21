      SUBROUTINE SIMRAIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   PSIMREP,KSIMREP,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SIMRAIN - PROCESS INPUT SIM. RADIANCES

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT SIM. RADIANCES

!**   INTERFACE
!     ---------

!        CALL SIMRAIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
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

!        SIMRAIN IS CALLED BY SUBROUTINE SCANSIM

!     METHOD
!     ------

!        THE CMA RADIANCE RECORD IS BUILT UP FROM THE INPUT SIM. OBS.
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
!        TOVSOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        TOVSBE   - CREATE A CMA TOVS REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMSIM   , ONLY : NMXSRL
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSILAT   ,NSILON   ,NSIALT   ,
     &            NSIDAT   ,NSITIM   ,NSILEV   ,NSIMBEL  ,NSIPPP   ,
     &            NSIRAVL  ,NSIRAER
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,RMDISIM  ,EPSMAC   ,RNLATLIM ,
     &            RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMNMCOD , ONLY : NTOVCVC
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
      CLSTID = 'SIM RADI'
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
        WRITE(NOUT,'(''0SIMRAIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
         
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0SIMRAIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SIMRAIN; LON. VALUE OUT OF RANGE:'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM.: '',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM.: '',F10.2)') RELONLIM
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDI.OR.
     &   IMONTH.EQ.NMDI.OR.
     &   IDAY  .EQ.NMDI.OR.
     &   IHOUR .EQ.NMDI.OR.
     &   IMIN  .EQ.NMDI.OR.
     &   ISEC  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0SIMRAIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 7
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
        WRITE(NOUT,'(''0SIMRAIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.7       GET CHANNELS USED

      ISCHAN = NMDI
      ZSCHAN = RMDI

!*          1.1.8       GET DATA PROCESSING TEHNIQUE

      ISDPT  = NMDI
      ZSDPT  = RMDI

!*          1.1.9       GET PARAMETERS TO PASS IN CMA


!*          1.1.9.1     SOLAR ELEVATION

      ZSOLEL  = RMDI

!*          1.1.9.2     SATELLITE LOCATION COUNTER

      ZSATLOC = RMDI

!*          1.1.9.3     VERTICAL SIGNIFICANCE

      ZVERSI1 = RMDI

!*          1.1.9.4     OZON

      ZOZON   = RMDI

!*          1.1.9.5     VERTICAL SIGNIFICANCE

      ZVERSI2 = RMDI

!*          1.1.9.6     PRESSURE

      ZPRES1  = RMDI

!*          1.1.9.7     CLOUD COVER (TOTAL)

      ZCLCOV  = RMDI

!*          1.1.9.8     VERTICAL SIGNIFICANCE

      ZVERSI3 = RMDI

!*          1.1.9.9     LAND/SEA QUALIFIER

      ZLSQUA  = RMDI

!*          1.1.9.10    HEIGHT OF LAND SURFACE

      ZHEILS  = RMDI

!*          1.1.9.11    SKIN TEMPERATURE

      ZSKINT  = RMDI

!*          1.1.9.12    PRESSURE

      ZPRES2  = RMDI

!*          1.1.9.13    VERTICAL SIGNIFICANCE

      ZVERSI4 = RMDI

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
      ISINS   = NMDI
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


!*          2.4.1       OPTIONAL INFO. IS INSTRUMENT SPECIFICATION
!                      (ALREADY FOUND)


!*          2.5         FILL UP OPTIONAL HEADER PART

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      IREPEV2 = KHEADER(IEV2WR )
      ZSDPT  = RMDI
      CALL TOVSOHD(KCOBTYP ,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KHEADER ,PHEADER,KHEADERL,
     &             INSSPEC ,IREPEV2,
     &             ZSOLEL  ,ZSCHAN ,ZSDPT   ,ZSATLOC ,ZVERSI1,
     &             ZOZON   ,ZVERSI2,ZPRES1  ,ZCLCOV  ,ZVERSI3,
     &             ZLSQUA  ,ZHEILS ,ZSKINT  ,ZPRES2  ,ZVERSI4 )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

      INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        5.             RADIANCES AND THEIR FLAGS EXTRACTION
!                       ------------------------------------

      ZWEIGHT = 1.

!*          5.0         LOOP OVER CHANNELS


!*          5.0.1       FIND OUT:
!                       1. HOW MANY CHANNELS

      ICHANLS = 0
      IF(PSIMREP(NSILEV ).NE.RMDISIM) THEN
        ICHANLS = NINT(PSIMREP(NSILEV ))
      ENDIF

!*          5.0.2       START THE LOOP

      IPOS    = NSIMHEL - NSIMBEL
      DO JCHA = 1 , ICHANLS
        IPOS    = IPOS + NSIMBEL

!*          5.1         CHANNEL NO. (VERTICAL COORDINATE REFERENCE)

        ZVERCO  = RMDI
        IF(PSIMREP(IPOS+NSIPPP ).NE.RMDISIM)   THEN
          ZVERCO = PSIMREP(IPOS+NSIPPP )
        ENDIF

!*          5.2         RADIANCE EXTRACTION

        ZRAD   = RMDI
        IRADFLG= 0
        ZRADER = RMDI
        IF(PSIMREP(IPOS+NSIRAVL).NE.RMDISIM)   THEN
          ZRAD   = PSIMREP(IPOS+NSIRAVL)
        ENDIF
        IF(PSIMREP(IPOS+NSIRAER).NE.RMDISIM)   THEN
          ZRADER = PSIMREP(IPOS+NSIRAER)
        ENDIF

!*          5.3         RADIANCE CMA BODY CREATION

        ZRADPERR = RMDI
        ZRADOERR = RMDI
        ZRADFERR = RMDI
        IF(ZVERCO.EQ.RMDI)                                 GO TO 540
        IF(ZRAD  .NE.RMDI)           THEN
          IVFLG  = IRADFLG
          IVNM   = NVNUMB( 50)

!*          5.3.2.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZRADPERR)
!           IF(ZRADPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0SIMRAIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                      '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
!              WRITE(NOUT,'('' CHANNEL     : '',F10.2)') ZVERCO
!              GO TO 540
!           ENDIF
!        ENDIF

!*          5.3.2.2     OBSERVATION ERROR

          IF(ZRADER.EQ.RMDI)         THEN
!           CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
!    1                  ZLAT,ZLON,
!    2                  ZTPRES,ZRPRES,
!    3                  ZRADOERR)
          ELSE
            ZRADOERR = ZRADER
          ENDIF
!        IF(ZRADOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0SIMRAIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
!           WRITE(NOUT,'('' CHANNEL     : '',F10.2)') ZVERCO
!           GO TO 540
!        ENDIF

!*          5.3.2.3     FINAL OBSERVATION ERROR

          CALL FINOERR(ZRADPERR,ZRADOERR,ZRADFERR)

!*          5.3.2.4     CREATE BODY ENTRY

          IF(NMKCMVSE( 50,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 540
          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NTOVCVC ,ZVERCO  ,RMDI    ,ZRAD    ,
     &     ZRADOERR,ZRADPERR,ZRADFERR,IRADFLG ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          5.4         CLOSE THE LOOP

  540   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        6.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------


!*          6.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          6.1.1       LEN. OF REPRT'S INTEGER PART

      IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          6.1.2       REDO HEADER (FIXED PART)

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

!*          6.2         RE-STORE HEADER INTO THE REPORT'S ARRAY

      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          6.3         OUTPUT CMA REPORT LENGTH

      KREPLEN = IREPLEN

!*          6.4         CMA REPORT CREATED SWITCH

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        7.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 7    CONTINUE
      IF(LDMESAGE)           THEN
        WRITE(NOUT,'('' LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SIMRAIN
