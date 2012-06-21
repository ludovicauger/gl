      SUBROUTINE SIMDRIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   PSIMREP,KSIMREP,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SIMDRIN - PROCESS INPUT SIM. DRIBUS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT SIM. DRIBUS

!**   INTERFACE
!     ---------

!        CALL SIMDRIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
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

!        SIMDRIN IS CALLED BY SUBROUTINE SCANSIM

!     METHOD
!     ------

!        THE CMA DRIBU RECORD IS BUILT UP FROM THE INPUT SIM. OBS.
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
!        DRIBUOHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        DRIBUBE  - CREATE A CMA DRIBU REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMSIM   , ONLY : NMXSRL
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSILAT   ,NSILON   ,NSIALT   ,
     &            NSIDAT   ,NSITIM   ,NSIPPP   ,NSIUVL   ,NSIUER   ,
     &            NSIVVL   ,NSIVER   ,NSITVL   ,NSITER
      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RPAPM    ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDI     ,RMDISIM  ,EPSMAC   ,
     &            RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMNMCOD , ONLY : NPRESVC  ,NHEIGVC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMMKCMA , ONLY : LERRPERS ,NMKCMVSE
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
      CLSTID = 'SIM DRIB'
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
        WRITE(NOUT,'(''0SIMDRIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0AIREPIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SIMDRIN; LON. VALUE OUT OF RANGE;'',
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
        WRITE(NOUT,'(''0SIMDRIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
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
        WRITE(NOUT,'(''0SIMDRIN; TIME OUT OF RANGE;'',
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

!*          2.1         PRESSURE AND ITS FLAG

      ZPRES   = RMDI
      IPFLG   = 0
      IF(PSIMREP(IPOS+NSIPPP ).NE.RMDISIM)   THEN
        ZPRES  = PSIMREP(IPOS+NSIPPP )
      ENDIF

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
      ZSTEMPER= RMDI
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


!*          3.4.1       IN CASE OF DRIBUS ONLY OPTIONAL INFO.
!                       IS INSTRUMENT SPECIFICATION (ALREADY FOUND)


!*          3.5         FILL UP OPTIONAL HEADER PART

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL DRIBUOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &              KHEADER ,PHEADER         ,KHEADERL,
     &              INSSPEC ,KHEADER(IEV2WR )                   )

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

!*          4.0         CHECK IF PRESSURE PRESENT; FOR WIND AND
!                       TEMPERATURE BODIES ARE DONE ANYWAY BUT ASSIGN
!                       VERTICAL COOORDINATE AS HEIGHT SET TO 0.


!*          4.0.1       VERTICAL COORDINATE

      ZVERCO = ZPRES
      IVECFL = IPFLG
      IVERCO = NPRESVC
      IF(ZPRES .EQ.RMDI)            THEN  
        ZVERCO = 0.
        IVECFL = 0
        IVERCO = NHEIGVC
      ENDIF

!*          4.0.2       IF HEIGHT VERTICAL COORDINATE GET A PRESSURE
!                       FOR OBS. ERROR CALCULATIONS 

      ZPRESAU = ZPRES
      IF(IVERCO.EQ.NHEIGVC)         THEN
        ZHEAUX  = 0.
        CALL Z2PICAO(ZHEAUX,ZPRESAU)
        ZPRESAU = ZPRESAU * 100.
      ENDIF

!*          4.1         10m U COMPONENT

      ZU     = RMDI
      IF(NMKCMVSE( 56,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 420  
      IF(ZUSIM.NE.RMDI)            THEN
        ZU     = ZUSIM
        IVFLG  = IUUFLG
        IVNM   = NVNUMB( 56)

!*          4.1.1       PERSISTENCE ERROR

        ZUPERR  = RMDI
        IF(LERRPERS)           THEN  
          CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZUPERR)
        ENDIF
        IF(ZUPERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMDRIN; PERSISTENCE ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 420
        ENDIF

!*          4.1.2       OBSERVATION ERROR

        ZUOERR  = RMDI
        IF(ZUSERR.EQ.RMDI)        THEN
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &     ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZUOERR)
        ELSE
          ZUOERR = ZUSERR
        ENDIF
        IF(ZUOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMDRIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 420
        ENDIF

!*          4.1.3       FINAL OBSERVATION ERROR

        ZUFERR = RMDI
        CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.1.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL DRIBUBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZU      ,
     &   ZUOERR  ,ZUPERR  ,ZUFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2                                      )
      ENDIF

!*          4.2         10m V COMPONENT

 420  CONTINUE
      ZV     = RMDI
      IF(NMKCMVSE( 57,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 430  
      IF(ZVSIM.NE.RMDI)           THEN
        ZV     = ZVSIM
        IVFLG  = IVVFLG
        IVNM   = NVNUMB( 57)

!*          4.2.1       PERSISTENCE ERROR

        ZVPERR  = RMDI
        IF(LERRPERS)           THEN  
          CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZVPERR)
        ENDIF
        IF(ZVPERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMDRIN; PERSISTENCE ERROR'',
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

        ZVOERR  = RMDI
        IF(ZVSERR.EQ.RMDI)       THEN
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &     ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZVOERR)
        ELSE
          ZVOERR = ZVSERR
        ENDIF
        IF(ZVOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMDRIN; OBSERVATION ERROR'',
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

        ZVFERR = RMDI
        CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.2.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL DRIBUBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZV      ,
     &   ZVOERR  ,ZVPERR  ,ZVFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2                                      )
      ENDIF

!*          4.3         2m TEMPERATURE

 430  CONTINUE
      IF(NMKCMVSE( 10,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 440
      IF(ZTEMP.NE.RMDI)           THEN
        IVFLG  = ITEMFLG
        IVNM   = NVNUMB( 10)

!*          4.3.1       PERSISTENCE ERROR

        ZTPERR = RMDI
        IF(LERRPERS)           THEN  
          CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZTPERR)
        ENDIF
        IF(ZTPERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMDRIN; PERSISTENCE ERROR'',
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

        ZTOERR = RMDI
        IF(ZTEMPER.EQ.RMDI)       THEN
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &     ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZTOERR)
        ELSE
          ZTOERR = ZTEMPER
        ENDIF
        IF(ZTOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SIMDRIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
          GO TO 440
        ENDIF

!*          4.3.3       FINAL OBSERVATION ERROR

        ZTFERR = RMDI
        CALL FINOERR(ZTPERR,ZTOERR,ZTFERR)

!*          4.3.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL DRIBUBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZTEMP   ,
     &   ZTOERR  ,ZTPERR  ,ZTFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2                                      )
      ENDIF

!*          4.4         GEOPOTENTIAL

 440  CONTINUE
      IF(ZPRES.EQ.RMDI)                                     GO TO 5
      IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0.AND.
     &   NMKCMVSE( 47,KCCDSQNO,KCOBSQNO).EQ.0     )         GO TO 5
      ZGEOP  = 0.
      IVFLG  = IPFLG
      IVNM   = NVNUMB(  3)

!*          4.4.1       PERSISTENCE ERROR

      ZGPERR  = RMDI
      IF(LERRPERS)           THEN  
        CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &   ZWEIGHT,ZGPERR)
      ENDIF
      IF(ZGPERR.EQ.RMDI)        THEN
        WRITE(NOUT,'(''0SUBROUTINE SIMDRIN; PERSISTENCE ERROR'',
     &   '' NOT ASSIGNED,'',
     &   '' HENCE BODY ENTRY NOT CREATED'')')
        WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
        WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
        WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
        WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
        GO TO 5
      ENDIF

!*          4.4.2       OBSERVATION ERROR

      ZGOERR  = RMDI
      CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &            ZLAT,ZLON,
     &            ZPRES,ZPREFL,
     &            ZGOERR)
      IF(ZGOERR.EQ.RMDI)        THEN
        WRITE(NOUT,'(''0SUBROUTINE SIMDRIN; OBSERVATION ERROR'',
     &   '' NOT ASSIGNED,'',
     &   '' HENCE BODY ENTRY NOT CREATED'')')
        WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
        WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
        WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
        WRITE(NOUT,'('' VER. CO. IN.: '',I10)')   IVERCO
        WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
        GO TO 5
      ENDIF

!*          4.4.3       FINAL OBSERVATION ERROR

      ZGFERR = RMDI
      CALL FINOERR(ZGPERR,ZGOERR,ZGFERR)

!*          4.4.4       CREATE BODY ENTRY

      IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0)              GO TO 450
      IDATEV2 = 0
      CALL DRIBUBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &             PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &             PBODYE  ,KBODYE  ,KBODYEL ,
     &             KBODYEFL,KBODYERL,KBODYETL,
     &             IVNM    ,IVERCO  ,ZVERCO  ,RMDI    ,ZGEOP   ,
     &             ZGOERR  ,ZGPERR  ,ZGFERR  ,IVECFL  ,IVFLG   ,
     &             IDATEV2                                      )

!*          4.5         PRESSURE

 450  CONTINUE
      IF(NMKCMVSE( 47,KCCDSQNO,KCOBSQNO).EQ.0)              GO TO 5
      IVFLG  = IPFLG
      IVNM   = NVNUMB( 47)

!*          4.5.1       PRESSURE PERSISTENCE ERROR

      ZPPERR  = RMDI
      IF(LERRPERS)           THEN  
        ZPPERR  = ZGPERR*RPAPM
      ENDIF

!*          4.5.2       OBSERVATION ERROR

      ZPOERR  = ZGOERR*RPAPM

!*          4.5.3       FINAL OBSERVATION ERROR

      ZPFERR = RMDI
      CALL FINOERR(ZPPERR,ZPOERR,ZPFERR)

!*          4.5.4       CREATE BODY ENTRY

      IDATEV2 = 0
      CALL DRIBUBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &             PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &             PBODYE  ,KBODYE  ,KBODYEL ,
     &             KBODYEFL,KBODYERL,KBODYETL,
     &             IVNM    ,NHEIGVC ,ZGEOP   ,RMDI    ,ZPRES   ,
     &             ZPOERR  ,ZPPERR  ,ZPFERR  ,IPFLG   ,IVFLG   ,
     &             IDATEV2                                      )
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
      END SUBROUTINE SIMDRIN
