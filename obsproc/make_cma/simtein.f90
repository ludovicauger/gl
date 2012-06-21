      SUBROUTINE SIMTEIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   PSIMREP,KSIMREP,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SIMTEIN - PROCESS INPUT SIMULATED TEMPS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT SIMULATED TEMPS

!**   INTERFACE
!     ---------

!        CALL SIMTEIN(KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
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

!        SIMTEIN IS CALLED BY SUBROUTINE SCANSIM

!     METHOD
!     ------

!        THE CMA SIMULATED TEMP RECORD IS BUILT UP FROM THE INPUT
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
!        TEMPOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        TEMPBE   - CREATE A CMA TEMP REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXNVO   ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMSIM   , ONLY : NMXSRL
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSILAT   ,NSILON   ,NSIALT   ,
     &            NSIDAT   ,NSITIM   ,NSILEV   ,NSIMBEL  ,NSIPPP   ,
     &            NSIUVL   ,NSIUER   ,NSIVVL   ,NSIVER   ,NSIHVL   ,
     &            NSIHER   ,NSITVL   ,NSITER   ,NSITDVL  ,NSITDER
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RPAPM    ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDI     ,RMDISIM  ,EPSMAC   ,
     &            RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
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
      USE YOMCMBDY , ONLY : NTMWLBP  ,NTTROBP  ,NTDPABP  ,NTCPABP  ,
     &            NTBPABP  ,NTAPABP  ,NTSURBP  ,NTSWLBP  ,NTSTLBP
      USE YOMMKCMA , ONLY : LQERRFRH ,LQERRFT  ,LQERRFP  ,LERRPERS ,
     &            NMKCMVSE
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
      USE YOMOERR  , ONLY : RHERR1   ,RHERR2   ,RHERR3
      USE YOMLIM   , ONLY : RRHLIM   ,RRHTLIM
      USE YOMLVLY  , ONLY : STPRELV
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
      CLSTID = 'SIM TEMP'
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
        WRITE(NOUT,'(''0SIMTEIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0SIMTEIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SIMTEIN; LON. VALUE OUT OF RANGE;'',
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
        WRITE(NOUT,'(''0SIMTEIN; DATE OR TIME MISSING,'',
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
        WRITE(NOUT,'(''0SIMTEIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.5       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)
      READ(CLSTID(1:4),'(A4)') ISTID1
      READ(CLSTID(5:8),'(A4)') ISTID2

!*          1.1.6       GET ?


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

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL TEMPOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &             KHEADER ,PHEADER         ,KHEADERL,
     &             INSSPEC ,KHEADER(IEV2WR )                   )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

      INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        3.             OBSERVATION VARIABLES AND THEIR FLAGS
!                       -------------------------------------


!*          3.0         LOOP OVER LEVELS


!*          3.0.1       FIND OUT:
!                       2. HOW MANY LEVELS

      ILEVELS = 0
      IF(PSIMREP(NSILEV ).NE.RMDISIM) THEN
        ILEVELS = NINT(PSIMREP(NSILEV ))
      ENDIF

!*          3.0.2       START THE LOOP OVER LEVELS

      IPOS    = NSIMHEL - NSIMBEL
      DO JLEV = 1 , ILEVELS
        IPOS    = IPOS + NSIMBEL

!*          3.1         PRESSURE AND ITS FLAG

        ZPRES   = RMDI
        IPFLG   = 0
        IF(PSIMREP(IPOS+NSIPPP ).NE.RMDISIM)   THEN
          ZPRES  = PSIMREP(IPOS+NSIPPP )
        ENDIF

!*          3.1.1       GET LEVEL INFO.

        ISIGW   = 0
        ISIGT   = 0
        IMAXW   = 0
        ITROP   = 0
        ISTND   = 0
        ISURF   = 0


!*          3.2         WIND COMPONENTS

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

!*          3.3         GET HEIGHT

        ZHEIG   = RMDI
        IHEIFLG = 0
        ZHEIGER = RMDI
        IF(PSIMREP(IPOS+NSIHVL ).NE.RMDISIM)   THEN
          ZHEIG  = PSIMREP(IPOS+NSIHVL )
        ENDIF
        IF(PSIMREP(IPOS+NSIHER ).NE.RMDISIM)   THEN
          ZHEIGER= PSIMREP(IPOS+NSIHER )
        ENDIF

!*          3.4         AIR TEMPERATURE

        ZTEMP   = RMDI
        ITEMFLG = 0
        ZTEMPER = RMDI
        IF(PSIMREP(IPOS+NSITVL ).NE.RMDISIM)   THEN
          ZTEMP  = PSIMREP(IPOS+NSITVL )
        ENDIF
        IF(PSIMREP(IPOS+NSITER ).NE.RMDISIM)   THEN
          ZTEMPER= PSIMREP(IPOS+NSITER )
        ENDIF

!*          3.5         DEW POINT

        ZDEWP   = RMDI
        IDPFLG  = 0
        ZDEWPER = RMDI
        IF(PSIMREP(IPOS+NSITDVL).NE.RMDISIM)   THEN
          ZDEWP  = PSIMREP(IPOS+NSITDVL)
        ENDIF
        IF(PSIMREP(IPOS+NSITDER).NE.RMDISIM)   THEN
          ZDEWPER= PSIMREP(IPOS+NSITDER)
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OTPUT TO CMA)
!                       -------------------------------

        ZWEIGHT = 1.
        ZPREFL  = RMDI

!*          4.0         CHECK IF PRESSURE PRESENT

        IF(ZPRES.EQ.RMDI)               THEN
          WRITE(NOUT,'(''0SIMTEIN; PRESSURE'',
     &     '' NOT PRESENT:'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' LAT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.:'',F10.2)') ZLON
          GO TO 490
        ENDIF  

!*          4.0.1       UPDATE LEVEL COUNTER

        IF(INOLEVS+1.GT.NMXNVO)       THEN
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE SIMTEIN'')')
          WRITE(NOUT,'('' NO. OF LEVELS TOO HIGH'')')
          WRITE(NOUT,'('' EXTRACTION STOPPED'')')
          WRITE(NOUT,'('' LAT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' LON.:'',F10.2)') ZLON
          GO TO 5
        ENDIF

!*          4.0.2       IF STANDARD LEVEL SEE WHICH PART

        IAPART = 0
        IBPART = 0
        ICPART = 0
        IDPART = 0
        IF(ZPRES  .GE.STPRELV(10))            THEN
          IF(ISTND.EQ.1)                        THEN
            IAPART = 1
          ELSE
            IBPART = 1
          ENDIF
        ELSE
          IF(ISTND.EQ.1)                        THEN
            ICPART = 1
          ELSE
            IDPART = 1
          ENDIF
        ENDIF

!*          4.0.3       STORE LEVEL ID.

        ILEVID = 0
        ILEVID = INSERT(ILEVID,IMAXW ,NTMWLBP)
        ILEVID = INSERT(ILEVID,ITROP ,NTTROBP)
        ILEVID = INSERT(ILEVID,IDPART,NTDPABP)
        ILEVID = INSERT(ILEVID,ICPART,NTCPABP)
        ILEVID = INSERT(ILEVID,IBPART,NTBPABP)
        ILEVID = INSERT(ILEVID,IAPART,NTAPABP)
        ILEVID = INSERT(ILEVID,ISURF ,NTSURBP)
        ILEVID = INSERT(ILEVID,ISIGW ,NTSWLBP)
        ILEVID = INSERT(ILEVID,ISIGT ,NTSTLBP)

!*          4.1         U COMPONENT

        ZU     = RMDI
        ZUPERR = RMDI
        ZUOERR = RMDI
        ZUFERR = RMDI
        IF(NMKCMVSE(  1,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 420  
        IF(ZUSIM.NE.RMDI)            THEN
          ZU     = ZUSIM
          IVFLG  = IUUFLG
          IF(ISURF.EQ.0)               THEN
            IVNM   = NVNUMB(  1)
          ELSE
            IVNM   = NVNUMB( 56)
          ENDIF

!*          4.1.1       PERSISTENCE ERROR

          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZUPERR)
            IF(ZUPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0SIMTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
              WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 420
            ENDIF
          ENDIF

!*          4.1.2       OBSERVATION ERROR

          IF(ZUSERR.EQ.RMDI)        THEN
            CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &                  ZLAT,ZLON,
     &                  ZPRES,ZPREFL,
     &                  ZUOERR)
          ELSE
            ZUOERR = ZUSERR
          ENDIF
          IF(ZUOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SIMTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
            WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 420
          ENDIF

!*          4.1.3       FINAL OBSERVATION ERROR

          IF(LERRPERS)              THEN
            CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)
          ELSE
            ZUFERR = ZUOERR
          ENDIF

!*          4.1.4       CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZU     ,
     &     ZUOERR  ,ZUPERR  ,ZUFERR  ,IPFLG   ,IVFLG  ,
     &     IDATEV2 ,
     &     ILEVID                                      )
        ENDIF

!*          4.2         V COMPONENT

 420    CONTINUE
        ZV     = RMDI
        ZVPERR = RMDI
        ZVOERR = RMDI
        ZVFERR = RMDI
        IF(NMKCMVSE(  2,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 430  
        IF(ZVSIM.NE.RMDI)           THEN
          ZV     = ZVSIM
          IVFLG  = IVVFLG
          IF(ISURF.EQ.0)              THEN
            IVNM   = NVNUMB(  2)
          ELSE
            IVNM   = NVNUMB( 57)
          ENDIF

!*          4.2.1       PERSISTENCE ERROR

          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZVPERR)
            IF(ZVPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0SIMTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
              WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 430
            ENDIF
          ENDIF

!*          4.2.2       OBSERVATION ERROR

          IF(ZVSERR.EQ.RMDI)       THEN
            CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &                  ZLAT,ZLON,
     &                  ZPRES,ZPREFL,
     &                  ZVOERR)
          ELSE
            ZVOERR = ZVSERR
          ENDIF
          IF(ZVOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SIMTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
            WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 430
          ENDIF

!*          4.2.3       FINAL OBSERVATION ERROR

          IF(LERRPERS)              THEN
            CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)
          ELSE
            ZVFERR = ZVOERR
          ENDIF  

!*          4.2.4       CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZV     ,
     &     ZVOERR  ,ZVPERR  ,ZVFERR  ,IPFLG   ,IVFLG  ,
     &     IDATEV2 ,
     &     ILEVID                                      )
        ENDIF

!*          4.3         HEIGHT

 430    CONTINUE
        ZHPERR = RMDI
        ZHOERR = RMDI
        ZHFERR = RMDI
        ZPFERR = RMDI
        IF(ZHEIG.NE.RMDI)           THEN
          IVFLG  = IHEIFLG
          IVNM   = NVNUMB(  3)

!*          4.3.1       PERSISTENCE ERROR

          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZHPERR)
            IF(ZHPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0SIMTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
              WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 440
            ENDIF
          ENDIF

!*          4.3.2       OBSERVATION ERROR

          IF(ZHEIGER.EQ.RMDI)       THEN
            CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &                  ZLAT,ZLON,
     &                  ZPRES,ZPREFL,
     &                  ZHOERR)
          ELSE
            ZHOERR = ZHEIGER
          ENDIF
          IF(ZHOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SIMTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
            WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 440
          ENDIF

!*          4.3.3       FINAL OBSERVATION ERROR

          IF(LERRPERS)              THEN
            CALL FINOERR(ZHPERR,ZHOERR,ZHFERR)
          ELSE
            ZHFERR = ZHOERR
          ENDIF

!*          4.3.4       PRESSURE ERROR

          ZPFERR = ZHFERR * RPAPM

!*          4.3.5       CREATE BODY ENTRY

          IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0)       GO TO 440
          IDATEV2 = 0
          CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZHEIG  ,
     &     ZHOERR  ,ZHPERR  ,ZHFERR  ,IPFLG   ,IVFLG  ,
     &     IDATEV2 ,
     &     ILEVID                                      )
        ENDIF

!*          4.4         TEMPERATURE

 440    CONTINUE
        ZTPERR = RMDI
        ZTOERR = RMDI
        ZTFERR = RMDI
        IF(ZTEMP.NE.RMDI)           THEN
          IVFLG  = ITEMFLG
          IF(ISURF.EQ.0)              THEN
            IVNM   = NVNUMB(  8)
          ELSE
            IVNM   = NVNUMB( 10)
          ENDIF

!*          4.4.1       PERSISTENCE ERROR

          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZTPERR)
            IF(ZTPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0SIMTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
              WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 450
            ENDIF
          ENDIF

!*          4.4.2       OBSERVATION ERROR

          IF(ZTEMPER.EQ.RMDI)       THEN
            CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,
     &                  ZLAT,ZLON,
     &                  ZPRES,ZPREFL,
     &                  ZTOERR)
          ELSE
            ZTOERR = ZTEMPER
          ENDIF
          IF(ZTOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SIMTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' LAT.        : '',F10.2)') ZLAT
            WRITE(NOUT,'('' LON.        : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 450
          ENDIF

!*          4.4.3       FINAL OBSERVATION ERROR

          IF(LERRPERS)              THEN
            CALL FINOERR(ZTPERR,ZTOERR,ZTFERR)
          ELSE
            ZTFERR = ZTOERR
          ENDIF

!*          4.4.4       CREATE BODY ENTRY

          IF(NMKCMVSE(  8,KCCDSQNO,KCOBSQNO).EQ.0)       GO TO 450
          IDATEV2 = 0
          CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZTEMP  ,
     &     ZTOERR  ,ZTPERR  ,ZTFERR  ,IPFLG   ,IVFLG  ,
     &     IDATEV2 ,
     &     ILEVID                                      )
        ENDIF

!*          4.5         DEW POINT

 450    CONTINUE
        ZDPPERR = RMDI
        ZDPOERR = RMDI
        ZDPFERR = RMDI
        IF(NMKCMVSE(  9,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 460
        IF(ZDEWP.NE.RMDI)           THEN
          IVFLG  = IDPFLG
          IF(ISURF.EQ.0)              THEN
            IVNM   = NVNUMB(  9)
          ELSE
            IVNM   = NVNUMB( 11)
          ENDIF

!*          4.5.1       PERSISTENCE ERROR
!                       (THERE IS NOT ONE)


!*          4.5.2       OBSERVATION ERROR
!                       (THERE IS NOT ONE)


!*          4.5.3       FINAL OBSERVATION ERROR


!*          4.5.4       CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZDEWP  ,
     &     ZDPOERR ,ZDPPERR ,ZDPFERR ,IPFLG   ,IVFLG  ,
     &     IDATEV2 ,
     &     ILEVID                                      )
        ENDIF

!*          4.6         RELATIVE HUMIDITY

 460    CONTINUE
        ZRH     = RMDI
        ZRHPERR = RMDI
        ZRHOERR = RMDI
        ZRHFERR = RMDI
        IF(ZTEMP.NE.RMDI.AND.ZDEWP.NE.RMDI)           THEN

          ZRH    = FOEEWM ( ZDEWP ) / FOEEWM ( ZTEMP )

          IVFLG  = MAX(ITEMFLG,IDPFLG)
          IF(ISURF.EQ.0)               THEN
            IVNM   = NVNUMB(  5)
          ELSE
            IVNM   = NVNUMB(  7)
          ENDIF

!*          4.6.1       PERESISTENCE ERROR
!                       (THERE IS NOT ONE)


!*          4.6.2       OBSERVATION ERROR

          IF(LRHERRMO)       THEN
            ZRHOERR = -0.0015 * ZTEMP + 0.54
            ZRHOERR = MIN(0.18,MAX(0.06,ZRHOERR))
          ELSE
            ZRHOERR = RHERR1
            IF(ZRH  .LT.RRHLIM )  ZRHOERR = RHERR2
            IF(ZTEMP.LT.RRHTLIM)  ZRHOERR = RHERR3
          ENDIF

!*          4.6.3       FINAL OBSERVATION ERROR

          ZRHFERR = ZRHOERR

!*          4.6.4       CREATE BODY ENTRY

          IF(NMKCMVSE(  5,KCCDSQNO,KCOBSQNO).EQ.0)       GO TO 470
          IDATEV2 = 0
          CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZRH    ,
     &     ZRHOERR ,ZRHPERR ,ZRHFERR ,IPFLG   ,IVFLG  ,
     &     IDATEV2 ,
     &     ILEVID                                      )
        ENDIF

!*          4.7         SPECIFIC HUMIDITY

 470    CONTINUE
        ZQ       = RMDI
        ZQPERR   = RMDI
        ZQOERR   = RMDI
        ZQFERR   = RMDI
        ZQERRFRH = RMDI
        ZQERRFP  = RMDI
        ZQERRFT  = RMDI
        IF(NMKCMVSE( 63,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 480
        IF(ZTEMP.EQ.RMDI.OR.ZTFERR .EQ.RMDI.OR.
     &   ZRH  .EQ.RMDI.OR.ZRHFERR.EQ.RMDI.OR.
     &   ZPRES.EQ.RMDI.OR.ZPFERR .EQ.RMDI    )          GO TO 480
        IVNM   = NVNUMB( 63)
        IVFLG  = MAX(ITEMFLG,IDPFLG,IPFLG)

!*          4.7.1       CONVERT RH TO Q

        CALL RH2Q(ZRH,ZRHFERR,ZTEMP,ZTFERR,ZPRES,ZPFERR,
     &   ZQ,ZQERRFRH,ZQERRFP,ZQERRFT           )

!*          4.7.2       PERESISTENCE ERROR


!*          4.7.3       OBSERVATION ERROR


!*          4.7.4       FINAL OBSERVATION ERROR

        IF(LQERRFRH.OR.
     &   LQERRFP .OR.
     &   LQERRFT      )                      THEN
          ZQFERR = 0.
          IF(LQERRFRH)      THEN
            ZQFERR = ZQFERR + ZQERRFRH
          ENDIF
          IF(LQERRFP )      THEN
            ZQFERR = ZQFERR + ZQERRFP
          ENDIF
          IF(LQERRFT )      THEN
            ZQFERR = ZQFERR + ZQERRFT
          ENDIF
        ENDIF

!*          4.7.5       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL TEMPBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZQ     ,
     &   ZQOERR  ,ZQPERR  ,ZQFERR  ,IPFLG   ,IVFLG  ,
     &   IDATEV2 ,
     &   ILEVID                                      )

!*          4.8         UPDATE LEVEL COUNTER

 480    CONTINUE
        INOLEVS = INOLEVS + 1

!*          4.9         CLOSE THE LOOP OVER LEVELS

  490   continue
      ENDDO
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
      END SUBROUTINE SIMTEIN
