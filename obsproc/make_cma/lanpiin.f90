      SUBROUTINE LANPIIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE LANPIIN - PROCESS INPUT LAND PILOTS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT LAND PILOTS

!**   INTERFACE
!     ---------

!        CALL LANPIIN(KN,
!                     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                     KFLPOS,KSBPOS,KLIM,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                     LDMESAGE,LDTAKEN,
!                     PREPORT,KREPORT,KREPLEN,KREPSQN,
!                     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                       KBODYETL )
!     WHERE:
!            KN      = BUFR REPORT NO.
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB-TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO= BUFR SUB-TYPE SQ. NO.
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KCOTSQNO= CMA OBS. TYPE SQ. NO.
!            KCCDSQNO= CMA CODE TYPE SQ. NO.
!            KFLPOS  = BUFR FLAG POSITIONS
!            KSBPOS  = BUFR SUBSTITUTION VALUES POSITIONS
!            KLIM    = REPORT'S LENGTH
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  = EXPANDED CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDMESAGE= OUTPUT MESSAGE SWITCH
!            LDTAKEN = BUFR REPORT TAKEN (CMA REPORT CREATED) SWITCH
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

!        LANPIIN IS CALLED BY SUBROUTINE UPPAIIN

!     METHOD
!     ------

!        THE CMA LAND PILOT RECORD IS BUILT UP FROM THE EXPANDED
!     BUFR ARRAYS.

!     EXTERNALS
!     ---------

!        REPSEL   - REPORT SELECTION
!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        RDBRFLG  - GET/CONVERT RDB BUFR REPORT FLAGS TO CMA ONES
!        GETREPP  - GET/CONVERT RDB BUFR REPORT PARAMETERS
!        GETPRES  - GET OBSERVED PRESSURE
!        GETWDF   - GET OBSERVED WIND DIRECTION/SPEED AND THEIR FLAGS
!        GETTEMP  - GET OBSERVED TEMPERATURE
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        PILOTOHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        PILOTBE  - CREATE A CMA PILOT REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBUFRLN  ,NBDRFPOS ,NPELEM   ,NBPREPOS
      USE YOMCMA   , ONLY : NMXNVO   ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,NBITS    ,RADIANS  ,RG       ,
     &            RTT      ,R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RTWAT    ,RTICE    ,RMDI     ,RUPMLIM  ,
     &            RDWMLIM  ,EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,
     &            RELONLIM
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
      USE YOMCMBDY , ONLY : NPMWLBP  ,NPTROBP  ,NPDPABP  ,NPCPABP  ,
     &            NPBPABP  ,NPAPABP  ,NPSURBP  ,NPSWLBP  ,NPSTLBP
      USE YOMMKCMA , ONLY : LERRPERS ,NMKCMVSE ,NBUFRVSE
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
      USE YOMLVLY  , ONLY : STPRELV
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

      REAL
     & PVALUES(KDIM1,KDIM2)

     & ,PREPORT(NMXCRL     ) , PHEADER(NMXHEL     ) , PBODYE(NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL     ) , KHEADER(NMXHEL     ) , KBODYE(NMXBEL)

     & ,KFLPOS (KDIM1,KDIM2) , KSBPOS (KDIM1,KDIM2)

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
!                       EXTRACTION FROM BUFR REPORT
!                       ---------------------------


!*          1.1         GET OBS. PARAMETERS FROM BUFR "HEADER"

      ZLAT   = RMDI
      ZLON   = RMDI
      IYEAR  = NMDI
      IMONTH = NMDI
      IDAY   = NMDI
      IHOUR  = NMDI
      IMIN   = NMDI
      ISEC   = NMDI
      CLSTID = '        '
      ISTID  = 0
      CALL GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &             KN,
     &             PVALUES,CDVALS,KDIM1,KDIM2,
     &             IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,CLSTID,ISTID,
     &             ZLAT,ZLON,ZALT)

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

      IF(ZLAT  .EQ.RMDI.OR.
     &   ZLON  .EQ.RMDI    )                 THEN
        WRITE(NOUT,'(''0LANPIIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0LANPIIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0LANPIIN; LON. VALUE OUT OF RANGE:'',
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
     &   IMIN  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0LANPIIN; DATE OR TIME MISSING,'',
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

!*          1.1.3       CHECK IF OBS. WANTED

      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,KCOBTYP,KCCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 6

!*          1.1.4       SYNOPTIC DATE/TIME AND EXACT TIME

      IOBDATE = 0
      IOBTIME = 0
      CALL OBSDTTM(IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,
     &             IOBDATE,IOBTIME)

!*          1.1.5       TIME DIFFERENCE; IF 3D VAR CHECK IF TIME
!                       DIFFERENCE WITHIN DATA TIME WINDOW

      ITMO100 = IOBTIME / 100
      ZTIMDIF = 0.
      CALL TIMDIF(IOBDATE,ITMO100,ZTIMDIF)

      ZLEFTTM = REAL(NTBMAR)
      ZRIGHTM = REAL(NTFMAR)
      IF(ZTIMDIF.LT.ZLEFTTM.OR.
     &   ZTIMDIF.GT.ZRIGHTM    )      THEN
        WRITE(NOUT,'(''0LANPIIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.7       GET ?


!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLQC   = .TRUE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS EXPECTED FOR ALL LAND PILOT

      IF(.NOT.LLQC)        THEN
        WRITE(NOUT,'(''0LANPIIN; QC NOT PRESENT, BUT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) NOT EXPECTED

      IF(LLBIAS)           THEN
        WRITE(NOUT,'(''0LANPIIN; BIAS CORR. (SUB. VAL.) PRESENT,'',
     &   '' BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.3         REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)

      IDTFLG = 0
      ITMFLG = 0
      ILTFLG = 0
      ILNFLG = 0
      IALFLG = 0
      CALL RDBRFLG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &             KN,PVALUES,KDIM1,KDIM2,
     &             LLQC,LLBIAS,IDTFLG,ITMFLG,ILTFLG,ILNFLG,IALFLG  )
!*
!-----------------------------------------------------------------------

!        2.             CMA OBSERVATION HEADER
!                       ----------------------


!*          2.0         STATISTICS

!     KREPSQN = KREPSQN + 1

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
      CALL OBINSSP(ZLAT,ZLON,
     &             KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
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


!*          2.4.1       IN CASE OF LAND PILOT ONLY OPTIONAL INFO.
!                       IS INSTRUMENT SPECIFICATION (ALREADY FOUND)


!*          2.5         FILL UP OPTIONAL HEADER PART

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL PILOTOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &              KHEADER ,PHEADER         ,KHEADERL,
     &              INSSPEC ,KHEADER(IEV2WR )                   )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

      INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        3.             OBSERVATION VARIABLES AND THEIR FLAGS
!                       -------------------------------------
!                       EXTRACTION FROM BUFR REPORT
!                       ---------------------------


!*          3.0         LOOP OVER LEVELS


!*          3.0.1       FIND OUT:
!                       1. DELAYED REPLICTION FACTOR
!                       2. HOW MANY LEVELS
!                       3. NO. OF ELEMENTS PER LEVEL

      IDELRPF = NBDRFPOS(KBCDSQNO,KBOTSQNO)

      ILEVELS = 0
      IF(.NOT.(PVALUES(IDELRPF,KN).GE.RDWMLIM.AND.
     &         PVALUES(IDELRPF,KN).LE.RUPMLIM     ))  THEN
        ILEVELS = NINT(PVALUES(IDELRPF,KN))
      ENDIF

      ILIM    = NBUFRLN (KBCDSQNO,KBOTSQNO)
      ILVLNI  = ILIM - IDELRPF
      IPRESS  = NBPREPOS(KBCDSQNO,KBOTSQNO)

!*          3.0.2       START THE LOOP OVER LEVELS

      DO JLEV = 1 , ILEVELS
        IOFFSET = (JLEV-1)*ILVLNI
        IPRES   = IPRESS + IOFFSET
        ISIGW   = 0
        ISIGT   = 0
        IMAXW   = 0
        ITROP   = 0
        ISTND   = 0
        ISURF   = 0

!*          3.1         PRESSURE AND ITS FLAG

        ZPRES     = RMDI
        IPFLG     = 0
        IPRESCD   = NMDI
        ZGEOPAUX  = RMDI
        IGAUXFLG  = 0
        LLBIASCPT = .FALSE.
        IF(NBUFRVSE( 47,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 320
        CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZPRES,IPFLG,IPRESCD,ZGEOPAUX,IGAUXFLG,LLBIASCPT)

!*          3.1.1       GET LEVEL INFO.

        ILEVINF = IPRES + 1
        IF(.NOT.(PVALUES(ILEVINF,KN).GE.RDWMLIM.AND.
     &           PVALUES(ILEVINF,KN).LE.RUPMLIM     ))  THEN
          IVSS    = NINT(PVALUES(ILEVINF,KN))
          IF(IVSS.NE.NBITS ( 7))    THEN
            ISIGW=IBITS(IVSS,1,1)
            ISIGT=IBITS(IVSS,2,1)
            IMAXW=IBITS(IVSS,3,1)
            ITROP=IBITS(IVSS,4,1)
            ISTND=IBITS(IVSS,5,1)
            ISURF=IBITS(IVSS,6,1)
          ENDIF
        ELSE
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE LANPIIN'',
     &                 '' LEVEL INFORMATION MISSING'')')
          WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
        ENDIF


!*          3.2         WIND DIRECTION AND SPEED

 320    CONTINUE
        ZDIR      = RMDI
        ZSPD      = RMDI
        IDIFLG    = 0
        ISPFLG    = 0
        LLBIASCWT = .FALSE.
        IF(NBUFRVSE( 48,KBCDSQNO,KBOTSQNO).EQ.0.AND.
     &   NBUFRVSE( 49,KBCDSQNO,KBOTSQNO).EQ.0     )        GO TO 330
        CALL GETWDF (KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZDIR,ZSPD,IDIFLG,ISPFLG,LLBIASCWT)
        IF(NBUFRVSE( 48,KBCDSQNO,KBOTSQNO).EQ.0) THEN
          ZDIR    = RMDI
          IDIFLG  = 0
        ENDIF
        IF(NBUFRVSE( 49,KBCDSQNO,KBOTSQNO).EQ.0) THEN
          ZSPD    = RMDI
          ISPFLG  = 0
        ENDIF

!*          3.3         GET HEIGHT

 330    CONTINUE
        ZHEIG     = RMDI
        IHEIFLG   = 0
        LLBIASCHT = .FALSE.
        IF(NBUFRVSE(  3,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 4
        CALL GETHEIG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZHEIG,IHEIFLG,LLBIASCHT)
!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OTPUT TO CMA)
!                       -------------------------------

 4      CONTINUE
        ZWEIGHT = 1.
        ZPREFL  = RMDI

!*          4.0         CHECK IF PRESSURE/HEIGHT PRESENT

        IF(ZPRES.EQ.RMDI.AND.
     &   ZHEIG.EQ.RMDI    )           THEN
          WRITE(NOUT,'(''0LANPIIN; BOTH PRESSURE AND'',
     &     '' HEIGHT NOT PRESENT:'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' BUFR LATIT.: '',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI.: '',F10.2)') ZLON
          GO TO 450
        ENDIF  

!*          4.0.1       UPDATE LEVEL COUNTER

        IF(INOLEVS+1.GT.NMXNVO)       THEN
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE LANPIIN'')')
          WRITE(NOUT,'('' NO. OF LEVELS TOO HIGH'')')
          WRITE(NOUT,'('' EXTRACTION STOPED'')')
          WRITE(NOUT,'('' BUFR LATIT.: '',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI.: '',F10.2)') ZLON
          GO TO 5
        ENDIF

!*          4.0.2       SET REFERENCE VALUE

        IF(ZPRES.NE.RMDI)        THEN
          ZREFVAL = ZPRES
          IREFFLG = IPFLG
          IVERCO  = NPRESVC
        ELSE
          ZREFVAL = ZHEIG
          IREFFLG = IHEIFLG
          IVERCO  = NHEIGVC
        ENDIF

!*          4.0.3       IN CASE OF HEIGHT REFERENCE FIND OUT
!                       PRESSURE

        ZPRESAU  = ZPRES
        IPAUFLG  = IPFLG
        IF(IVERCO.EQ.NHEIGVC)     THEN
          ZHEIGOG = ZHEIG / RG
          CALL Z2PICAO(ZHEIGOG,ZPRESAU)
          ZPRESAU = ZPRESAU * 100.
          IPAUFLG = IHEIFLG
        ENDIF

!*          4.0.4       IF STANDARD LEVEL SEE WHICH PART

        IAPART = 0
        IBPART = 0
        ICPART = 0
        IDPART = 0
        IF(ZPRESAU.GE.STPRELV(10))            THEN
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

!*          4.0.5       STORE LEVEL ID.

        ILEVID = 0
        ILEVID = INSERT(ILEVID,IMAXW ,NPMWLBP)
        ILEVID = INSERT(ILEVID,ITROP ,NPTROBP)
        ILEVID = INSERT(ILEVID,IDPART,NPDPABP)
        ILEVID = INSERT(ILEVID,ICPART,NPCPABP)
        ILEVID = INSERT(ILEVID,IBPART,NPBPABP)
        ILEVID = INSERT(ILEVID,IAPART,NPAPABP)
        ILEVID = INSERT(ILEVID,ISURF ,NPSURBP)
        ILEVID = INSERT(ILEVID,ISIGW ,NPSWLBP)
        ILEVID = INSERT(ILEVID,ISIGT ,NPSTLBP)

!*          4.1         U COMPONENT

        ZU     = RMDI
        IF(NMKCMVSE(  1,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 420  
        IF(ZDIR.NE.RMDI.AND.
     &   ZSPD.NE.RMDI     )        THEN
          ZU     = UCOM(ZDIR,ZSPD)
          IVFLG  = MAX(IDIFLG,ISPFLG)
          IF(ISURF.EQ.0)               THEN
            IVNM   = NVNUMB(  1)
          ELSE
            IVNM   = NVNUMB( 56)
          ENDIF

!*          4.1.1       PERSISTENCE ERROR

          ZUPERR  = RMDI
          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZUPERR)
            IF(ZUPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0LANPIIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
              GO TO 420
            ENDIF
          ENDIF

!*          4.1.2       OBSERVATION ERROR

          ZUOERR  = RMDI
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZUOERR)
          IF(ZUOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANPIIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
            GO TO 420
          ENDIF

!*          4.1.3       FINAL OBSERVATION ERROR

          ZUFERR = RMDI
          CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.1.4       CREATE BODY ENTRY

          IDATEV2 = 0
          CALL PILOTBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,IVERCO  ,ZREFVAL ,RMDI    ,ZU      ,
     &     ZUOERR  ,ZUPERR  ,ZUFERR  ,IREFFLG ,IVFLG   ,
     &     IDATEV2 ,
     &     ILEVID                                       )
        ENDIF

!*          4.2         V COMPONENT

 420    CONTINUE
        ZV     = RMDI
        IF(NMKCMVSE(  2,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 430  
        IF(ZDIR.NE.RMDI.AND.
     &   ZSPD.NE.RMDI     )        THEN
          ZV     = VCOM(ZDIR,ZSPD)
          IVFLG  = MAX(IDIFLG,ISPFLG)
          IF(ISURF.EQ.0)               THEN
            IVNM   = NVNUMB(  2)
          ELSE
            IVNM   = NVNUMB( 57)
          ENDIF

!*          4.2.1       PERSISTENCE ERROR

          ZVPERR  = RMDI
          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZVPERR)
            IF(ZVPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0LANPIIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
              GO TO 430
            ENDIF
          ENDIF

!*          4.2.2       OBSERVATION ERROR

          ZVOERR  = RMDI
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZVOERR)
          IF(ZVOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANPIIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
            GO TO 430
          ENDIF

!*          4.2.3       FINAL OBSERVATION ERROR

          ZVFERR = RMDI
          CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.2.4       CREATE BODY ENTRY

          IDATEV2 = 0
          CALL PILOTBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,IVERCO  ,ZREFVAL ,RMDI    ,ZV      ,
     &     ZVOERR  ,ZVPERR  ,ZVFERR  ,IREFFLG ,IVFLG   ,
     &     IDATEV2 ,
     &     ILEVID                                       )
        ENDIF

!*          4.3         HEIGHT

 430    CONTINUE
        IF(ZPRES.EQ.RMDI)                                 GO TO 450
        IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 450
        IF(ZHEIG.NE.RMDI)           THEN
          IVFLG  = IHEIFLG
          IVNM   = NVNUMB(  3)

!*          4.3.1       PERSISTENCE ERROR

          ZHPERR = RMDI
          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRESAU,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZHPERR)
            IF(ZHPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0LANPIIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
              GO TO 450
            ENDIF
          ENDIF

!*          4.3.2       OBSERVATION ERROR

          ZHOERR = RMDI
          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRESAU,ZPREFL,
     &     ZHOERR)
          IF(ZHOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANPIIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRESAU
            GO TO 450
          ENDIF

!*          4.3.3       FINAL OBSERVATION ERROR

          ZHFERR = RMDI
          CALL FINOERR(ZHPERR,ZHOERR,ZHFERR)

!*          4.3.4       CREATE BODY ENTRY

          IDATEV2 = 0
          CALL PILOTBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,IVERCO  ,ZREFVAL ,RMDI    ,ZHEIG   ,
     &     ZHOERR  ,ZHPERR  ,ZHFERR  ,IREFFLG ,IVFLG   ,
     &     IDATEV2 ,
     &     ILEVID                                       )
        ENDIF

!*          4.4         UPDATE LEVEL COUNTER

        INOLEVS = INOLEVS + 1

!*          4.5         CLOSE THE LOOP OVER LEVELS

  450   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------

 5    CONTINUE

!*          5.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          5.1.1       LEN. OF REPRT'S INTEGER PART

      IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          5.1.2       UPDATE A FEW HEADER PARAMETERS (FIXED PART)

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
        WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

      RETURN
      END SUBROUTINE LANPIIN
