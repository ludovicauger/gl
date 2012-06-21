      SUBROUTINE LANTEIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE LANTEIN - PROCESS INPUT LAND TEMPS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT LAND TEMPS

!**   INTERFACE
!     ---------

!        CALL LANTEIN(KN,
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

!        LANTEIN IS CALLED BY SUBROUTINE UPPAIIN

!     METHOD
!     ------

!        THE CMA LAND TEMP RECORD IS BUILT UP FROM THE EXPANDED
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
!        TEMPOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        TEMPBE   - CREATE A CMA TEMP REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBUFRLN  ,NBDRFPOS ,NPELEM   ,NBPREPOS
      USE YOMCMA   , ONLY : NMXNVO   ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,NBITS    ,RADIANS  ,RPAPM    ,
     &            RTT      ,R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RTWAT    ,RTICE    ,RMDI     ,RUPMLIM  ,
     &            RDWMLIM  ,EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,
     &            RELONLIM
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
     &            NTBPABP  ,NTAPABP  ,NTSURBP  ,NTSWLBP  ,NTSTLBP  ,
     &            NCMVAR   ,NCMPPP   ,NCMVNM   ,NCMDEV2  ,NCMFBL   ,
     &            NCMRBLN
      USE YOMMKCMA , ONLY : LQERRFRH ,LQERRFT  ,LQERRFP  ,LERRPERS ,
     &            NMKCMVSE ,NBUFRVSE ,LBIASCV  ,LTBIASC  ,LHBIASC  ,
     &            LBIASCVO
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
      USE YOMOERR  , ONLY : RHERR1   ,RHERR2   ,RHERR3
      USE YOMLIM   , ONLY : RRHLIM   ,RRHTLIM
      USE YOMLVLY  , ONLY : STPRELV
      USE YOMERR   , ONLY : LRHERRMO
      USE YOMNMEV  , ONLY : NR2EVENT ,ND2EVENT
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
     & PVALUES  (KDIM1,KDIM2)

     & ,PREPORT (NMXCRL     ) , PHEADER (NMXHEL     ) , PBODYE  (NMXBEL)

     & ,ZBIASCP (NMXNVO     ) , ZBIASCTO(NMXNVO     ) , ZBIASCTB(NMXNVO)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT  (NMXCRL     ) , KHEADER(NMXHEL     ) , KBODYE(NMXBEL)

     & ,KFLPOS  (KDIM1,KDIM2) , KSBPOS (KDIM1,KDIM2)

     & ,ISTIDST (          8)

     & ,IBENTRYP(NMXNVO     )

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
        WRITE(NOUT,'(''0LANTEIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0LANTEIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0LANTEIN; LON. VALUE OUT OF RANGE;'',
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
     &   IMIN  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0LANTEIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' BUFR YEAR   : '',I10)')   IYEAR
        WRITE(NOUT,'('' BUFR MONTH  : '',I10)')   IMONTH
        WRITE(NOUT,'('' BUFR DAY    : '',I10)')   IDAY
        WRITE(NOUT,'('' BUFR HOUR   : '',I10)')   IHOUR
        WRITE(NOUT,'('' BUFR MINUTE : '',I10)')   IMIN
        WRITE(NOUT,'('' BUFR SECONDE: '',I10)')   ISEC
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

!*          1.1.3       CHECK IF OBS. WANTED

      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,KCOBTYP,KCCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 7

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
        WRITE(NOUT,'(''0LANTEIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.7       GET SONDE TYPE

      ISONDETP  = 3
      ITYPESOND = NMDI
      IF(.NOT.(PVALUES(ISONDETP          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISONDETP          ,KN).LE.RUPMLIM     )) THEN
         ITYPESOND = NINT(PVALUES(ISONDETP,KN))
      ENDIF



!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLQC   = .TRUE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS EXPECTED FOR ALL LAND TEMPS

      IF(.NOT.LLQC)        THEN
        WRITE(NOUT,'(''0LANTEIN; QC NOT PRESENT, BUT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 7
      ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) MAY BE PRESENT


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
!     ENDIF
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
        IF(NBUFRVSE( 47,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 311
        CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZPRES,IPFLG,IPRESCD,ZGEOPAUX,IGAUXFLG,LLBIASCPT)

!*          3.1.1       GET LEVEL INFO.

 311    CONTINUE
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
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE LANTEIN'',
     &                 '' LEVEL INFORMATION MISSING'')')
          WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
        ENDIF


!*          3.2         WIND DIRECTION AND SPEED

        ZDIR    = RMDI
        ZSPD    = RMDI
        IDIFLG  = 0
        ISPFLG  = 0
        LLBIASCWT = .FALSE.
        IF(NBUFRVSE( 48,KBCDSQNO,KBOTSQNO).EQ.0.AND.
     &   NBUFRVSE( 49,KBCDSQNO,KBOTSQNO).EQ.0     )        GO TO 330
        CALL GETWDF (KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZDIR,ZSPD,IDIFLG,ISPFLG,LLBIASCWT)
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
        IF(NBUFRVSE(  3,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 340
        CALL GETHEIG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZHEIG,IHEIFLG,LLBIASCHT)

!*          3.4         AIR TEMPERATURE

 340    CONTINUE
        ZTEMP     = RMDI
        ITEMFLG   = 0
        LLBIASCTT = .FALSE.
        IF(NBUFRVSE(  8,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 350
        CALL GETTEMP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZTEMP,ITEMFLG,LLBIASCTT)

!*          3.5         DEW POINT

 350    CONTINUE
        ZDEWP     = RMDI
        IDPFLG    = 0
        LLBIASCDT = .FALSE.
        IF(NBUFRVSE(  9,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 4
        CALL GETDEWP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZDEWP,IDPFLG,LLBIASCDT)
!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OTPUT TO CMA)
!                       -------------------------------

 4      CONTINUE
        ZWEIGHT = 1.
        ZPREFL  = RMDI

!*          4.0         CHECK IF PRESSURE PRESENT

        IF(ZPRES.EQ.RMDI)               THEN
          WRITE(NOUT,'(''0LANTEIN; PRESSURE'',
     &     '' NOT PRESENT:'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
          GO TO 490
        ENDIF  

!*          4.0.1       UPDATE LEVEL COUNTER

        IF(INOLEVS+1.GT.NMXNVO)       THEN
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE LANTEIN'')')
          WRITE(NOUT,'('' NO. OF LEVELS TOO HIGH'')')
          WRITE(NOUT,'('' EXTRACTION STOPPED'')')
          WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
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

          IF(LERRPERS)              THEN
            CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &                   KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &                   ZWEIGHT,ZUPERR)
            IF(ZUPERR.EQ.RMDI)        THEN
              WRITE(NOUT,'(''0LANTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 420
            ENDIF
          ENDIF

!*          4.1.2       OBSERVATION ERROR

          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRES,ZPREFL,
     &     ZUOERR)
          IF(ZUOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 420
          ENDIF

!*          4.1.3       FINAL OBSERVATION ERROR

          CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.1.4       CREATE BODY ENTRY

          IDATEV2 = 0
          IF(LLBIASCWT)    THEN
            IEVENTNO = ND2EVENT( 1,KCOBSQNO)
            IEVENTVL = 1
            CALL SRGEVENT('SET E',IDATEV2,IEVENTNO,IEVENTVL)
          ENDIF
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
        IF(ZDIR.NE.RMDI.AND.
     &   ZSPD.NE.RMDI    )        THEN
          ZV     = VCOM(ZDIR,ZSPD)
          IVFLG  = MAX(IDIFLG,ISPFLG)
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
              WRITE(NOUT,'(''0LANTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 430
            ENDIF
          ENDIF

!*          4.2.2       OBSERVATION ERROR

          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRES,ZPREFL,
     &     ZVOERR)
          IF(ZVOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 430
          ENDIF

!*          4.2.3       FINAL OBSERVATION ERROR

          CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.2.4       CREATE BODY ENTRY

          IDATEV2 = 0
          IF(LLBIASCWT)    THEN
            IEVENTNO = ND2EVENT( 1,KCOBSQNO)
            IEVENTVL = 1
            CALL SRGEVENT('SET E',IDATEV2,IEVENTNO,IEVENTVL)
          ENDIF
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
              WRITE(NOUT,'(''0LANTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 440
            ENDIF
          ENDIF

!*          4.3.2       OBSERVATION ERROR

          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRES,ZPREFL,
     &     ZHOERR)
          IF(ZHOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 440
          ENDIF

!*          4.3.3       FINAL OBSERVATION ERROR

          CALL FINOERR(ZHPERR,ZHOERR,ZHFERR)

!*          4.3.4       PRESSURE ERROR

          ZPFERR = ZHFERR * RPAPM

!*          4.3.5       CREATE BODY ENTRY

          IF(NMKCMVSE(  3,KCCDSQNO,KCOBSQNO).EQ.0)       GO TO 440
          IDATEV2 = 0
          IF(LLBIASCHT)    THEN
            IEVENTNO = ND2EVENT( 1,KCOBSQNO)
            IEVENTVL = 1
            CALL SRGEVENT('SET E',IDATEV2,IEVENTNO,IEVENTVL)
          ENDIF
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
              WRITE(NOUT,'(''0LANTEIN; PERSISTENCE ERROR'',
     &         '' NOT ASSIGNED,'',
     &         '' HENCE BODY ENTRY NOT CREATED'')')
              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
              WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
              GO TO 450
            ENDIF
          ENDIF

!*          4.4.2       OBSERVATION ERROR

          CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &     ZPRES,ZPREFL,
     &     ZTOERR)
          IF(ZTOERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0LANTEIN; OBSERVATION ERROR'',
     &                   '' NOT ASSIGNED,'',
     &                   '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 450
          ENDIF

!*          4.4.3       FINAL OBSERVATION ERROR

          CALL FINOERR(ZTPERR,ZTOERR,ZTFERR)

!*          4.4.4       CREATE BODY ENTRY

          IF(NMKCMVSE(  8,KCCDSQNO,KCOBSQNO).EQ.0)       GO TO 450
          IDATEV2 = 0
          IF(LLBIASCTT)    THEN
            IEVENTNO = ND2EVENT( 1,KCOBSQNO)
            IEVENTVL = 1
            CALL SRGEVENT('SET E',IDATEV2,IEVENTNO,IEVENTVL)
          ENDIF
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
          IF(LLBIASCDT)    THEN
            IEVENTNO = ND2EVENT( 1,KCOBSQNO)
            IEVENTVL = 1
            CALL SRGEVENT('SET E',IDATEV2,IEVENTNO,IEVENTVL)
          ENDIF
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
        LLDONEBC= .FALSE.
        IF(ZTEMP.NE.RMDI.AND.ZDEWP.NE.RMDI)           THEN
          IVFLG  = MAX(ITEMFLG,IDPFLG)
          IF(ISURF.EQ.0)               THEN
            IVNM   = NVNUMB(  5)
          ELSE
            IVNM   = NVNUMB(  7)
          ENDIF

!*          4.6.1       CALCULATE REL. HUMIFDITY, AND MAYBE BIAS
!                       CORRECTED

          ZRH    = FOEEWM ( ZDEWP ) / FOEEWM ( ZTEMP )

!*          4.6.1.1     BIAS CORRECTION OF Vaisala RS80A SONDES

          IF(LHBIASC)   THEN
            INOBIASCL= 0
            CALL BIASCOR('HUMID',
     &                   LLDONEBC,INOBIASCL,ZBIASCP,ZBIASCTO,ZBIASCTB,
     &                   CLSTID,IMONTH,IDAY,IHOUR,ZLAT,ZLON,ITYPESOND,
     &                   ZTEMP ,ZRH)
          ENDIF

!*          4.6.2       PERESISTENCE ERROR
!                       (THERE IS NOT ONE)


!*          4.6.3       OBSERVATION ERROR

          IF(LRHERRMO)       THEN
            ZRHOERR = -0.0015 * ZTEMP + 0.54
            ZRHOERR = MIN(0.18,MAX(0.06,ZRHOERR))
          ELSE
            ZRHOERR = RHERR1
            IF(ZRH  .LT.RRHLIM )  ZRHOERR = RHERR2
            IF(ZTEMP.LT.RRHTLIM)  ZRHOERR = RHERR3
          ENDIF

!*          4.6.4       FINAL OBSERVATION ERROR

          ZRHFERR = ZRHOERR

!*          4.6.5       CREATE BODY ENTRY

          IF(NMKCMVSE(  5,KCCDSQNO,KCOBSQNO).EQ.0)       GO TO 470
          IDATEV2 = 0
          IF(LLDONEBC) THEN
            IEVENTNO = ND2EVENT( 1,KCOBSQNO)
            IEVENTVL = 1
            CALL SRGEVENT('SET E',IDATEV2              ,
     &                         IEVENTNO,IEVENTVL)
          ENDIF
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
        IF(NMKCMVSE( 63,KCCDSQNO,KCOBSQNO).EQ.0)            GO TO 480
!     IF(ZTEMP.EQ.RMDI.OR.ZTFERR .EQ.RMDI.OR.
!    1   ZRH  .EQ.RMDI.OR.ZRHFERR.EQ.RMDI.OR.
!    2   ZPRES.EQ.RMDI.OR.ZPFERR .EQ.RMDI    )            GO TO 480
        IF(ZTEMP.EQ.RMDI.OR.(LQERRFT .AND.ZTFERR .EQ.RMDI)) GO TO 480
        IF(ZRH  .EQ.RMDI.OR.(LQERRFRH.AND.ZRHFERR.EQ.RMDI)) GO TO 480
        IF(ZPRES.EQ.RMDI.OR.(LQERRFP .AND.ZPFERR .EQ.RMDI)) GO TO 480
        IVNM   = NVNUMB( 63)
        IVFLG  = MAX(ITEMFLG,IDPFLG,IPFLG)

!*          4.7.1       CONVERT RH TO Q

        IF(ZPRES.LE.0.)          THEN
          WRITE(NOUT,'(''0LANTEIN; PREESURE NOT GOOD ENOUGH TO'',
     &     '' CONVERT RH TO Q'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
          GO TO 480  
        ENDIF
        CALL RH2Q(ZRH,ZRHFERR,ZTEMP,ZTFERR,ZPRES,ZPFERR,
     &   ZQ,ZQERRFRH,ZQERRFP,ZQERRFT           )

!*          4.7.2       PERESISTENCE ERROR


!*          4.7.3       OBSERVATION ERROR

        IF(LQERRFRH.OR.
     &   LQERRFP .OR.
     &   LQERRFT      )                      THEN
          ZQOERR = 0.
          IF(LQERRFRH)      THEN
            ZQOERR = ZQOERR + ZQERRFRH
          ENDIF
          IF(LQERRFP )      THEN
            ZQOERR = ZQOERR + ZQERRFP
          ENDIF
          IF(LQERRFT )      THEN
            ZQOERR = ZQOERR + ZQERRFT
          ENDIF
        ENDIF

!*          4.7.4       FINAL OBSERVATION ERROR

        CALL FINOERR(ZQPERR,ZQOERR,ZQFERR)

!*          4.7.5       CREATE BODY ENTRY

        IDATEV2 = 0
        IF(LLDONEBC) THEN
          IEVENTNO = ND2EVENT( 1,KCOBSQNO)
          IEVENTVL = 1
          CALL SRGEVENT('SET E',IDATEV2              ,
     &                       IEVENTNO,IEVENTVL)
        ENDIF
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

!*          5.1.3       UPDATE REPORT EVENT 2 (FOR OLD STYLE Z BIAS
!                       CORRECTEION)

        IF(LLBIAS.AND.LBIASCVO) THEN
          IEVENTNO = NR2EVENT( 1,KCOBSQNO)
          IEVENTVL = 1
          CALL SRGEVENT('SET E',KHEADER(IEV2WR ),IEVENTNO,IEVENTVL)
        ENDIF

!*          5.1.4       UPDATE REPORT EVENT 2 (FOR HUMIDITY BIAS
!                       CORRECTEION)

        IF(LHBIASC)             THEN
          IEVENTNO = NR2EVENT( 3,KCOBSQNO)
          IEVENTVL = 1
          CALL SRGEVENT('SET E',KHEADER(IEV2WR ),IEVENTNO,IEVENTVL)
        ENDIF

!*          5.1.5       REPLACE OPTIONAL PART OF HEADER

        CALL TEMPOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &               KHEADER ,PHEADER         ,KHEADERL,
     &               INSSPEC ,KHEADER(IEV2WR )                   )

!*          5.2         RE-STORE HEADER INTO THE REPORT'S ARRAY

      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          5.3         OUTPUT CMA REPORT LENGTH

      KREPLEN = IREPLEN

!*          5.4         CMA REPORT CREATED SWITCH

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        6.             BIAS CORRECTION
!                       ---------------

 6    CONTINUE
      IF(LBIASCV)   THEN

!*          6.1         TEMPERATURE BIAS CORRECTION

        IF(LTBIASC)   THEN

!*          6.1.0       PREPARE

          DO JSLEV = 1 , NMXNVO
            IBENTRYP(JSLEV) = RMDI
            ZBIASCP (JSLEV) = RMDI
            ZBIASCTO(JSLEV) = RMDI
            ZBIASCTB(JSLEV) = RMDI
          ENDDO

!*          6.1.1       EXTRACT NECESSSARY PARAMETERS:
!                       1. PRESSURES
!                       2. TEMPERARTURES

          INOBIASCL = 0
          ISTART    = KREPORT(NCMHLN)
          IEND      = KREPORT(NCMRLN) - 1
          ISKIP     = MAX(1,KREPORT(NCMBLN))
          ICMAPO    = KREPORT(NCMHLN)
          DO JBODE  = ISTART,IEND,ISKIP
            IF(KREPORT(ICMAPO+NCMVNM).EQ.NVNUMB( 8))  THEN
              INOBIASCL = INOBIASCL + 1
              IBENTRYP(INOBIASCL) = ICMAPO
              ZBIASCTO(INOBIASCL) = PREPORT(ICMAPO+NCMVAR)
              ZBIASCP (INOBIASCL) = PREPORT(ICMAPO+NCMPPP)
            ENDIF
            ICMAPO=ICMAPO+KREPORT(NCMBLN)
          ENDDO

!*          6.1.2       BIAS CORRECTION (MET. OPS. INTERFACE)

          LLDONEBC = .FALSE.
          CALL BIASCOR('TEMPR',
     &                 LLDONEBC,INOBIASCL,ZBIASCP,ZBIASCTO,ZBIASCTB,
     &                 CLSTID,IMONTH,IDAY,IHOUR,ZLAT,ZLON,ITYPESOND,
     &                 ZDUMMY,ZDUMMY)

!*          6.1.3       SPREAD BIAS CORRECTED VALUES BACK

          IF(LLDONEBC) THEN
            DO JBODR = 1 , INOBIASCL 
              IBODP = IBENTRYP(JBODR)
              IF(ZBIASCTB(JBODR).NE.RMDI)     THEN
                 PREPORT(IBODP+NCMVAR) = ZBIASCTB(JBODR)
                 IEVENTNO = ND2EVENT( 1,KCOBSQNO)
                 IEVENTVL = 1
                 IEV2WD   = NCMFBL + NCMRBLN +
     &                      NCMDEV2(KCCDSQNO,KCOBSQNO)
                 CALL SRGEVENT('SET E',KREPORT(IBODP+IEV2WD),
     &                         IEVENTNO,IEVENTVL)
              ENDIF
            ENDDO
          ENDIF

!*          6.1.4       UPDATE REPORT EVENT 2 (FOR BIAS CORRECTED
!                       VALUES)

          IEVENTNO = NR2EVENT( 2,KCOBSQNO)
          IEVENTVL = 1
          CALL SRGEVENT('SET E',KHEADER(IEV2WR ),IEVENTNO,IEVENTVL)

!*          6.1.5       REPLACE OPTIONAL PART OF HEADER

          CALL TEMPOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &                 KHEADER ,PHEADER         ,KHEADERL,
     &                 INSSPEC ,KHEADER(IEV2WR )                   )

!*          6.1.6       RE-STORE HEADER INTO THE REPORT'S ARRAY

          CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 7    CONTINUE
      IF(LDMESAGE)           THEN
        WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

      RETURN
      END SUBROUTINE LANTEIN
