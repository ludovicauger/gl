      SUBROUTINE SATAMIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SATAMIN - PROCESS INPUT SATAM (AMV)

!        D. VASILJEVIC      ECMWF     12/12/97

!     PURPOSE
!     -------

!        PROCESS INPUT SATOB AMV

!**   INTERFACE
!     ---------

!        CALL SATAMIN(KN,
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

!        SATAMIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        THE CMA SATAM RECORD IS BUILT UP FROM THE EXPANDED BUFR ARRAYS.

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
!        SATAMOHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        SATOBBE  - CREATE A CMA SATOB REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPELEM   ,NBCCMPOS ,NBSIPPOS ,NBSPTPOS ,
     &                      NBQISNUM ,NBQD1POS ,NBQD2POS ,NBQD3POS 
      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMBOCTP , ONLY : NBOTSATO ,NBSOST87
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC   ,
     &            RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMNMCOD , ONLY : NPRESVC
      USE YOMLIM   , ONLY : NSTBSID5
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMMKCMA , ONLY : LERRPERS ,LAMRDBQC,NMKCMVSE ,NBUFRVSE
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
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
     & PVALUES(KDIM1,KDIM2)  ,
     & PQIVAL (KDIM1,KDIM2,NBQISNUM(KBOTSQNO))

     & ,PREPORT(NMXCRL     ) , PHEADER(NMXHEL     ) , PBODYE(NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL     ) , KHEADER(NMXHEL     ) , KBODYE(NMXBEL)

     & ,KFLPOS (KDIM1,KDIM2), KSBPOS (KDIM1,KDIM2) ,KQIPOS (KDIM1,KDIM2)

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
      ISTID  = NMDI
      CALL GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &             KN,
     &             PVALUES,CDVALS,KDIM1,KDIM2,
     &             IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,CLSTID,ISTID,
     &             ZLAT,ZLON,ZALT)

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

      IF(ZLAT  .EQ.RMDI.OR.
     &   ZLON  .EQ.RMDI    )                 THEN
        WRITE(NOUT,'(''0SATAMIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0SATAMIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SATAMIN; LON. VALUE OUT OF RANGE;'',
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
        WRITE(NOUT,'(''0SATAMIN; DATE OR TIME MISSING,'',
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
        WRITE(NOUT,'(''0SATAMIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.6       STATION ID.


!*          1.1.6.1     CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.6.2     CHECK IF KNOWN SAT. ID.


!*          1.1.6.2.1   CHECK FOR SIMULATED ID. (999)

      IF(ISTID.EQ.999)             GO TO 117

!*          1.1.6.2.2   CHECK FOR REGULAR ID.s

      IF(ISTID.LT.       0.OR.
     &   ISTID.GE.NSTBSID5    )    THEN
        WRITE(NOUT,'(''0SATAMIN; UNKNOWN SAT. ID.;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' SATELLITE ID.:'',I10,1X,A)')   ISTID,CLSTID
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.7       GET:
!                       1. CLOUD MOTION COMP. METHOD
!                       2. INS. DATA USED IN PROC.

 117  CONTINUE

!*          1.1.7.1     CLOUD MOTION COMP. METHOD

      ZCLMCM = RMDI
      IF(  KBOBTYP.EQ.NBOTSATO  .AND.
     &   ( KBCDTYP.EQ.NBSOST87 )     )   THEN
        IF(NBCCMPOS(KBCDSQNO).EQ.NMDI)     THEN
          WRITE(NOUT,'(''0SATAMIN; CLOUD MOTION COMP.'',
     &     '' METHOD POS. NOT DEFINED'')')
          CALL ENDRUN
        ELSE
          IF(.NOT.(PVALUES(NBCCMPOS(KBCDSQNO),KN).GE.RDWMLIM
     &     .AND.
     &     PVALUES(NBCCMPOS(KBCDSQNO),KN).LE.RUPMLIM)) THEN
            ZCLMCM = PVALUES(NBCCMPOS(KBCDSQNO),KN)
          ENDIF
        ENDIF
      ENDIF

!*          1.1.7.2     INS. DATA USED IN PROC.

      ZIDUIP = RMDI
      IF(KBOBTYP.EQ.NBOTSATO.AND.
     &   KBCDTYP.EQ.NBSOST87     )       THEN
        IF(NBSIPPOS(KBCDSQNO).EQ.NMDI)     THEN
          WRITE(NOUT,'(''0SATAMIN; INS. DATA USED'',
     &     '' IN PROC. NOT DEFINED'')')
          CALL ENDRUN
        ELSE
          IF(.NOT.(PVALUES(NBSIPPOS(KBCDSQNO),KN).GE.RDWMLIM
     &     .AND.
     &     PVALUES(NBSIPPOS(KBCDSQNO),KN).LE.RUPMLIM)) THEN
            ZIDUIP = PVALUES(NBSIPPOS(KBCDSQNO),KN)
          ENDIF
        ENDIF
      ENDIF

!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLMQC   = .TRUE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLMQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS EXPECTED FOR ALL SATAMS

      IF( (.NOT.LLMQC) )        THEN
        WRITE(NOUT,'(''0SATAMIN; QC NOT PRESENT, BUT EXPECTED'',
     &   '' FOR ALL SATAMS;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.2.2       MAP QUALITY INDICATOR SECTIONS

      ZAMQI1 = RMDI
      ZAMQI2 = RMDI
      ZAMQI3 = RMDI

      IF(NBQISNUM(KBCDSQNO).EQ.NMDI)     THEN
        WRITE(NOUT,'(''0SATAMIN; NUMBER QI SECTIONS'',
     &   '' NOT DEFINED'')')
        CALL ENDRUN
      ENDIF
      KQI = NBQISNUM(KBCDSQNO) 

      CALL QCCMMAP(LLMQC,KQIPOS,PQIVAL,KQI,KDATIN,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.3       MULTIPLE QI SECTIONS EXPECTED

      IF( (.NOT.LLMQC) )        THEN
        WRITE(NOUT,'(''0SATAMIN; QC MULTIPLE QI NOT PRESENT'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(NBQD1POS(KBCDSQNO).EQ.NMDI)     THEN
        WRITE(NOUT,'(''0SATAMIN; QUALITY INDICATOR 1'',
     &   '' NOT DEFINED'')')
        CALL ENDRUN
      ENDIF
      IF(NBQD2POS(KBCDSQNO).EQ.NMDI)     THEN
        WRITE(NOUT,'(''0SATAMIN; QUALITY INDICATOR 2'',
     &   '' NOT DEFINED'')')
        CALL ENDRUN
      ENDIF
      IF(NBQD3POS(KBCDSQNO).EQ.NMDI)     THEN
        WRITE(NOUT,'(''0SATAMIN; QUALITY INDICATOR 3'',
     &   '' NOT DEFINED'')')
        CALL ENDRUN
      ENDIF

      ZAMQI1 = PQIVAL( KQIPOS( NBQD1POS(KBCDSQNO),KN) ,KN,1)
      ZAMQI2 = PQIVAL( KQIPOS( NBQD2POS(KBCDSQNO),KN) ,KN,2)
      ZAMQI3 = PQIVAL( KQIPOS( NBQD3POS(KBCDSQNO),KN) ,KN,3)

!*          1.2.4       POSITIVE QI VALUES EXPECTED

      IF( (ZAMQI1.LT. 0.) .OR. (ZAMQI1.GE.NMDI) .OR.
     &    (ZAMQI2.LT. 0.) .OR. (ZAMQI2.GE.NMDI) .OR.
     &    (ZAMQI3.LT. 0.) .OR. (ZAMQI3.GE.NMDI)      )  THEN
        WRITE(NOUT,'(''0SATAMIN; QI VALUES NOT REASONABLE'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' ZAMQI1,-2,-3'',3(E11.4) )') ZAMQI1,ZAMQI2,
     &     ZAMQI3
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.2.5       BIAS CORRECTION (SUB. VALUES) ARE NOT EXPECTED

      IF(LLBIAS)           THEN
        WRITE(NOUT,'(''0SATAMIN; BIAS CORR. (SUB. VAL.) PRESENT,'',
     &   '' BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.2.6       SWITCH TO DERIVE FLAGS FROM RDB QC 

      LLAQC   = .FALSE.
      IF( LAMRDBQC ) THEN
        LLAQC = LLMQC 
      ENDIF
       

!*          1.3         REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)

      IDTFLG = 0
      ITMFLG = 0
      ILTFLG = 0
      ILNFLG = 0
      IALFLG = 0
      CALL RDBRFLG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &             KN,PVALUES,KDIM1,KDIM2,
     &             LLAQC,LLBIAS,IDTFLG,ITMFLG,ILTFLG,ILNFLG,IALFLG  )
!*
!-----------------------------------------------------------------------

!        2.             OBSERVATION VARIABLES AND THEIR FLAGS
!                       -------------------------------------
!                       EXTRACTION FROM BUFR REPORT
!                       ---------------------------

      IOFFSET = 0

!*          2.1         PRESSURE AND ITS FLAG

      ZPRES     = RMDI
      IPFLG     = 0
      IPRESCD   = NMDI
      ZGEOP     = RMDI
      IGFLG     = 0
      LLBIASCPT = .FALSE.
      IF(NBUFRVSE( 47,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 220
      CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &             KN,PVALUES,KDIM1,KDIM2,
     &             LLAQC,LLBIAS,IOFFSET,
     &             ZPRES,IPFLG,IPRESCD,ZGEOP,IGFLG,LLBIASCPT)

!*          2.2         WIND DIRECTION AND SPEED

 220  CONTINUE
      ZDIR      = RMDI
      ZSPD      = RMDI
      IDIFLG    = 0
      ISPFLG    = 0
      LLBIASCWT = .FALSE.
      IF(NBUFRVSE( 48,KBCDSQNO,KBOTSQNO).EQ.0.AND.
     &   NBUFRVSE( 49,KBCDSQNO,KBOTSQNO).EQ.0     )        GO TO 230
      CALL GETWDF(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &            KN,PVALUES,KDIM1,KDIM2,
     &            LLAQC,LLBIAS,IOFFSET,
     &            ZDIR,ZSPD,IDIFLG,ISPFLG,LLBIASCWT)

!*          2.3         AIR TEMPERATURE

 230  CONTINUE
      ZTEMP     = RMDI
      ITEMFLG   = 0
      LLBIASCTT = .FALSE.
      IF(NBUFRVSE(  8,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 3
      CALL GETTEMP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &             KN,PVALUES,KDIM1,KDIM2,
     &             LLAQC,LLBIAS,IOFFSET,ZTEMP,ITEMFLG,LLBIASCTT)
!*
!-----------------------------------------------------------------------

!        3.             CMA OBSERVATION HEADER
!                       ----------------------

 3    CONTINUE

!*          3.0         STATISTICS

!     KREPSQN = KREPSQN + 1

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
      CALL OBINSSP(ZLAT,ZLON,
     &             KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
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


!*          3.4.1       IN CASE OF SATAM ONLY OPTIONAL INFO.
!                       IS INSTRUMENT SPECIFICATION (ALREADY FOUND)


!*          3.5         FILL UP OPTIONAL HEADER PART

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      CALL SATAMOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &              KHEADER ,PHEADER         ,KHEADERL,
     &              INSSPEC ,KHEADER(IEV2WR ),
     &              ZCLMCM  ,ZIDUIP          ,
     &              ZAMQI1  ,ZAMQI2          ,ZAMQI3             )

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

!*          4.0         CHECK IF PRESSURE PRESENT

      IF(ZPRES.EQ.RMDI)                   THEN
        WRITE(NOUT,'('' SATAMIN; PRESSURE MISSING, HENCE'',
     &   '' BODY ENTRIES NOT CREATED'')')
        WRITE(NOUT,'('' BUFR LATIT.: '',F10.2)') ZLAT
        WRITE(NOUT,'('' BUFR LONGI.: '',F10.2)') ZLON
        GO TO 5
      ENDIF

!*          4.1         U COMPONENT

      ZU     = RMDI
      IF(NMKCMVSE(  1,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 420
      IF(ZDIR.NE.RMDI.AND.
     &   ZSPD.NE.RMDI    )        THEN
        ZU     = UCOM(ZDIR,ZSPD)
        IVFLG  = MAX(IDIFLG,ISPFLG)
        IVNM   = NVNUMB(  1)

!*          4.1.1       PERSISTENCE ERROR

        ZUPERR  = RMDI
        IF(LERRPERS)           THEN
          CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZUPERR)
          IF(ZUPERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SATAMIN; PERSISTENCE ERROR'',
     &       '' NOT ASSIGNED,'',
     &       '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 420
          ENDIF
        ENDIF

!*          4.1.2       OBSERVATION ERROR

        ZUOERR  = RMDI
        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &   ZPRES,ZPREFL,
     &   ZUOERR)
        IF(ZUOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SATAMIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
          GO TO 420
        ENDIF

!*          4.1.3       FINAL OBSERVATION ERROR

        ZUFERR = RMDI
        CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.1.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SATOBBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZU      ,
     &   ZUOERR  ,ZUPERR  ,ZUFERR  ,IPFLG   ,IVFLG   ,
     &   IDATEV2                                      )
      ENDIF

!*          4.2         V COMPONENT

 420  CONTINUE
      ZV     = RMDI
      IF(NMKCMVSE(  2,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 430
      IF(ZDIR.NE.RMDI.AND.
     &   ZSPD.NE.RMDI    )        THEN
        ZV     = VCOM(ZDIR,ZSPD)
        IVFLG  = MAX(IDIFLG,ISPFLG)
        IVNM   = NVNUMB(  2)

!*          4.2.1       PERSISTENCE ERROR

        ZVPERR  = RMDI
        IF(LERRPERS)           THEN
          CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZVPERR)
          IF(ZVPERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SATAMIN; PERSISTENCE ERROR'',
     &       '' NOT ASSIGNED,'',
     &       '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 430
          ENDIF
        ENDIF

!*          4.2.2       OBSERVATION ERROR

        ZVOERR  = RMDI
        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &   ZPRES,ZPREFL,
     &   ZVOERR)
        IF(ZVOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SATAMIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
          GO TO 430
        ENDIF

!*          4.2.3       FINAL OBSERVATION ERROR

        ZVFERR = RMDI
        CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.2.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SATOBBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZV      ,
     &   ZVOERR  ,ZVPERR  ,ZVFERR  ,IPFLG   ,IVFLG   ,
     &   IDATEV2                                      )
      ENDIF

!*          4.3         TEMPERATURE

 430  CONTINUE
      IF(NMKCMVSE(  8,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 5
      IF(ZTEMP.NE.RMDI)           THEN
        IVFLG  = ITEMFLG
        IVNM   = NVNUMB(  8)

!*          4.3.1       PERSISTENCE ERROR

        ZTPERR = RMDI
        IF(LERRPERS)           THEN
          CALL OBSPERR(IVNM,ZPRES,ZPREFL,
     &     KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
     &     ZWEIGHT,ZTPERR)
          IF(ZTPERR.EQ.RMDI)        THEN
            WRITE(NOUT,'(''0SATAMIN; PERSISTENCE ERROR'',
     &       '' NOT ASSIGNED,'',
     &       '' HENCE BODY ENTRY NOT CREATED'')')
            WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
            WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
            WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
            WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
            GO TO 5
          ENDIF
        ENDIF

!*          4.3.2       OBSERVATION ERROR

        ZTOERR = RMDI
        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
     &   ZPRES,ZPREFL,
     &   ZTOERR)
        IF(ZTOERR.EQ.RMDI)        THEN
          WRITE(NOUT,'(''0SATAMIN; OBSERVATION ERROR'',
     &     '' NOT ASSIGNED,'',
     &     '' HENCE BODY ENTRY NOT CREATED'')')
          WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
          WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
          WRITE(NOUT,'('' PRESSURE    : '',F10.2)') ZPRES
          GO TO 5
        ENDIF

!*          4.3.3       FINAL OBSERVATION ERROR

        ZTFERR = RMDI
        CALL FINOERR(ZTPERR,ZTOERR,ZTFERR)

!*          4.3.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SATOBBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &   PBODYE  ,KBODYE  ,KBODYEL ,
     &   KBODYEFL,KBODYERL,KBODYETL,
     &   IVNM    ,NPRESVC ,ZPRES   ,RMDI    ,ZTEMP   ,
     &   ZTOERR  ,ZTPERR  ,ZTFERR  ,IPFLG   ,IVFLG   ,
     &   IDATEV2                                      )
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
        WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SATAMIN
