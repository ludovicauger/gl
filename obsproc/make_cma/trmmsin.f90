      SUBROUTINE TRMMSIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE TRMMSIN - PROCESS INPUT TRMMs

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT TRMMs

!**   INTERFACE
!     ---------

!        CALL TRMMSIN(KN,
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

!        TRMMSIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        THE CMA TRMM RECORD IS BUILT UP FROM THE EXPANDED BUFR ARRAYS.


!     EXTERNALS
!     ---------

!        SSMITHI  - THIN BUFR SSM/I
!        REPSEL   - REPORT SELECTION
!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        RDBRFLG  - GET/CONVERT RDB BUFR REPORT FLAGS TO CMA ONES
!        GETREPP  - GET/CONVERT RDB BUFR REPORT PARAMETERS
!        GETPRES  - GET OBSERVED PRESSURE
!        GETTEMP  - GET OBSERVED TEMPERATURE
!        GETPWC   - GET OBSERVED PWC
!        GETRADI  - GET OBSERVED RADIANCE
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        SSMIOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        SSMIBE   - CREATE A CMA TRMM REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPELEM   ,NBVTEPOS ,NBTORASP ,NBTONORS ,
     &            NBTORASL ,NSCLINOP ,NPONOASP ,NTYOSURP
      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMSSMI  , ONLY : NMXSMLI  ,NMXSMEL  ,LSSMITHI ,LSSMILMA ,
     &            LSSMIEMA
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC   ,
     &            RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMNMCOD , ONLY : NPRESVC  ,NTOVCVC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMMKCMA , ONLY : NMKCMVSE ,NBUFRVSE
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES(NPELEM)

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
        WRITE(NOUT,'(''0TRMMSIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
         
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0TRMMSIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0TRMMSIN; LON. VALUE OUT OF RANGE:'',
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
     &   IMIN  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0TRMMSIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' BUFR YEAR   : '',I10)')   IYEAR
        WRITE(NOUT,'('' BUFR MONTH  : '',I10)')   IMONTH
        WRITE(NOUT,'('' BUFR DAY    : '',I10)')   IDAY
        WRITE(NOUT,'('' BUFR HOUR   : '',I10)')   IHOUR
        WRITE(NOUT,'('' BUFR MINUTE : '',I10)')   IMIN
        WRITE(NOUT,'('' BUFR SECONDE: '',I10)')   ISEC
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

!*          1.1.3       CHECK IF OBS. WANTED


!*          1.1.3.1     DUE TO THINNING PROCEDURE

      LLKEEP = .FALSE.
      IERR   = 0
      IF(NPONOASP(KBCDSQNO,KBOTSQNO).EQ.NMDI) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE TRMMSIN'')')
        WRITE(NOUT,'('' POSITION ALONG SCAN POSITION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NPONOASP      :'',I10)')
     &   NPONOASP(KBCDSQNO,KBOTSQNO)
        CALL ENDRUN
      ENDIF
      IF(NSCLINOP(KBCDSQNO,KBOTSQNO).EQ.NMDI) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE TRMMSIN'')')
        WRITE(NOUT,'('' SCAN LINE NO. POSITION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NSCLINOP      :'',I10)')
     &   NSCLINOP(KBCDSQNO,KBOTSQNO)
        CALL ENDRUN
      ENDIF
      IF(NTYOSURP(KBCDSQNO,KBOTSQNO).EQ.NMDI) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE TRMMSIN'')')
        WRITE(NOUT,'('' TYPE OF SURFACE POSITION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NTYOSURP      :'',I10)')
     &   NTYOSURP(KBCDSQNO,KBOTSQNO)
        CALL ENDRUN
      ENDIF
      IF(.NOT.LSSMITHI)                                GO TO 1132
      CALL SSMITHI(KDIM1   ,PVALUES(1,KN),CDNAMES ,NMXSMLI,LSSMILMA
     &,            NMXSMEL ,LSSMIEMA
     &,            NSCLINOP,NPONOASP     ,NTYOSURP
     &,            RDWMLIM ,RUPMLIM
     &,            LLKEEP  ,IERR                                   )
      IF(IERR.NE.0)        THEN
!        WRITE(NOUT,'(''0ERROR IN SUBROUTINE TRMMSIN'')')
!        WRITE(NOUT,'('' THINNING ERROR='',I10)') IERR
!        CALL ENDRUN
        WRITE(NOUT,'(''0WARNING IN SUBROUTINE TRMMSIN'')')
        WRITE(NOUT,'('' THINNING ERROR='',I10)') IERR
        WRITE(NOUT,'('' ZLAT ZLON = '',2f10.2)') ZLAT,ZLON
      ENDIF
      IF(.NOT.LLKEEP)                                  GO TO 5

!*          1.1.3.2     DUE TO NAMELIST REQUEST

 1132 CONTINUE
      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,KCOBTYP,KCCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 5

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
        WRITE(NOUT,'(''0TRMMSIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.7       GET PARAMETERS TO PASS IN CMA


!*          1.1.7.1     ORBIT NO.

      IORBNOP=  2
      ZORBNO = RMDI
      IF(.NOT.(PVALUES(IORBNOP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IORBNOP           ,KN).LE.RUPMLIM     )) THEN
        ZORBNO  = PVALUES(IORBNOP           ,KN)
      ENDIF

!*          1.1.7.2     SCAN LINE NO.

!     ISCANLNP=  3
      ISCANLNP=NSCLINOP(KBCDSQNO,KBOTSQNO)
      ZSCANLN = RMDI
      IF(.NOT.(PVALUES(ISCANLNP          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISCANLNP          ,KN).LE.RUPMLIM     )) THEN
        ZSCANLN = PVALUES(ISCANLNP          ,KN)
      ENDIF

!*          1.1.7.3     POSITION NUMBER ALONG SCAN

!     IPNASCAP=  4
      IPNASCAP= NPONOASP(KBCDSQNO,KBOTSQNO)
      ZPNASCA = RMDI
      IF(.NOT.(PVALUES(IPNASCAP          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IPNASCAP          ,KN).LE.RUPMLIM     )) THEN
        ZPNASCA = PVALUES(IPNASCAP          ,KN)
      ENDIF

!*          1.1.7.4     TYPE OF SURFACE

!     ITOSURP = 15
      ITOSURP = NTYOSURP(KBCDSQNO,KBOTSQNO)
      ZTOSUR  = RMDI
      IF(.NOT.(PVALUES(ITOSURP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ITOSURP           ,KN).LE.RUPMLIM     )) THEN
        ZTOSUR = PVALUES(ITOSURP           ,KN)
      ENDIF

!*          1.1.7.5     VERTICAL SIGNIFICANCE

      IVERSGP = 16
      ZVERSG  = RMDI
      IF(.NOT.(PVALUES(IVERSGP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IVERSGP           ,KN).LE.RUPMLIM     )) THEN
        ZVERSG = PVALUES(IVERSGP           ,KN)
      ENDIF

!*          1.1.7.6     ZENITH ANGLE

      IZENANP = 14
      ZENITHA = RMDI
      IF(.NOT.(PVALUES(IZENANP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IZENANP           ,KN).LE.RUPMLIM     )) THEN
        ZENITHA= PVALUES(IZENANP           ,KN)
      ENDIF

!*          1.1.7.7     FIRST EXTRA POINT (DOES NOT EXIST)

      ZLAT1   = RMDI
      ZLON1   = RMDI
      ZTIMQ1  = RMDI
      ZDATE1  = RMDI
      ZTIME1  = RMDI
      ZTOSUR1 = RMDI
      ZVERSG1 = RMDI
      ZBRT11  = RMDI
      ZBRT12  = RMDI

!*          1.1.7.8     SECOND EXTRA POINT (DOES NOT EXIST)

      ZLAT2   = RMDI
      ZLON2   = RMDI
      ZTIMQ2  = RMDI
      ZDATE2  = RMDI
      ZTIME2  = RMDI
      ZTOSUR2 = RMDI
      ZVERSG2 = RMDI
      ZBRT21  = RMDI
      ZBRT22  = RMDI

!*          1.1.7.9     THIRD EXTRA POINT (DOES NOT EXIST)

      ZLAT3   = RMDI
      ZLON3   = RMDI
      ZTIMQ3  = RMDI
      ZDATE3  = RMDI
      ZTIME3  = RMDI
      ZTOSUR3 = RMDI
      ZVERSG3 = RMDI
      ZBRT31  = RMDI
      ZBRT32  = RMDI

!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLQC   = .FALSE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS NOT EXPECTED FOR HIGH RES. TRMM

      IF(LLQC)        THEN
        WRITE(NOUT,'(''0TRMMSIN; QC PRESENT, BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 5
      ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) MAY BE PRESENT

      IF(LLBIAS)           THEN
        WRITE(NOUT,'(''0TRMMSIN; BIAS CORR. (SUB. VAL.) PRESENT,'',
     &   '' BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 5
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
      ISINS   = NMDI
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


!*          2.4.1       OPTIONAL INFO. IS INSTRUMENT SPECIFICATION
!                      (ALREADY FOUND)


!*          2.5         FILL UP OPTIONAL HEADER PART

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      IREPEV2 = KHEADER(IEV2WR )
      CALL SSMIOHD(KCOBTYP ,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &             KHEADER ,PHEADER,KHEADERL,
     &             INSSPEC ,IREPEV2,
     &             ZORBNO  ,ZSCANLN,ZPNASCA ,ZTOSUR  ,ZVERSG ,
     &             ZEINTHA ,
     &             ZLAT1   ,ZLON1  ,ZTIMQ1  ,ZDATE1  ,ZTIME1 ,
     &             ZTOSUR1 ,ZVERSG1,ZBRT11  ,ZBRT12  ,
     &             ZLAT2   ,ZLON2  ,ZTIMQ2  ,ZDATE2  ,ZTIME2 ,
     &             ZTOSUR2 ,ZVERSG2,ZBRT21  ,ZBRT22  ,
     &             ZLAT3   ,ZLON3  ,ZTIMQ3  ,ZDATE3  ,ZTIME3 ,
     &             ZTOSUR3 ,ZVERSG3,ZBRT31  ,ZBRT32           )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

      INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        3.             BRIGHTNESS TEMPERATURES AND THEIR FLAGS
!                       ---------------------------------------
!                       EXTRACTION FROM REPORT AND CMA BODY CREATION
!                       --------------------------------------------

!*          3.0         CHECK/PRESET

!*          3.0.1       PRESET

      ZWEIGHT = 1.
      ZCHCEFR = RMDI
      ZCHBAWI = RMDI
      ZANTPO  = RMDI

!*          3.0.2       CHECK IF BUFR BRIGHTNESS TEMPERATURES SECTION
!                       DEFINED

      IF(NBTORASP(KBCDSQNO,KBOTSQNO).EQ.NMDI.OR.
     &   NBTONORS(KBCDSQNO,KBOTSQNO).EQ.NMDI.OR.
     &   NBTORASL(KBCDSQNO,KBOTSQNO).EQ.NMDI.OR.
     &   NBVTEPOS(KBCDSQNO         ).EQ.NMDI    )      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE TRMMSIN'')')
        WRITE(NOUT,'('' RADIANCES SECTION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NBTORASP      :'',I10)')
     &   NBTORASP(KBCDSQNO,KBOTSQNO)
        WRITE(NOUT,'('' NBTONORS      :'',I10)')
     &   NBTONORS(KBCDSQNO,KBOTSQNO)
        WRITE(NOUT,'('' NBTORASL      :'',I10)')
     &   NBTORASL(KBCDSQNO,KBOTSQNO)
        WRITE(NOUT,'('' NBVTEPOS      :'',I10)')
     &   NBVTEPOS(KBCDSQNO         )
        CALL ENDRUN
      ENDIF

!*          3.1         LOOP OVER BRIGHTNESS TEMPERATURES

      DO JRADS = 1 , NBTONORS(KBCDSQNO,KBOTSQNO)

!*          3.1.1       VERTICAL COORDINATE REFERENCE

        ZVERCO = JRADS
        IVERFL = 0

!*          3.2         BUFR EXTRACTION


!*          3.2.1       POSITION AT THE NEXT BRIGHTNESS TEMPERATURES

        IOFFSET = (JRADS-1)*NBTORASL(KBCDSQNO,KBOTSQNO)

!*          3.2.2       GET ?


!*          3.2.3       GET BRIGHTNESS TEMPERATURES

        ZRAD   = RMDI
        IRADFLG= 0
        IF(NBUFRVSE( 50,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 330
        CALL GETRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZRAD,IRADFLG                )

!*          3.2.3.1     GET BRIGHTNESS TEMPERATURES:
!                       1. CHANNEL CENTRE FREQUENCY
!                       2. CHANNEL BAND WIDTH
!                       3. ANTENNA POLARISATION

        ZCHCEFR = RMDI
        ICHCEFRP= NBUFRVSE( 50,KBCDSQNO,KBOTSQNO) - 3
        IF(.NOT.(PVALUES(ICHCEFRP          ,KN).GE.RDWMLIM.AND.
     &           PVALUES(ICHCEFRP          ,KN).LE.RUPMLIM     )) THEN
          ZCHCEFR = PVALUES(ICHCEFRP          ,KN)
        ENDIF
!
        ZCHBAWI = RMDI
        ICHBAWIP= NBUFRVSE( 50,KBCDSQNO,KBOTSQNO) - 2
        IF(.NOT.(PVALUES(ICHBAWIP          ,KN).GE.RDWMLIM.AND.
     &           PVALUES(ICHBAWIP          ,KN).LE.RUPMLIM     )) THEN
          ZCHBAWI = PVALUES(ICHBAWIP          ,KN)
        ENDIF
!
        ZANTPO  = RMDI
        IANTPOP = NBUFRVSE( 50,KBCDSQNO,KBOTSQNO) - 1
        IF(.NOT.(PVALUES(IANTPOP           ,KN).GE.RDWMLIM.AND.
     &           PVALUES(IANTPOP           ,KN).LE.RUPMLIM     )) THEN
          ZANTPO  = PVALUES(IANTPOP           ,KN)
        ENDIF

!*          3.3         BRIGHTNESS TEMPERATURES CMA BODY CREATION

 330    CONTINUE
        ZRADPERR = RMDI
        ZRADOERR = RMDI
        ZRADFERR = RMDI
        IF(ZRAD  .NE.RMDI)           THEN
          IVFLG  = IRADFLG
          IVNM   = NVNUMB( 50)

!*          3.3.2.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZRADPERR)
!           IF(ZRADPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0TRMMSIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                      '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
!              WRITE(NOUT,'('' CHANNEL     : '',I10)')   JRADS
!              GO TO 340
!           ENDIF
!        ENDIF

!*          3.3.2.2     OBSERVATION ERROR

!        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
!    1               ZTPRES,ZRPRES,
!    2               ZRADOERR)
!        IF(ZRADOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0TRMMSIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
!           WRITE(NOUT,'('' CHANNEL     : '',I10)')   JRADS
!           GO TO 340
!        ENDIF

!*          3.3.2.3     FINAL OBSERVATION ERROR

!        IF(LERRPERS)              THEN
!           CALL FINOERR(ZRADPERR,ZRADOERR,ZRADFERR)
!        ELSE
!           ZRADFERR = ZRADOERR
!        ENDIF

!*          3.3.2.4     CREATE BODY ENTRY

          IF(NMKCMVSE( 50,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 340
          IDATEV2 = 0
          CALL SSMIBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NTOVCVC ,ZVERCO  ,RMDI    ,ZRAD    ,
     &     ZRADOERR,ZRADPERR,ZRADFERR,IVERFL  ,IVFLG   ,
     &     IDATEV2 ,ZCHCEFR ,ZCHBAWI ,ZANTPO            )
        ENDIF

!*          3.4         CLOSE THE LOOP

  340   continue
      ENDDO

!*          3.5         CREATE DUMMY BODY ENTRIES


!*          3.5.1       PWC

      ZPWC   = RMDI
      IPWCFLG= 0
      ZTPRES   = RMDI
      ZRPRES   = RMDI
      IVERFL   = 0
!
      ZCHCEFR = RMDI
      ZCHBAWI = RMDI
      ZANTPO  = RMDI

!*          3.5.1.1     CMA BODY CREATION

      ZPWCPERR = RMDI
      ZPWCOERR = RMDI
      ZPWCFERR = RMDI
      IVFLG    = IPWCFLG
      IVNM     = NVNUMB(  6)
      IDATEV2  = 0
      IF(NMKCMVSE(  6,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 352
      CALL SSMIBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &            PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &            PBODYE  ,KBODYE  ,KBODYEL ,
     &            KBODYEFL,KBODYERL,KBODYETL,
     &            IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZPWC    ,
     &            ZPWCOERR,ZPWCPERR,ZPWCFERR,IVERFL  ,IVFLG   ,
     &            IDATEV2 ,ZCHCEFR ,ZCHBAWI ,ZANTPO            )

!*          3.5.2       WIND FORCE

 352  CONTINUE
      ZWFO   = RMDI
      IWFOFLG= 0
      ZTPRES   = RMDI
      ZRPRES   = RMDI
      IVERFL   = 0
!
      ZCHCEFR = RMDI
      ZCHBAWI = RMDI
      ZANTPO  = RMDI

!*          3.5.2.1     CMA BODY CREATION

      ZWFOPERR = RMDI
      ZWFOOERR = RMDI
      ZWFOFERR = RMDI
      IVFLG    = IWFOFLG
      IVNM     = NVNUMB( 49)
      IDATEV2  = 0
      IF(NMKCMVSE( 49,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 353
      CALL SSMIBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &            PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &            PBODYE  ,KBODYE  ,KBODYEL ,
     &            KBODYEFL,KBODYERL,KBODYETL,
     &            IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZWFO    ,
     &            ZWFOOERR,ZWFOPERR,ZWFOFERR,IVERFL  ,IVFLG   ,
     &            IDATEV2 ,ZCHCEFR ,ZCHBAWI ,ZANTPO            )

!*          3.5.3       CLOUD LIQUIED WATER PATH

 353  CONTINUE
      ZCLW   = RMDI
      ICLWFLG= 0
      ZTPRES   = RMDI
      ZRPRES   = RMDI
      IVERFL   = 0
!
      ZCHCEFR = RMDI
      ZCHBAWI = RMDI
      ZANTPO  = RMDI

!*          3.5.3.1     CMA BODY CREATION

      ZCLWPERR = RMDI
      ZCLWOERR = RMDI
      ZCLWFERR = RMDI
      IVFLG    = ICLWFLG
      IVNM     = NVNUMB( 60)
      IDATEV2  = 0
      IF(NMKCMVSE( 60,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 4
      CALL SSMIBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &            PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &            PBODYE  ,KBODYE  ,KBODYEL ,
     &            KBODYEFL,KBODYERL,KBODYETL,
     &            IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZCLW    ,
     &            ZCLWOERR,ZCLWPERR,ZCLWFERR,IVERFL  ,IVFLG   ,
     &            IDATEV2 ,ZCHCEFR ,ZCHBAWI ,ZANTPO            )
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF CMA REPORT CREATION
!                       -------------------------------

 4    CONTINUE

!*          4.1         UPDATE A FEW HEADER PARAMETERS (FIXED PART)


!*          4.1.1       LEN. OF REPRT'S INTEGER PART

      IREPILE = KHEADER(NCMIRLN ) + INOBDYE*KHEADER(NCMBILN)

!*          4.1.2       UPDATE A FEW HEADER PARAMETERS (FIXED PART)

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
        WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.             RETURN
!                       ------

      RETURN
      END SUBROUTINE TRMMSIN
