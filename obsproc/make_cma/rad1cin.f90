      SUBROUTINE RAD1CIN (KN,
     &                    KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                    KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                    KFLPOS,KSBPOS,KLIM,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                    LDMESAGE,LDTAKEN,
     &                    PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                    PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                    PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE RAD1CIN  - PROCESS INPUT LEVEL-1C RADIANCES   

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT LEVEL-1C RADIANCES   

!**   INTERFACE
!     ---------

!        CALL RAD1CIN (KN,
!                      KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                      KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                      KFLPOS,KSBPOS,KLIM,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                      LDMESAGE,LDTAKEN,
!                      PREPORT,KREPORT,KREPLEN,KREPSQN,
!                      PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                      PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                        KBODYETL )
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

!        RAD1CIN  IS CALLED BY SUBROUTINE SATSOIN

!     METHOD
!     ------

!        THE CMA LEVEL-1C RADIANCES    RECORD IS BUILT UP FROM THE
!     EXPANDED BUFR ARRAYS.


!     EXTERNALS
!     ---------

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
!        RAD1COHD - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        RAD1CBE  - CREATE A CMA LEVEL-1C RADIANCES BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPELEM   ,NBPREPOS ,NBCHUPOS ,NBDPTPOS ,
     &            NBTOVTSP ,NBTONOVS ,NBTOVTSL ,NBTPTPOS ,NBRPTPOS ,
     &            NBVTEPOS ,NBTOPWSP ,NBTONOWS ,NBTOPWSL ,NBTPWPOS ,
     &            NBRPWPOS ,NBPWPOS  ,NBTORASP ,NBTONORS ,NBTORASL,
     &            NBEBTPOS
      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RG       ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RRD      ,RMDI     ,RUPMLIM  ,
     &            RDWMLIM  ,EPSMAC   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,
     &            RELONLIM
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
      USE YOMLVLY  , ONLY : LOBTHLAY ,LOBPWLAY ,NOTHLAY  ,NOPWLAY  ,
     &            TTHLAY   ,BTHLAY   ,TPWLAY   ,BPWLAY
      USE YOMSTRE  , ONLY : RCLEAR   ,RPCLOU   ,RCLOUD   ,NCLEAR   ,
     &            NPCLOU   ,NCLOUD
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
        WRITE(NOUT,'(''0RAD1CIN ; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
         
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0RAD1CIN ; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0RAD1CIN ; LON. VALUE OUT OF RANGE:'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM.: '',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM.: '',F10.2)') RELONLIM
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDI.OR.
     &   IMONTH.EQ.NMDI.OR.
     &   IDAY  .EQ.NMDI.OR.
     &   IHOUR .EQ.NMDI.OR.
     &   IMIN  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0RAD1CIN ; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' BUFR YEAR   : '',I10)')   IYEAR
        WRITE(NOUT,'('' BUFR MONTH  : '',I10)')   IMONTH
        WRITE(NOUT,'('' BUFR DAY    : '',I10)')   IDAY
        WRITE(NOUT,'('' BUFR HOUR   : '',I10)')   IHOUR
        WRITE(NOUT,'('' BUFR MINUTE : '',I10)')   IMIN
        WRITE(NOUT,'('' BUFR SECONDE: '',I10)')   ISEC
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

!*          1.1.3       CHECK IF OBS. WANTED

      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,KCOBTYP,KCCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 8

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
        WRITE(NOUT,'(''0RAD1CIN ; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          GET PARAMETERS TO PASS INTO CMA

!*          1.1.7       SATELLITE SENSOR INDICATOR

      ISSI   = 8    
      ZSSI   = RMDI
      IF(.NOT.(PVALUES(ISSI              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISSI              ,KN).LE.RUPMLIM     )) THEN
        ZSSI    = PVALUES(ISSI              ,KN)
      ENDIF

!*          1.1.8       SCAN LINE NUMBER             

      ISCL   = 11   
      ZSCL   = RMDI
      IF(.NOT.(PVALUES(ISCL              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISCL              ,KN).LE.RUPMLIM     )) THEN
        ZSCL    = PVALUES(ISCL              ,KN)
      ENDIF

!*          1.1.9.1     FIELD OF VIEW NUMBER

      IFOV    = 12
      ZFOV    = RMDI
      IF(.NOT.(PVALUES(IFOV              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IFOV              ,KN).LE.RUPMLIM     )) THEN
        ZFOV    = PVALUES(IFOV              ,KN)
      ENDIF

!*          1.1.9.2     STATION HEIGHT                

      ISTH    = 24   
      ZSTH    = RMDI
      IF(.NOT.(PVALUES(ISTH              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISTH              ,KN).LE.RUPMLIM     )) THEN
        ZSTH    = PVALUES(ISTH              ,KN)
      ENDIF

!*          1.1.9.3     SATELLITE ZENITH ANGLE 

      ISAZ    = 25
      ZSAZ    = RMDI
      IF(.NOT.(PVALUES(ISAZ              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISAZ              ,KN).LE.RUPMLIM     )) THEN
        ZSAZ  =   PVALUES(ISAZ              ,KN)
      ENDIF

!*          1.1.9.4     SATELLITE BEARING

      ISAB    = 26
      ZSAB    = RMDI
      IF(.NOT.(PVALUES(ISAB              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISAB              ,KN).LE.RUPMLIM     )) THEN
        ZSAB    = PVALUES(ISAB              ,KN)
      ENDIF

!*          1.1.9.5     SOLAR ZENITH         

      ISOZ    = 27
      ZSOZ    = RMDI
      IF(.NOT.(PVALUES(ISOZ              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISOZ              ,KN).LE.RUPMLIM     )) THEN
        ZSOZ    = PVALUES(ISOZ              ,KN)
      ENDIF

!*          1.1.9.6     SOLAR BEARING        

      ISOB    = 28
      ZSOB    = RMDI
      IF(.NOT.(PVALUES(ISOB              ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISOB              ,KN).LE.RUPMLIM     )) THEN
        ZSOB    = PVALUES(ISOB              ,KN)
      ENDIF


!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLQC   = .FALSE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS NOT EXPECTED FOR LEVEL-1C RADIANCES

      IF(LLQC)        THEN
        WRITE(NOUT,'(''0RAD1CIN ; QC PRESENT, BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) MAY BE PRESENT

      IF(LLBIAS)           THEN
        WRITE(NOUT,'(''0RAD1CIN ; BIAS CORR. (SUB. VAL.) PRESENT,'',
     &   '' BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 8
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

!*          2.2.2.3     FIND/SET RETRIVEL TYPE
!                       (IT SHOULD BE DATA PROCESING TECHNIQUE)

      IRETTYP  = 0
      CALL OBSCHAR('RETR TYP',
     &             KCOBTYP,KCCDTYP,ZLAT,ZLON,
     &             IOBCHAR,IRETTYP)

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
      CALL RAD1COHD(KCOBTYP ,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &              KHEADER ,PHEADER,KHEADERL,
     &              INSSPEC ,IREPEV2,
     &              ZSSI    ,ZSCL   ,ZFOV    ,ZSTH    ,ZSAZ   ,
     &              ZSAB    ,ZSOZ   ,ZSOB  )

!*          2.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)

!*          2.7         PRE SET BODY PARAMETERS

      INOBDYE = 0
!*
!-----------------------------------------------------------------------

!        5.             RADIANCES AND THEIR FLAGS EXTRACTION FROM BUFR
!                       ----------------------------------------------
!                       REPORT AND CMA BODY CREATION
!                       ----------------------------

      ZWEIGHT = 1.

!*          5.0         CHECK IF BUFR RADIANCES SECTION DEFINED

      IF(NBTORASP(KBCDSQNO,KBOTSQNO).EQ.NMDI.OR.
     &   NBTONORS(KBCDSQNO,KBOTSQNO).EQ.NMDI.OR.
     &   NBTORASL(KBCDSQNO,KBOTSQNO).EQ.NMDI) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE RAD1CIN '')')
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

!*          5.1         LOOP OVER RADIANCES

      DO JRADS = 1 , NBTONORS(KBCDSQNO,KBOTSQNO)

!*          5.1.1       VERTICAL COORDINATE REFERENCE

        ZVERCO = JRADS
        IVERFL = 0

!*          5.2         BUFR EXTRACTION


!*          5.2.1       POSITION AT THE NEXT RADIANCE

        IOFFSET = (JRADS-1)*NBTORASL(KBCDSQNO,KBOTSQNO)
     &    +NBEBTPOS(KBCDSQNO,KBOTSQNO)-1

!*          5.2.2       GET ?


!*          5.2.3       GET RADIANCE

        ZRAD      = RMDI
        IRADFLG   = 0
        LLBIASCRT = .FALSE.
        IF(NBUFRVSE( 50,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 530
        CALL GETRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZRAD,IRADFLG,LLBIASCRT)

!*          5.3         RADIANCE CMA BODY CREATION

 530    CONTINUE
        ZRADPERR = RMDI
        ZRADOERR = RMDI
        ZRADFERR = RMDI
        IF(ZRAD  .NE.RMDI)           THEN
          IVFLG  = IRADFLG
          IVNM   = NVNUMB( 50)


!*          5.3.2.4     CREATE BODY ENTRY

          IF(NMKCMVSE( 50,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 540
          IDATEV2 = 0
          CALL RAD1CBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NTOVCVC ,ZVERCO  ,RMDI    ,ZRAD    ,
     &     ZRADOERR,ZRADPERR,ZRADFERR,IVERFL  ,IVFLG   ,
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

!*          6.1.2       UPDATE A FEW HEADER PARAMETERS (FIXED PART)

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

!        8.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

 8    CONTINUE
      IF(LDMESAGE)           THEN
        WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
        WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
      ENDIF
!*
!-----------------------------------------------------------------------

!        9.             RETURN
!                       ------

      RETURN
      END SUBROUTINE RAD1CIN
