      SUBROUTINE HIRTOIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE HIRTOIN - PROCESS INPUT HIGH RESOLUTION TOVS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT HIGH RESOLUTION TOVS

!**   INTERFACE
!     ---------

!        CALL HIRTOIN(KN,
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

!        HIRTOIN IS CALLED BY SUBROUTINE SATSOIN

!     METHOD
!     ------

!        THE CMA HIGH RESOLUTION TOVS RECORD IS BUILT UP FROM THE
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
!        TOVSOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        TOVSBE   - CREATE A CMA TOVS REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPELEM   ,NBPREPOS ,NBCHUPOS ,NBDPTPOS ,
     &            NBTOVTSP ,NBTONOVS ,NBTOVTSL ,NBTPTPOS ,NBRPTPOS ,
     &            NBVTEPOS ,NBTOPWSP ,NBTONOWS ,NBTOPWSL ,NBTPWPOS ,
     &            NBRPWPOS ,NBPWPOS  ,NBTORASP ,NBTONORS ,NBTORASL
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
        WRITE(NOUT,'(''0HIRTOIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
         
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0HIRTOIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0HIRTOIN; LON. VALUE OUT OF RANGE:'',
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
        WRITE(NOUT,'(''0HIRTOIN; DATE OR TIME MISSING,'',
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
        WRITE(NOUT,'(''0HIRTOIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

!*          1.1.6       CONVERT STATION ID.

      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.7       GET CHANNELS USED

      ISCHAN = NMDI
      ZSCHAN = RMDI
      IF(NBCHUPOS(KBCDSQNO).EQ.NMDI    )                        THEN
        WRITE(NOUT,'(''0HIRTOIN; CHENNELS USED POS. NOT DEFINED'')')
        CALL ENDRUN
      ELSE
        IF(.NOT.(PVALUES(NBCHUPOS(KBCDSQNO),KN).GE.RDWMLIM.AND.
     &   PVALUES(NBCHUPOS(KBCDSQNO),KN).LE.RUPMLIM     )) THEN
          ISCHAN = NINT(PVALUES(NBCHUPOS(KBCDSQNO),KN))
          ZSCHAN = PVALUES(NBCHUPOS(KBCDSQNO),KN)
        ENDIF
      ENDIF

!*          1.1.8       GET DATA PROCESSING TEHNIQUE

      ISDPT  = NMDI
      ZSDPT  = RMDI
      IF(NBDPTPOS(KBCDSQNO).EQ.NMDI    )                        THEN
        WRITE(NOUT,'(''0HIRTOIN; DATA PROC. TECH. POS NOT DEF.'')')
        CALL ENDRUN
      ELSE
        IF(.NOT.(PVALUES(NBDPTPOS(KBCDSQNO),KN).GE.RDWMLIM.AND.
     &   PVALUES(NBDPTPOS(KBCDSQNO),KN).LE.RUPMLIM     )) THEN
          ISDPT  = NINT(PVALUES(NBDPTPOS(KBCDSQNO),KN))
          ZSDPT  = PVALUES(NBDPTPOS(KBCDSQNO),KN)
        ENDIF
      ENDIF

!*          1.1.9       GET PARAMETERS TO PASS IN CMA


!*          1.1.9.1     SOLAR ELEVATION

      ISOLELP = 10
      ZSOLEL  = RMDI
      IF(.NOT.(PVALUES(ISOLELP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISOLELP           ,KN).LE.RUPMLIM     )) THEN
        ZSOLEL  = PVALUES(ISOLELP           ,KN)
      ENDIF

!*          1.1.9.2     SATELLITE LOCATION COUNTER

      ISATLOCP= 13
      ZSATLOC = RMDI
      IF(.NOT.(PVALUES(ISATLOCP          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISATLOCP          ,KN).LE.RUPMLIM     )) THEN
        ZSATLOC = PVALUES(ISATLOCP          ,KN)
      ENDIF

!*          1.1.9.3     VERTICAL SIGNIFICANCE

      IVERSI1P= 14
      ZVERSI1 = RMDI
      IF(.NOT.(PVALUES(IVERSI1P          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IVERSI1P          ,KN).LE.RUPMLIM     )) THEN
        ZVERSI1 = PVALUES(IVERSI1P          ,KN)
      ENDIF

!*          1.1.9.4     OZON

      IOZONP  = 15
      ZOZON   = RMDI
      IF(.NOT.(PVALUES(IOZONP            ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IOZONP            ,KN).LE.RUPMLIM     )) THEN
        ZOZON  = PVALUES(IOZONP            ,KN)
      ENDIF

!*          1.1.9.5     VERTICAL SIGNIFICANCE

      IVERSI2P= 16
      ZVERSI2 = RMDI
      IF(.NOT.(PVALUES(IVERSI2P          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IVERSI2P          ,KN).LE.RUPMLIM     )) THEN
        ZVERSI2 = PVALUES(IVERSI2P          ,KN)
      ENDIF

!*          1.1.9.6     PRESSURE

      IPRES1P = 17
      ZPRES1  = RMDI
      IF(.NOT.(PVALUES(IPRES1P           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IPRES1P           ,KN).LE.RUPMLIM     )) THEN
        ZPRES1  = PVALUES(IPRES1P           ,KN)
      ENDIF

!*          1.1.9.7     CLOUD COVER (TOTAL)

      ICLCOVP = 18
      ZCLCOV  = RMDI
      IF(.NOT.(PVALUES(ICLCOVP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ICLCOVP           ,KN).LE.RUPMLIM     )) THEN
        ZCLCOV = PVALUES(ICLCOVP           ,KN)
      ENDIF

!*          1.1.9.8     VERTICAL SIGNIFICANCE

      IVERSI3P= 19
      ZVERSI3 = RMDI
      IF(.NOT.(PVALUES(IVERSI3P          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IVERSI3P          ,KN).LE.RUPMLIM     )) THEN
        ZVERSI3 = PVALUES(IVERSI3P          ,KN)
      ENDIF

!*          1.1.9.9     LAND/SEA QUALIFIER

      ILSQUAP = 20
      ZLSQUA  = RMDI
      IF(.NOT.(PVALUES(ILSQUAP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ILSQUAP           ,KN).LE.RUPMLIM     )) THEN
        ZLSQUA  = PVALUES(ILSQUAP           ,KN)
      ENDIF

!*          1.1.9.10    HEIGHT OF LAND SURFACE

      IHEILSP = 21
      ZHEILS  = RMDI
      IF(.NOT.(PVALUES(IHEILSP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IHEILSP           ,KN).LE.RUPMLIM     )) THEN
        ZHEILS  = PVALUES(IHEILSP           ,KN)
      ENDIF

!*          1.1.9.11    SKIN TEMPERATURE

      ISKINTP = 22
      ZSKINT  = RMDI
      IF(.NOT.(PVALUES(ISKINTP           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(ISKINTP           ,KN).LE.RUPMLIM     )) THEN
        ZSKINT  = PVALUES(ISKINTP           ,KN)
      ENDIF

!*          1.1.9.12    PRESSURE

      IPRES2P = 23
      ZPRES2  = RMDI
      IF(.NOT.(PVALUES(IPRES2P           ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IPRES2P           ,KN).LE.RUPMLIM     )) THEN
        ZPRES2  = PVALUES(IPRES2P           ,KN)
      ENDIF

!*          1.1.9.13    VERTICAL SIGNIFICANCE

      IVERSI4P= 24
      ZVERSI4 = RMDI
      IF(.NOT.(PVALUES(IVERSI4P          ,KN).GE.RDWMLIM.AND.
     &         PVALUES(IVERSI4P          ,KN).LE.RUPMLIM     )) THEN
        ZVERSI4 = PVALUES(IVERSI4P          ,KN)  
      ENDIF

!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLQC   = .FALSE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS NOT EXPECTED FOR HIGH RES. TOVS

      IF(LLQC)        THEN
        WRITE(NOUT,'(''0HIRTOIN; QC PRESENT, BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LDMESAGE = .TRUE.
        GO TO 8
      ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) MAY BE PRESENT

      IF(LLBIAS)           THEN
        WRITE(NOUT,'(''0HIRTOIN; BIAS CORR. (SUB. VAL.) PRESENT,'',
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

      IRETTYP = NMDI
      ZRETTYP = ZSDPT
      IF(ZRETTYP.NE.RMDI)    THEN
        IF(     ZRETTYP.EQ.RCLEAR) THEN
          IRETTYP = NCLEAR
        ELSEIF(ZRETTYP.EQ.RPCLOU) THEN
          IRETTYP = NPCLOU
        ELSEIF(ZRETTYP.EQ.RCLOUD) THEN
          IRETTYP = NCLOUD
        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE HIRTOIN'')')
          WRITE (NOUT,'('' THIS IS NEITHER CLEAR, CLOUDY'',
     &     '' NOR PARTLY CLOUDY - WHAT IS IT THEN?'')')
          WRITE(NOUT,'('' BUFR LAT.     :'',F10.2)') ZLAT
          WRITE(NOUT,'('' BUFR LON.     :'',F10.2)') ZLON
          CALL ENDRUN
        ENDIF
      ENDIF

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

!        3.             VIRTUAL TEMPERATURES AND THEIR FLAGS
!                       ------------------------------------
!                       EXTRACTION FROM BUFR REPORT AND CMA BODY
!                       ----------------------------------------
!                       CREATION
!                       --------

      ZWEIGHT = 1.

!*          3.0         CHECK IF BUFR VIRTUAL TEMPERATURES SECTION
!                       DEFINED

      IF(NBTOVTSP(KBCDSQNO).EQ.NMDI.OR.
     &   NBTONOVS(KBCDSQNO).EQ.NMDI.OR.
     &   NBTOVTSL(KBCDSQNO).EQ.NMDI.OR.
     &   NBTPTPOS(KBCDSQNO).EQ.NMDI.OR.    
     &   NBRPTPOS(KBCDSQNO).EQ.NMDI.OR.
     &   NBVTEPOS(KBCDSQNO).EQ.NMDI    )         THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE HIRTOIN'')')
        WRITE(NOUT,'('' VIRTUAL TEMPERATURES SECTION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NBTOVTSP      :'',I10)')   NBTOVTSP(KBCDSQNO)
        WRITE(NOUT,'('' NBTONOVS      :'',I10)')   NBTONOVS(KBCDSQNO)
        WRITE(NOUT,'('' NBTOVTSL      :'',I10)')   NBTOVTSL(KBCDSQNO)
        WRITE(NOUT,'('' NBTPTPOS      :'',I10)')   NBTPTPOS(KBCDSQNO)
        WRITE(NOUT,'('' NBRPTPOS      :'',I10)')   NBRPTPOS(KBCDSQNO)
        WRITE(NOUT,'('' NBVTEPOS      :'',I10)')   NBVTEPOS(KBCDSQNO)
        CALL ENDRUN
      ENDIF

!*          3.1         LOOP OVER VIRTUAL TEMPERATURES

      DO JVTS = 1 , NBTONOVS(KBCDSQNO)

!*          3.2         BUFR EXTRACTION


!*          3.2.1       POSITION AT THE NEXT VIRTUAL TEMPERATURE

        IOFFSET = (JVTS-1)*NBTOVTSL(KBCDSQNO)

!*          3.2.2       GET TOP/REFERENCE LEVEL PRESSURE/FLAGS

        ZTPRES    = RMDI
        ITPFLG    = 0
        IPRESCD   = NMDI
        ZRPRES    = RMDI
        IRPFLG    = 0
        IPFLG     = 0
        LLBIASCPT = .FALSE.
        CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZTPRES,ITPFLG,IPRESCD,ZRPRES,IRPFLG,LLBIASCPT)
        IPFLG   = MAX(IPFLG,ITPFLG,IRPFLG)

!*          3.2.3       GET VIRTUAL TEMPERATURE

        ZVTEMP    = RMDI
        IVTFLG    = 0
        LLBIASCTT = .FALSE.
        IF(NBUFRVSE(  8,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 330
        CALL GETTEMP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZVTEMP,IVTFLG,LLBIASCTT)

!*          3.3         VIRTUAL TEMPERATURE CMA BODY CREATION

 330    CONTINUE

!*          3.3.1       CHECK IF PRESSURE/REFERENCE LEVEL PRESSURE
!                       PRESENT

        IF(ZTPRES.EQ.RMDI.OR.
     &   ZRPRES.EQ.RMDI    )               THEN
!        WRITE(NOUT,'(''0HIRTOIN; PRESSURE/REFERENCE LEVEL PRESSURE'',
!    1                   '' NOT PRESENT;'',
!    2                '' HENCE, VT BODY ENTRY NOT CREATED'')')
!        WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
!        WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
          GO TO 350
        ENDIF  

!     IF(.NOT.LOBTHLAY)                             THEN
!        DO 3311 JCLY = 1 , NOTHLAY
!        IF(ZTPRES.EQ.TTHLAY(JCLY).AND.
!    1      ZRPRES.EQ.BTHLAY(JCLY)     )                   GO TO 332
!3311    CONTINUE
!        GO TO 350
!     ENDIF

!*          3.3.2       VIRTUAL TEMPERATURE RELATED INFO. AND
!                       BODY ENTRY CREATION

 332    CONTINUE
        ZVTPERR = RMDI
        ZVTOERR = RMDI
        ZVTFERR = RMDI
        IF(NMKCMVSE(  8,KCCDSQNO,KCOBSQNO).EQ.0)           GO TO 340
        IF(ZVTEMP.NE.RMDI)           THEN

!*          3.3.2.1     VARIABLE NO. AND FLAG

          IVFLG  = IVTFLG
          IVNM   = NVNUMB(  8)

!*          3.3.2.2     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZVTPERR)
!           IF(ZVTPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0HIRTOIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' BUFR LATIT.    : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' BUFR LONGI.    : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 350
!           ENDIF
!        ENDIF

!*          3.3.2.3     OBSERVATION ERROR

!        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
!    1               ZTPRES,ZRPRES,
!    2               ZVTOERR)
!        IF(ZVTOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0HIRTOIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' BUFR LATIT.    : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' BUFR LONGI.    : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 350
!        ENDIF

!*          3.3.2.4     FINAL OBSERVATION ERROR

!        CALL FINOERR(ZVTPERR,ZVTOERR,ZVTFERR)

!*          3.3.2.5     CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZVTEMP  ,
     &     ZVTOERR ,ZVTPERR ,ZVTFERR ,IPFLG   ,IVFLG   ,
     &     IDATEV2                                      )

!*          3.3.2.6     TEMPERATURE NOT AVAILABLE; CREATE BODY ANYWAY

        ELSE
          IVFLG   = 0
          IVNM    = NVNUMB(  8)
          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZVTEMP  ,
     &     ZVTOERR ,ZVTPERR ,ZVTFERR ,IPFLG   ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          3.4         THICKNESS CMA BODY CREATION

 340    CONTINUE
        IPFLG   = MAX(ITPFLG,IRPFLG)
        ZDZ     = RMDI
        IDZFLG  = 0
        ZDZPERR = RMDI
        ZDZOERR = RMDI
        ZDZFERR = RMDI
        IF(NMKCMVSE(  4,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 350
        IF(ZVTEMP.NE.RMDI)                      THEN

!*          3.4.1       CREATE THICKNES INFO.

          ZGORD = RG/RRD  
          IF(ZTPRES.GT.0..AND.
     &     ZRPRES.GT.0.     )               THEN
            ZDZ   = (ZVTEMP*(LOG(ZRPRES)-LOG(ZTPRES))/ZGORD) * RG
          ENDIF 
          IDZFLG= MAX(IDZFLG,IVTFLG,ITPFLG,IRPFLG)

!*          3.4.2       THICKNESS RELATED INFO. AND BODY CREATION

          IVFLG = IDZFLG
          IVNM  = NVNUMB(  4)

!*          3.4.2.1     VARIABLE NO. AND FLAG


!*          3.4.2.2     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZDZPERR)
!           IF(ZDZPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0HIRTOIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' BUFR LATIT.    : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' BUFR LONGI.    : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 350
!           ENDIF
!        ENDIF

!*          3.4.2.3     OBSERVATION ERROR

!        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
!    1               ZTPRES,ZRPRES,
!    2               ZDZOERR)
!        IF(ZDZOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0HIRTOIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' BUFR LATIT.    : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' BUFR LONGI.    : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 350
!        ENDIF

!*          3.4.2.4     FINAL OBSERVATION ERROR

!        CALL FINOERR(ZDZPERR,ZDZOERR,ZDZFERR)

!*          3.4.2.5     CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES   ,ZRPRES ,ZDZ     ,
     &     ZDZOERR ,ZDZPERR ,ZDZFERR  ,IPFLG  ,IVFLG   ,
     &     IDATEV2                                      )

!*          3.4.3       TEMPERATURE NOT PRESENT; CREATE BODY ANYWAY

        ELSE
          IVFLG   = 0
          IVNM    = NVNUMB(  4)
          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES   ,ZRPRES ,ZDZ     ,
     &     ZDZOERR ,ZDZPERR ,ZDZFERR  ,IPFLG  ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          3.5         CLOSE THE LOOP

  350   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        4.             PWCs AND THEIR FLAGS EXTRACTION FROM BUFR
!                       -----------------------------------------
!                       REPORT AND CMA BODY CREATION
!                       ----------------------------

      ZWEIGHT = 1.

!*          4.0         CHECK IF BUFR PWCs SECTION DEFINED

      IF(NBTOPWSP(KBCDSQNO).EQ.NMDI.OR.
     &   NBTONOWS(KBCDSQNO).EQ.NMDI.OR.
     &   NBTOPWSL(KBCDSQNO).EQ.NMDI.OR.
     &   NBTPWPOS(KBCDSQNO).EQ.NMDI.OR.
     &   NBRPWPOS(KBCDSQNO).EQ.NMDI.OR.
     &   NBPWPOS (KBCDSQNO).EQ.NMDI    )         THEN    
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE HIRTOIN'')')
        WRITE(NOUT,'('' PWCs SECTION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NBTOPWSP      :'',I10)')   NBTOPWSP(KBCDSQNO)
        WRITE(NOUT,'('' NBTONOWS      :'',I10)')   NBTONOWS(KBCDSQNO)
        WRITE(NOUT,'('' NBTOPWSL      :'',I10)')   NBTOPWSL(KBCDSQNO)
        WRITE(NOUT,'('' NBTPWPOS      :'',I10)')   NBTPWPOS(KBCDSQNO)
        WRITE(NOUT,'('' NBRPWPOS      :'',I10)')   NBRPWPOS(KBCDSQNO)
        WRITE(NOUT,'('' NBPWPOS       :'',I10)')   NBPWPOS (KBCDSQNO)
        CALL ENDRUN
      ENDIF

!*          4.1         LOOP OVER PWCs

!     IPWCOFF = NBTONOVS(KBCDSQNO)*NBTOVTSL(KBCDSQNO)+1
      IPWCOFF = NBTOPWSP(KBCDSQNO)-1 -
     &          NBPREPOS(KBCDSQNO,KBOTSQNO) +
     &          NBTPWPOS(KBCDSQNO)
      DO JPWCS = 1 , NBTONOWS(KBCDSQNO)

!*          4.2         BUFR EXTRACTION


!*          4.2.1       POSITION AT THE NEXT PWC

        IOFFSETP = (JPWCS-1)*NBTOPWSL(KBCDSQNO) + IPWCOFF
        IOFFSET  = (JPWCS-1)*NBTOPWSL(KBCDSQNO)

!*          4.2.2       GET TOP/REFERENCE LEVEL PRESSURE/FLAG

        ZTPRES  = RMDI
        ITPFLG  = 0
        IPRESCD = NMDI
        ZRPRES  = RMDI
        IRPFLG  = 0
        IPFLG   = 0
        LLBIASCPT = .FALSE.
        CALL GETPRES(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSETP,
     &   ZTPRES,ITPFLG,IPRESCD,ZRPRES,IRPFLG,LLBIASCPT)
        IPFLG   = MAX(IPFLG,ITPFLG,IRPFLG)

!*          4.2.3       GET PWC

        ZPWC        = RMDI
        IPWCFLG     = 0
        LLBIASCPWCT = .FALSE.
        IF(NBUFRVSE(  6,KBCDSQNO,KBOTSQNO).EQ.0)             GO TO 440
        CALL GETPWC(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,ZPWC,IPWCFLG,LLBIASCPWCT)

!*          4.3         PWC CMA BODY CREATION


!*          4.3.1       CHECK IF PRESSURE/REFERENCE LEVEL PRESSURE
!                       PRESENT

        IF(ZTPRES .EQ.RMDI.OR.
     &   ZRPRES .EQ.RMDI    )               THEN
!        WRITE(NOUT,'(''0HIRTOIN; PRESSURE/REFERENCE LEVEL'',
!    1                '' PRESSURE NOT PRESENT:'',
!    2                '' HENCE PWC BODY ENTRY NOT CREATED'')')
!        WRITE(NOUT,'('' BUFR LATIT.:'',F10.2)') ZLAT
!        WRITE(NOUT,'('' BUFR LONGI.:'',F10.2)') ZLON
          GO TO 440
        ENDIF  

        IF(.NOT.LOBPWLAY)                             THEN
          DO JCLY = 1 , NOPWLAY
            IF(ZTPRES.EQ.TPWLAY(JCLY).AND.
     &       ZRPRES.EQ.BPWLAY(JCLY)     )                   GO TO 432
          ENDDO
          GO TO 440
        ENDIF

!*          4.3.2       PWC

 432    CONTINUE
        ZPWCPERR = RMDI
        ZPWCOERR = RMDI
        ZPWCFERR = RMDI
        IF(NMKCMVSE(  6,KCCDSQNO,KCOBSQNO).EQ.0)             GO TO 440
        IF(ZPWC  .NE.RMDI)           THEN
          IVFLG  = IPWCFLG
          IVNM   = NVNUMB(  6)

!*          4.3.2.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZPWCPERR)
!           IF(ZPWCPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0HIRTOIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                      '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' BUFR LATIT.    : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' BUFR LONGI.    : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!              WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!              WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!              GO TO 440
!           ENDIF
!        ENDIF

!*          4.3.2.2     OBSERVATION ERROR

!        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
!    1               ZTPRES,ZRPRES,
!    2               ZPWCOERR)
!        IF(ZPWCOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0HIRTOIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' BUFR LATIT.    : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' BUFR LONGI.    : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.   : '',I10)')   IVNM
!           WRITE(NOUT,'('' PRESSURE       : '',F10.2)') ZTPRES
!           WRITE(NOUT,'('' REF.L. PRESSURE: '',F10.2)') ZRPRES
!           GO TO 440
!        ENDIF

!*          4.3.2.3     FINAL OBSERVATION ERROR

!        IF(LERRPERS)              THEN
!           CALL FINOERR(ZPWCPERR,ZPWCOERR,ZPWCFERR)
!        ELSE
!           ZPWCFERR = ZPWCOERR
!        ENDIF

!*          4.3.2.4     CREATE BODY ENTRY

          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZPWC    ,
     &     ZPWCOERR,ZPWCPERR,ZPWCFERR,IPFLG   ,IVFLG   ,
     &     IDATEV2                                      )

!*          4.3.2.5     PWC NOT PRESENT; CREATE BODY ANYWAY

        ELSE
          IVFLG   = 0
          IVNM    = NVNUMB(  6)
          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &     PREPORT ,KREPORT ,IREPLEN ,KHEADERL,
     &     PBODYE  ,KBODYE  ,KBODYEL ,
     &     KBODYEFL,KBODYERL,KBODYETL,
     &     IVNM    ,NPRESVC ,ZTPRES  ,ZRPRES  ,ZPWC    ,
     &     ZPWCOERR,ZPWCPERR,ZPWCFERR,IPFLG   ,IVFLG   ,
     &     IDATEV2                                      )
        ENDIF

!*          4.4         CLOSE THE LOOP

  440   continue
      ENDDO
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
     &   NBTORASL(KBCDSQNO,KBOTSQNO).EQ.NMDI.OR.
     &   NBVTEPOS(KBCDSQNO         ).EQ.NMDI    )      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE HIRTOIN'')')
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

!*          5.3.2.1     PERSISTENCE ERROR

!        IF(LERRPERS)              THEN
!           CALL OBSPERR(IVNM,ZTPRES,ZRPRES,
!                        KCOBTYP,KCCDTYP,ZLAT,ZLON,ZTIMDIF,
!    1                   ZWEIGHT,ZRADPERR)
!           IF(ZRADPERR.EQ.RMDI)        THEN
!              WRITE(NOUT,'(''0HIRTOIN; PERSISTENCE ERROR'',
!    1                      '' NOT ASSIGNED,'',
!    2                      '' HENCE BODY ENTRY NOT CREATED'')')
!              WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
!              WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
!              WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
!              WRITE(NOUT,'('' CHANNEL     : '',I10)')   JRADS
!              GO TO 540
!           ENDIF
!        ENDIF

!*          5.3.2.2     OBSERVATION ERROR

!        CALL OBSERR(IVNM,KCOBTYP,KCOBSQNO,KCCDTYP,KCCDSQNO,ZLAT,ZLON,
!    1               ZTPRES,ZRPRES,
!    2               ZRADOERR)
!        IF(ZRADOERR.EQ.RMDI)        THEN
!           WRITE(NOUT,'(''0HIRTOIN; OBSERVATION ERROR'',
!    1                   '' NOT ASSIGNED,'',
!    2                   '' HENCE BODY ENTRY NOT CREATED'')')
!           WRITE(NOUT,'('' BUFR LATIT. : '',F10.2)') ZLAT
!           WRITE(NOUT,'('' BUFR LONGI. : '',F10.2)') ZLON
!           WRITE(NOUT,'('' VARIABLE NO.: '',I10)')   IVNM
!           WRITE(NOUT,'('' CHANNEL     : '',I10)')   JRADS
!           GO TO 540
!        ENDIF

!*          5.3.2.3     FINAL OBSERVATION ERROR

!        IF(LERRPERS)              THEN
!           CALL FINOERR(ZRADPERR,ZRADOERR,ZRADFERR)
!        ELSE
!           ZRADFERR = ZRADOERR
!        ENDIF

!*          5.3.2.4     CREATE BODY ENTRY

          IF(NMKCMVSE( 50,KCCDSQNO,KCOBSQNO).EQ.0)        GO TO 540
          IDATEV2 = 0
          CALL TOVSBE(KCOBTYP ,KCCDTYP ,KCOBSQNO,KCCDSQNO,INOBDYE ,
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
!*
!-----------------------------------------------------------------------

!        7.             FORM ANALYSIS THICKNESS/PWC LAYERS
!                       ----------------------------------


!*          7.1         ANALYSIS THICKNESS/PWC LAYERS

      IF(.NOT.LOBTHLAY.OR.
     &   .NOT.LOBPWLAY    )             THEN

!*          7.1.1       THICKNESS LAYERS

        IF(.NOT.LOBTHLAY)                 THEN
          IVNO    = NVNUMB(  4)
          ITLEN   = NOTHLAY
          CALL THICPWC(PREPORT,KREPORT,IREPLEN,
     &     IVNO   ,ITLEN  ,TTHLAY ,BTHLAY)
        ENDIF

!*          7.1.2       PWC LAYERS

        IF(.NOT.LOBPWLAY)                 THEN
          IVNO    = NVNUMB(  6)
          ITLEN   = NOPWLAY
          CALL THICPWC(PREPORT,KREPORT,IREPLEN,
     &     IVNO   ,ITLEN  ,TPWLAY ,BPWLAY)
        ENDIF
      ENDIF

!*          7.2         OUTPUT CMA REPORT LENGTH

      KREPLEN = IREPLEN

!*          7.3         CMA REPORT CREATED SWITCH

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
      END SUBROUTINE HIRTOIN
