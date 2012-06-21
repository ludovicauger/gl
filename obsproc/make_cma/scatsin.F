      SUBROUTINE SCATSIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,KNOSOL,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SCATSIN - PROCESS INPUT SCATTEROMETERS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT SCATTEROMETERS

!**   INTERFACE
!     ---------

!        CALL SCATSIN(KN,
!                     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                     KFLPOS,KSBPOS,KLIM,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                     LDMESAGE,LDTAKEN,
!                     PREPORT,KREPORT,KREPLEN,KREPSQN,KNOSOL,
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
!            KNOSOL  = SCAT. INTERFACE NO SOLUTION COUNTER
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

!        SCATSIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        THE CMA SCAT. RECORD IS BUILT UP FROM THE EXPANDED BUFR ARRAYS.


!     EXTERNALS
!     ---------

!        REPSEL   - REPORT SELECTION
!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        RDBRFLG  - GET/CONVERT RDB BUFR REPORT FLAGS TO CMA ONES
!        GETREPP  - GET/CONVERT RDB BUFR REPORT PARAMETERS
!        GETSIGM0 - GET OBSERVED SIGMA 0's
!        GETWDF   - GET OBSERVED WIND DIRECTION/SPEED AND THEIR FLAGS
!        GETEUWI  - GET ESA UWI
!        ERS1IF   - SCAT. PROCESSING INTERFACE
!        GETHEAD  - GET CMA OBS. HEADER OPENED-UP
!        OBSCHAR  - CREATE CMA OBS. CHARACTERISTICS WORD
!        OBINSSP  - CREATE CMA OBS. INSTRUMENT SPEC. WORD
!        OBSDTTM  - FORM CMA OBS. SYNOPTIC DATE/TIME AND EXACT TIME
!        OBSFLG   - FORM CMA OBS. (REPORT) FLAG WORD
!        FILFHDR  - FILL FIXED PART OF THE CMA HEADER
!        SCATOHD  - OPTIONAL PART OF THE HEADER
!        ADDHEAD  - ADD CMA REPORT HEADER TO THE REPORT
!        SCATBE   - CREATE A CMA SCAT. REPORT BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE PARBUFR  , ONLY : JPBRADS  ,JPBESAS  ,JPBRSWI
      USE COMBUFR  , ONLY : NBSATPOS ,NPELEM   ,NBSCRASP ,NBSCNORS ,
     &            NBSCRASL ,NBSCRIAP ,NBSCRLAP ,NBSCRBSP ,NBSCRNFP ,
     &            NBSCRMPP ,NBSCESSP ,NBSCNOES ,NBSCESSL ,NBSCEWSP ,
     &            NBSCEWDP ,NBSCEUWP
      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC   ,
     &            RNLATLIM ,RSLATLIM ,RWLONLIM ,RELONLIM
      USE YOMNMCOD , ONLY : NSCACVC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMIRLN  ,NCMHLN   ,
     &            NCMIHLN  ,NCMHFLN  ,NCMFHILN ,NCMFHCLN ,NCMOHILN ,
     &            NCMBLN   ,NCMBILN  ,NCMBFL   ,NCMBFIL  ,NCMBRL   ,
     &            NCMBRIL  ,NCMBTL   ,NCMBTIL  ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMRFL   ,
     &            NCMRST   ,NCMREV1  ,NCMBOX   ,NCMSID   ,NCMSID2  ,
     &            NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,
     &            NCMSID8  ,NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,
     &            NCMTLA   ,NCMTLO   ,NCMREV2
      USE YOMMKCMA , ONLY : LSCATINT ,LSINOSOL ,LSCATTHI ,LTOTSCTH ,
     &            NMKCMVSE ,NBUFRVSE ,NTHINSCA
      USE YOMGLP   , ONLY : NTBMAR   ,NTFMAR
      USE YOMNMEV  , ONLY : NR2EVENT
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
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
     & PVALUES (KDIM1,KDIM2)

     & ,PREPORT (NMXCRL     )  ,  PHEADER( NMXHEL)  ,  PBODYE ( NMXBEL)

     & ,ZBRINAN(     JPBRADS)  ,  ZBRLOAN(JPBRADS)  ,  ZBRBASC(JPBRADS)
     & ,ZBRNOFI(     JPBRADS)  ,  ZBRMIPA(JPBRADS)
     & ,ZNOISEM(     JPBRADS)

     & ,ZBEWISP(     JPBESAS)  ,  ZBEWIDI(JPBESAS)  ,  ZBEUWIP(JPBESAS)
     & ,ZBESAWU(     JPBESAS)  ,  ZBESAWV(JPBESAS)

     & ,ZU     (     JPBRSWI)  ,  ZV     (JPBRSWI)
     & ,ZINRES (     JPBRSWI)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXCRL       ),KHEADER(       NMXHEL),KBODYE  (NMXBEL)

     & ,KFLPOS  (KDIM1,KDIM2  ),KSBPOS (KDIM1,KDIM2  )

     & ,IBRINANF(JPBRADS),IBRLOANF(JPBRADS),IBRBASCF(JPBRADS)
     & ,IBRNOFIF(JPBRADS),IBRMIPAF(JPBRADS)

     & ,IBESAWSF(JPBESAS),IBESAWDF(JPBESAS),IBEUWIPF(JPBESAS)
     & ,IBESAWUF(JPBESAS),IBESAWVF(JPBESAS)

     & ,IUFLAG  (JPBRSWI),IVFLAG  (JPBRSWI)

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
      ISTID  = 0
      CALL GETREPP(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &             KN,
     &             PVALUES,CDVALS,KDIM1,KDIM2,
     &             IYEAR,IMONTH,IDAY,IHOUR,IMIN,ISEC,CLSTID,ISTID,
     &             ZLAT,ZLON,ZALT)

!*          1.1.1       CHECK IF POSITION PRESENT/WITHIN LIMITS

      IF(ZLAT  .EQ.RMDI.OR.
     &   ZLON  .EQ.RMDI    )                 THEN
        WRITE(NOUT,'(''0SCATSIN; LAT. OR LON. MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLAT.GT.RNLATLIM.OR.
     &   ZLAT.LT.RSLATLIM    )               THEN
        WRITE(NOUT,'(''0SCATSIN; LAT. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' N. LAT. LIM.: '',F10.2)') RNLATLIM
        WRITE(NOUT,'('' S. LAT. LIM.: '',F10.2)') RSLATLIM
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

      IF(ZLON.LT.RWLONLIM.OR.
     &   ZLON.GT.RELONLIM    )               THEN
        WRITE(NOUT,'(''0SCATSIN; LON. VALUE OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' W. LON. LIM.: '',F10.2)') RWLONLIM
        WRITE(NOUT,'('' E. LON. LIM.: '',F10.2)') RELONLIM
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.2       CHECK IF DATE/TIME PRESENT AND WITHIN LIMITS

      IF(IYEAR .EQ.NMDI.OR.
     &   IMONTH.EQ.NMDI.OR.
     &   IDAY  .EQ.NMDI.OR.
     &   IHOUR .EQ.NMDI.OR.
     &   IMIN  .EQ.NMDI.OR.
     &   ISEC  .EQ.NMDI    )                 THEN
        WRITE(NOUT,'(''0SCATSIN; DATE OR TIME MISSING,'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' BUFR YEAR   : '',I10)')   IYEAR
        WRITE(NOUT,'('' BUFR MONTH  : '',I10)')   IMONTH
        WRITE(NOUT,'('' BUFR DAY    : '',I10)')   IDAY
        WRITE(NOUT,'('' BUFR HOUR   : '',I10)')   IHOUR
        WRITE(NOUT,'('' BUFR MINUTE : '',I10)')   IMIN
        WRITE(NOUT,'('' BUFR SECONDE: '',I10)')   ISEC
        LLMESAGE = .TRUE.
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
        WRITE(NOUT,'(''0SCATSIN; TIME OUT OF RANGE;'',
     &   '' HENCE REPORT NOT CREATED'')')
        WRITE(NOUT,'('' TIME DIFF.  : '',F10.2)') ZTIMDIF
        LDMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.1.6       CHECK IF OBS. WANTED


!*          1.1.6.1     BY THINNING CRITERIUM

      LLACCEPT = .TRUE.
      IF(LSCATTHI)        THEN
        II       = MOD(KN-1,19) + 1
        IJ       = (KN+18) / 19
        ITHIII   = MOD(II,NTHINSCA)
        ITHIIJ   = MOD(IJ,NTHINSCA)
        IF(ITHIII.EQ.(NTHINSCA-1).AND.
     &   ITHIIJ.EQ.(NTHINSCA-1)     )    THEN
          GO TO 117
        ELSE
          LLACCEPT = .FALSE.
          IF(LTOTSCTH)                               GO TO 6
        ENDIF
      ENDIF

!*          1.1.7       CONVERT STATION ID.

 117  CONTINUE
      CALL CHAR2INT(CLSTID,ISTIDST,1,8,8)

!*          1.1.8       GET SATTELITE TRACK

      ZSATRACK = RMDI
      ISATRACK = NBSATPOS(KBCDSQNO)
      IF(ISATRACK.NE.NMDI)                             THEN
        IF(.NOT.(PVALUES(ISATRACK,KN).GE.RDWMLIM.AND.
     &   PVALUES(ISATRACK,KN).LE.RUPMLIM     ))  THEN
          ZSATRACK = PVALUES(ISATRACK,KN)
        ENDIF
      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCATSIN'')')
        WRITE(NOUT,'('' SAT. TRACK INFO. POS. NOT DEFINED:'')')
      ENDIF

!*          1.1.9       GET SATELLITE IDENTIFIER

      ISATIDPOS=NMDI
      DO I=1,NPELEM
        IF(ISATIDPOS.EQ.NMDI.AND.    
     &     CDNAMES(I).EQ.'SATELLITE IDENTIFIER')
     &     ISATIDPOS=I
      ENDDO
      IF(ISATIDPOS.NE.NMDI) THEN
        ZSATID=PVALUES(ISATIDPOS,KN)
        IF(ZSATID.EQ.1..OR.ZSATID.EQ.2.) THEN
          ISATID=NINT(ZSATID)
        ELSE
          WRITE(NOUT,'(''0SCATSIN; SATELLITE IDENTIFIER MISSING;'',
     &     '' HENCE REPORT NOT CREATED'')')
          LLMESAGE = .TRUE.
          GO TO 6
        ENDIF
      ELSE
        WRITE(NOUT,'(''0SCATSIN; SATELLITE IDENTIFIER NOT DEFINED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.2         SEE IF QC AND MAP FLAG POSITIONS

      LLQC   = .FALSE.
      LLBIAS = .FALSE.
      CALL QCCAMAP(LLQC,LLBIAS,KFLPOS,KSBPOS,
     &             KBOBTYP,KBOTSQNO,KBCDTYP,KBCDSQNO,
     &             KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!*          1.2.1       QC IS NOT EXPECTED FOR SCATTEROMETERS

      IF(LLQC)        THEN
        WRITE(NOUT,'(''0SCATSIN; QC PRESENT, BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.2.2       BIAS CORRECTION (SUB. VALUES) NOT EXPECTED

      IF(LLBIAS)           THEN
        WRITE(NOUT,'(''0SCATSIN; BIAS CORR. (SUB. VAL.) PRESENT,'',
     &   '' BUT NOT EXPECTED;'',
     &   '' HENCE REPORT NOT CREATED'')')
        LLMESAGE = .TRUE.
        GO TO 6
      ENDIF

!*          1.3         REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT)
!                       THERE ARE NO FLAGS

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

!        2.             OBSERVATION VARIABLES AND THEIR FLAGS
!                       -------------------------------------
!                       EXTRACTION FROM BUFR REPORT
!                       ---------------------------


!*          2.1         RADAR SECTIONS

      IF(NBSCRASP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCNORS(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCRASL(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCRIAP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCRLAP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCRBSP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCRNFP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCRMPP(KBCDSQNO).EQ.NMDI    )          THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCATSIN'')')
        WRITE(NOUT,'('' RADAR SECTION NOT DEFINED'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NBSCRASP      :'')') NBSCRASP(KBCDSQNO)
        WRITE(NOUT,'('' NBSCNORS      :'')') NBSCNORS(KBCDSQNO)
        WRITE(NOUT,'('' NBSCRASL      :'')') NBSCRASL(KBCDSQNO)
        WRITE(NOUT,'('' NBSCRIAP      :'')') NBSCRIAP(KBCDSQNO)
        WRITE(NOUT,'('' NBSCRLAP      :'')') NBSCRLAP(KBCDSQNO)
        WRITE(NOUT,'('' NBSCRBSP      :'')') NBSCRBSP(KBCDSQNO)
        WRITE(NOUT,'('' NBSCRNFP      :'')') NBSCRNFP(KBCDSQNO)
        WRITE(NOUT,'('' NBSCRMPP      :'')') NBSCRMPP(KBCDSQNO)
        CALL ENDRUN
      ENDIF

!*          2.1.1       LOOP OVER RADAR SECTIONS

      DO JRS = 1 , NBSCNORS(KBCDSQNO)

!*          2.1.2       SECTION POSITION

        IOFFSET = (JRS-1)*NBSCRASL(KBCDSQNO)

!*          2.1.3       GET:
!                       1. RADAR INCIDENCE ANGLE
!                       2. RADAR BEAM AZIMUTH
!                       3. RADAR BACK SCATTER
!                       4. NOISE FIGURE
!                       5. MISSING PACKET COUNTER

        ZBRBASC (JRS) = RMDI
        IBRBASCF(JRS) =    0
        ZBRINAN (JRS) = RMDI
        IBRINANF(JRS) =    0
        ZBRLOAN (JRS) = RMDI
        IBRLOANF(JRS) =    0
        ZBRNOFI (JRS) = RMDI
        IBRNOFIF(JRS) =    0
        ZBRMIPA (JRS) = RMDI
        IBRMIPAF(JRS) =    0
        CALL GETSIGM0(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &   KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZBRBASC(JRS),IBRBASCF(JRS),
     &   ZBRINAN(JRS),IBRINANF(JRS),
     &   ZBRLOAN(JRS),IBRLOANF(JRS),
     &   ZBRNOFI(JRS),IBRNOFIF(JRS),
     &   ZBRMIPA(JRS),IBRMIPAF(JRS) )

!*          2.1.4       CLOSE THE LOOP

      ENDDO

!*          2.2         ESA WIND SECTIONS

      IF(NBSCESSP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCNOES(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCESSL(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCEWSP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCEWDP(KBCDSQNO).EQ.NMDI.OR.
     &   NBSCEUWP(KBCDSQNO).EQ.NMDI    )      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCATSIN'')')
        WRITE(NOUT,'('' ESA SECTION NOT DEFINED:'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   KBOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   KBCDTYP
        WRITE(NOUT,'('' NBSCESSP      :'',I10)')   NBSCESSP
        WRITE(NOUT,'('' NBSCNOES      :'',I10)')   NBSCNOES
        WRITE(NOUT,'('' NBSCESSL      :'',I10)')   NBSCESSL
        WRITE(NOUT,'('' NBSCEWSP      :'',I10)')   NBSCEWSP
        WRITE(NOUT,'('' NBSCEWDP      :'',I10)')   NBSCEWDP
        WRITE(NOUT,'('' NBSCEUWP      :'',I10)')   NBSCEUWP
        CALL ENDRUN
      ENDIF

!*          2.2.1       LOOP OVER ESA SECTIONS

      DO JES = 1 , NBSCNOES(KBCDSQNO)

!*          2.2.2       SECTION POSITION

        IOFFSET = (JES-1)*NBSCESSL(KBCDSQNO)

!*          2.2.3       GET ESA WINDS

        ZBEWISP (JES) = RMDI
        IBESAWSF(JES) = 0
        ZBEWIDI (JES) = RMDI
        IBESAWDF(JES) = 0
        IF(NBUFRVSE( 48,KBCDSQNO,KBOTSQNO).EQ.0.AND.
     &   NBUFRVSE( 49,KBCDSQNO,KBOTSQNO).EQ.0     )        GO TO 224
        CALL GETWDF(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &   KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZBEWIDI (JES),ZBEWISP (JES),
     &   IBESAWDF(JES),IBESAWSF(JES) )

!*          2.2.4       GET UWI

 224    CONTINUE
        ZBEUWIP (JES) = RMDI
        IBEUWIPF(JES) = 0
        CALL GETEUWI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &   KFLPOS,KSBPOS,
     &   KN,PVALUES,KDIM1,KDIM2,
     &   LLQC,LLBIAS,IOFFSET,
     &   ZBEUWIP (JES),IBEUWIPF(JES))

!*          2.2.5       CONVERT ESA(DIR,SPD) TO (U,V)

        ZBESAWU (JES) = RMDI
        IBESAWUF(JES) = MAX(IBESAWSF(JES),IBESAWDF(JES))
        ZBESAWV (JES) = RMDI
        IBESAWVF(JES) = MAX(IBESAWSF(JES),IBESAWDF(JES))
        IF(ZBEWIDI(JES).NE.RMDI.AND.
     &   ZBEWISP(JES).NE.RMDI    )        THEN
          ZBESAWU(JES) = UCOM(ZBEWIDI(JES),ZBEWISP(JES))
          ZBESAWV(JES) = VCOM(ZBEWIDI(JES),ZBEWISP(JES))
        ENDIF 

!*          2.2.6       CLOSE THE LOOP

      ENDDO

!*          2.3         RETRIEVAL INTERFACE


!*          2.3.1       PRESET PAIR OF WIND COMPONENTS AND THEIR FLAGS

      ZU    (1)  = RMDI
      IUFLAG(1)  = 0
      ZV    (1)  = RMDI
      IVFLAG(1)  = 0

      ZU    (2)  = RMDI
      IUFLAG(2)  = 0
      ZV    (2)  = RMDI
      IVFLAG(2)  = 0

!*          2.3.2       PRESET PRODUCT FLAG

      IPROFL  = 0

!*          2.3.3       PRESET INVERSION RESIDUALS

      ZINRES(1)  = RMDI
      ZINRES(2)  = RMDI

!*          2.3.4       PRESET DIRECTIONAL SKILL

      ZDIRSKI = RMDI

!*          2.3.5       PRESET MODELLED NOISE

      DO JMS = 1 , NBSCNORS(KBCDSQNO)
        ZNOISEM(JMS) = RMDI
      ENDDO

!*          2.3.6       PRESET WIND ERROR

      ZWE     = RMDI

!*          2.3.7       CALL INTERFACE (NOT CLEAR WHAT TO DO WITH
!                       CELL NO.)

      IF(LSCATINT)          THEN
        INWIND = JPBRSWI
        LLNOSOL= .FALSE.
        ICELL  = NMDI
        CALL ERS1IF(ISATID,
     &   ZBEUWIP,ZBRLOAN,ZBRINAN,ZBRBASC,ZBRMIPA,ZBRNOFI,INWIND,
     &   IPROFL ,ZU     ,ZV     ,ZINRES ,ZDIRSKI,ZNOISEM,ZWE   ,ICELL,
     &   LLNOSOL                                                      )
        IF(LLNOSOL)      THEN
          KNOSOL = KNOSOL + 1
          IF(LSINOSOL)     THEN
            WRITE(NOUT,'(''0WARNING IN SUBROUTINE SCATSIN'')')
            WRITE(NOUT,'('' NO SOLUTION FROM ERS INTERFACE'')')
            WRITE(NOUT,'('' LAT.:'',F10.2)') ZLAT
            WRITE(NOUT,'('' LON.:'',F10.2)') ZLON
            WRITE(NOUT,'('' INPUT PARAMETERS:'')')
            WRITE(NOUT,'('' ZBEUWIP='',F15.5)') ZBEUWIP
            WRITE(NOUT,'('' ZBRLOAN='',F15.5)') ZBRLOAN
            WRITE(NOUT,'('' ZBRINAN='',F15.5)') ZBRINAN
            WRITE(NOUT,'('' ZBRBASC='',F15.5)') ZBRBASC
            WRITE(NOUT,'('' ZBRMIPA='',F15.5)') ZBRMIPA
            WRITE(NOUT,'('' ZBRNOFI='',F15.5)') ZBRNOFI
            WRITE(NOUT,'('' INWIND ='',I10)')   INWIND
            WRITE(NOUT,'('' OUTPUT PARAMETERS:'')')
            WRITE(NOUT,'('' IPROFL ='',I10)')   IPROFL
            WRITE(NOUT,'('' ZU     ='',F15.5)') ZU
            WRITE(NOUT,'('' ZV     ='',F15.5)') ZV
            WRITE(NOUT,'('' ZINRES ='',F15.5)') ZINRES
            WRITE(NOUT,'('' ZDIRSKI='',F15.5)') ZDIRSKI
            WRITE(NOUT,'('' ZNOISEM='',F15.5)') ZNOISEM
            WRITE(NOUT,'('' ZWE    ='',F15.5)') ZWE
            WRITE(NOUT,'('' CELL NO='',I10  )') ICELL
            CALL ENDRUN
          ENDIF
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             CMA OBSERVATION HEADER
!                       ----------------------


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


!*          3.4.1       THINNING EVENT

      IEV2WR = NCMFHL + NCMREV2(KCCDSQNO,KCOBSQNO)
      IF(.NOT.LLACCEPT)   THEN
        IEVENTNO = NR2EVENT( 1,KCOBSQNO)
        IEVENTVL = 1
        CALL SRGEVENT('SET E',KHEADER(IEV2WR ),IEVENTNO,IEVENTVL)
      ENDIF

!*          3.5         FILL UP OPTIONAL HEADER PART

      CALL SCATOHD(KCOBTYP ,KCCDTYP         ,KCOBSQNO,KCCDSQNO,
     &             KHEADER ,PHEADER         ,KHEADERL,
     &             INSSPEC ,KHEADER(IEV2WR ),
     &             ZSATRACK,ICELL           ,IPROFL            )

!*          3.6         STORE HEADER INTO THE REPORT'S ARRAY

      IREPLEN = KHEADERL
      CALL ADDHEAD(PREPORT,KREPORT,IREPLEN,PHEADER,KHEADER,KHEADERL)
!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OTPUT TO CMA)
!                       -------------------------------

      INOBDYE = 0

!*          4.0         VERTICAL COORDINATE

      IVERCO = NSCACVC
      IVECFL = 0

!*          4.1         RETREIVED U COMPONENT (1)

      IF(NMKCMVSE( 62,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 420  
      IF(ZU(1).NE.RMDI)        THEN
        ZVERCO = 1.
        IVFLG  = IUFLAG(  1)
        IVNM   = NVNUMB( 62)

!*          4.1.1       PERSISTENCE ERROR

        ZUPERR  = RMDI

!*          4.1.2       OBSERVATION ERROR

        ZUOERR  = ZWE

!*          4.1.3       FINAL OBSERVATION ERROR

        ZUFERR  = RMDI
        CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.1.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZU(1)   ,
     &   ZUOERR   ,ZUPERR   ,ZUFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                    )
      ENDIF

!*          4.2         RETREIVED V COMPONENT (1)

 420  CONTINUE
      IF(NMKCMVSE( 61,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 430  
      IF(ZV(1).NE.RMDI)        THEN
        ZVERCO = 1.
        IVFLG  = IVFLAG(  1)
        IVNM   = NVNUMB( 61)

!*          4.2.1       PERSISTENCE ERROR

        ZVPERR  = RMDI

!*          4.2.2       OBSERVATION ERROR

        ZVOERR  = ZWE

!*          4.2.3       FINAL OBSERVATION ERROR

        ZVFERR  = RMDI
        CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.2.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZV(1)   ,
     &   ZVOERR   ,ZVPERR   ,ZVFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                    )
      ENDIF

!*          4.3         RETREIVED U COMPONENT (2)

 430  CONTINUE
      IF(NMKCMVSE( 62,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 440  
      IF(ZU(2).NE.RMDI)        THEN
        ZVERCO = 2.
        IVFLG  = IUFLAG(  2)
        IVNM   = NVNUMB( 62)

!*          4.3.1       PERSISTENCE ERROR

        ZUPERR  = RMDI

!*          4.3.2       OBSERVATION ERROR

        ZUOERR  = ZWE

!*          4.3.3       FINAL OBSERVATION ERROR

        ZUFERR  = RMDI
        CALL FINOERR(ZUPERR,ZUOERR,ZUFERR)

!*          4.3.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZU(2)   ,
     &   ZUOERR   ,ZUPERR   ,ZUFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                    )
      ENDIF

!*          4.4         RETREIVED V COMPONENT (2)

 440  CONTINUE
      IF(NMKCMVSE( 61,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 450  
      IF(ZV(2).NE.RMDI)        THEN
        ZVERCO = 2.
        IVFLG  = IVFLAG(  2)
        IVNM   = NVNUMB( 61)

!*          4.4.1       PERSISTENCE ERROR

        ZVPERR  = RMDI

!*          4.4.2       OBSERVATION ERROR

        ZVOERR  = ZWE

!*          4.4.3       FINAL OBSERVATION ERROR

        ZVFERR  = RMDI
        CALL FINOERR(ZVPERR,ZVOERR,ZVFERR)

!*          4.4.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZV(2)   ,
     &   ZVOERR   ,ZVPERR   ,ZVFERR  ,IVECFL  ,IVFLG   ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                    )
      ENDIF

!*          4.5         FORE-BEAM SIGMA 0

 450  CONTINUE
      IF(NMKCMVSE( 53,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 460  
      IF(ZBRBASC(1).NE.RMDI)        THEN
        ZVERCO = 1.
        IVFLG  = IBRBASCF(1)
        IVNM   = NVNUMB( 53)

!*          4.5.1       PERSISTENCE ERROR

        ZFBPERR  = RMDI

!*          4.5.2       OBSERVATION ERROR (NOT SOLVED YET ?????)

        ZFBOERR  = ZNOISEM(1)

!*          4.5.3       FINAL OBSERVATION ERROR

        ZFBFERR  = ZFBOERR

!*          4.5.4       CREATE BODY ENTRY

        IDATEV2 = 0
        ZSIGMA0 = ZBRBASC(1)
        IF(ZSIGMA0.NE.RMDI)      THEN
          ZSIGMA0 = 10.**(ZSIGMA0/10.)
        ENDIF
        ZBEAMAZ = ZBRLOAN(1)
        ZINCDAN = ZBRINAN(1)
        IF(ZBEAMAZ.NE.RMDI)      THEN
          ZBEAMAZ = ZBEAMAZ * RADIANS
        ENDIF
        IF(ZINCDAN.NE.RMDI)      THEN
          ZINCDAN = ZINCDAN * RADIANS
        ENDIF
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZSIGMA0,
     &   ZFBOERR  ,ZFBPERR  ,ZFBFERR ,IVECFL  ,IVFLG  ,
     &   IDATEV2  ,
     &   ZBEAMAZ  ,ZINCDAN  ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                   )
      ENDIF

!*          4.6         MID-BEAM SIGMA 0

 460  CONTINUE
      IF(NMKCMVSE( 53,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 470  
      IF(ZBRBASC(2).NE.RMDI)        THEN
        ZVERCO = 2.
        IVFLG  = IBRBASCF(2)
        IVNM   = NVNUMB( 53)

!*          4.6.1       PERSISTENCE ERROR

        ZMBPERR  = RMDI

!*          4.6.2       OBSERVATION ERROR (NOT SOLVED YET ?????)

        ZMBOERR  = ZNOISEM(2)

!*          4.6.3       FINAL OBSERVATION ERROR

        ZMBFERR  = ZMBOERR

!*          4.6.4       CREATE BODY ENTRY

        IDATEV2 = 0
        ZSIGMA0 = ZBRBASC(2)
        ZBEAMAZ = ZBRLOAN(2)
        ZINCDAN = ZBRINAN(2)
        IF(ZSIGMA0.NE.RMDI)      THEN
          ZSIGMA0 = 10.**(ZSIGMA0/10.)
        ENDIF
        IF(ZBEAMAZ.NE.RMDI)      THEN
          ZBEAMAZ = ZBEAMAZ * RADIANS
        ENDIF
        IF(ZINCDAN.NE.RMDI)      THEN
          ZINCDAN = ZINCDAN * RADIANS
        ENDIF
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZSIGMA0,
     &   ZMBOERR  ,ZMBPERR  ,ZMBFERR ,IVECFL  ,IVFLG  ,
     &   IDATEV2  ,
     &   ZBEAMAZ  ,ZINCDAN  ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                   )
      ENDIF

!*          4.7         AFT-BEAM SIGMA 0

 470  CONTINUE
      IF(NMKCMVSE( 53,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 480  
      IF(ZBRBASC(3).NE.RMDI)        THEN
        ZVERCO = 3.
        IVFLG  = IBRBASCF(  3)
        IVNM   = NVNUMB  ( 53)

!*          4.7.1       PERSISTENCE ERROR

        ZABPERR  = RMDI

!*          4.7.2       OBSERVATION ERROR (NOT SOLVED YET ?????)

        ZABOERR  = ZNOISEM(3)

!*          4.7.3       FINAL OBSERVATION ERROR

        ZABFERR  = ZABOERR

!*          4.7.4       CREATE BODY ENTRY

        IDATEV2 = 0
        ZSIGMA0 = ZBRBASC(3)
        ZBEAMAZ = ZBRLOAN(3)
        ZINCDAN = ZBRINAN(3)
        IF(ZSIGMA0.NE.RMDI)      THEN
          ZSIGMA0 = 10.**(ZSIGMA0/10.)
        ENDIF
        IF(ZBEAMAZ.NE.RMDI)      THEN
          ZBEAMAZ = ZBEAMAZ * RADIANS
        ENDIF
        IF(ZINCDAN.NE.RMDI)      THEN
          ZINCDAN = ZINCDAN * RADIANS
        ENDIF
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZSIGMA0,
     &   ZABOERR  ,ZABPERR  ,ZABFERR ,IVECFL  ,IVFLG  ,
     &   IDATEV2  ,
     &   ZBEAMAZ  ,ZINCDAN  ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                   )
      ENDIF

!*          4.8         ESA U COMPONENT

 480  CONTINUE
      IF(NMKCMVSE( 56,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 490
      IF(ZBESAWU(1).NE.RMDI)           THEN
        ZVERCO = 1.
        IVFLG  = IBESAWUF(  1)
        IVNM   = NVNUMB ( 56)

!*          4.8.1       PERSISTENCE ERROR

        ZEUPERR = RMDI

!*          4.8.2       OBSERVATION ERROR

        ZEUOERR = RMDI

!*          4.8.3       FINAL OBSERVATION ERROR

        ZEUFERR = RMDI

!*          4.8.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE   ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZBESAWU(1),
     &   ZEUOERR  ,ZEUPERR  ,ZEUFERR ,IVECFL  ,IVFLG     ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                      )
      ENDIF

!*          4.9         ESA V COMPONENT

 490  CONTINUE
      IF(NMKCMVSE( 57,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 4100
      IF(ZBESAWV(1).NE.RMDI)           THEN
        ZVERCO = 1.
        IVFLG  = IBESAWVF(  1)
        IVNM   = NVNUMB ( 57)

!*          4.9.1       PERSISTENCE ERROR

        ZEVPERR = RMDI

!*          4.9.2       OBSERVATION ERROR

        ZEVOERR = RMDI

!*          4.9.3       FINAL OBSERVATION ERROR

        ZEVFERR = RMDI

!*          4.9.4       CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE   ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZBESAWV(1),
     &   ZEVOERR  ,ZEVPERR  ,ZEVFERR ,IVECFL  ,IVFLG     ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                      )
      ENDIF

!*          4.10        ESA WIND DIRECTION

 4100 CONTINUE
      IF(NMKCMVSE( 48,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 4110
      IF(ZBEWIDI(1).NE.RMDI)           THEN
        ZVERCO = 1.
        IVFLG  = IBESAWDF(  1)
        IVNM   = NVNUMB (  48)
        ZWIDI  = ZBEWIDI(1) * RADIANS

!*          4.10.1      PERSISTENCE ERROR

        ZEDPERR = RMDI

!*          4.10.2      OBSERVATION ERROR

        ZEDOERR = RMDI

!*          4.10.3      FINAL OBSERVATION ERROR

        ZEDFERR = RMDI

!*          4.10.4      CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE   ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZWIDI     ,
     &   ZEDOERR  ,ZEDPERR  ,ZEDFERR ,IVECFL  ,IVFLG     ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                      )
      ENDIF

!*          4.11        ESA WIND SPEED

 4110 CONTINUE
      IF(NMKCMVSE( 49,KCCDSQNO,KCOBSQNO).EQ.0)          GO TO 5
      IF(ZBEWISP(1).NE.RMDI)           THEN
        ZVERCO = 1.
        IVFLG  = IBESAWSF(  1)
        IVNM   = NVNUMB  ( 49)
        ZWISP  = ZBEWISP(1)

!*          4.11.1      PERSISTENCE ERROR

        ZESPERR = RMDI

!*          4.11.2      OBSERVATION ERROR

        ZESOERR = RMDI

!*          4.11.3      FINAL OBSERVATION ERROR

        ZESFERR = RMDI

!*          4.11.4      CREATE BODY ENTRY

        IDATEV2 = 0
        CALL SCATBE(KCOBTYP  ,KCCDTYP  ,KCOBSQNO,KCCDSQNO,INOBDYE   ,
     &   PREPORT  ,KREPORT  ,IREPLEN ,KHEADERL,
     &   PBODYE   ,KBODYE   ,KBODYEL ,
     &   KBODYEFL ,KBODYERL ,KBODYETL,  
     &   IVNM     ,IVERCO   ,ZVERCO  ,RMDI    ,ZWISP     ,
     &   ZESOERR  ,ZESPERR  ,ZESFERR ,IVECFL  ,IVFLG     ,
     &   IDATEV2  ,
     &   RMDI     ,RMDI     ,RMDI    ,
     &   ZINRES(1),ZINRES(2),ZDIRSKI                      )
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
      END SUBROUTINE SCATSIN
