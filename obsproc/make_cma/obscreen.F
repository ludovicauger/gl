      SUBROUTINE OBSCREEN(KBUFREP,PBUFREP,KBUFLEN,KBUFSPL,PBUFSPL
     &,                   KBOBTYP,KBCDTYP,KFLPOS,KSBPOS
     &,                   KREPUQN,KNOREPS,KREP
     &,                   KBUPROR,KBUREPE,KBUREPR
     &,                   KCMPROR,KCMREPE,KCMREPR,KCMREPL,KREPSQN
     &,                   k_seqno_list, knum_seqno_list, KNOSOL
     &,                   KMXRRL
     &,                   KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY
     &,                   KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO
     &,                   PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO
     &,                   KTDLST ,KTDLEN ,KTDEXP ,KTDEXL
     &,                   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO
     &,                   PTDLSTO,        PTDEXPO
     &,                   KDATA,PDATA
     &,                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2
     &,                   PREPORT,PHEADER,PBODYE,KREPORT,KHEADER,KBODYE
     &,                   PGLOBCMA,KGLOBCMA,KGLCMAP,KCMAARL,KNOCMAM
     &,                   PGLOBBUF,KGLOBBUF,KGLBUFP,KBUFARL,KNOBUFM
     &,                   KBUFMEL
     &,                   KSATIDS ,KNOSATOB                            )


!**** SUBROUTINE OBSCREEN - SCREEN INPUT BUFR DATA

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        SCREEN INPUT BUFR DATA

!**   INTERFACE
!     ---------

!        CALL OBSCREEN(KBUFREP,PBUFREP,KBUFLEN,KBUFSPL,PBUFSPL,
!                      KBOBTYP,KBCDTYP,KFLPOS,KSBPOS,
!                      KREPUQN,KNOREPS,KREP,
!                      KBUPROR,KBUREPE,KBUREPR,
!                      KCMPROR,KCMREPE,KCMREPR,KCMREPL,KREPSQN,KNOSOL,
!                      KMXRRL,
!                      KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY ,
!                      KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO ,
!                      PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO,
!                      KTDLST ,KTDLEN ,KTDEXP ,KTDEXL ,
!                      KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                      PTDLSTO,        PTDEXPO,
!                      KDATA,PDATA,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                      PREPORT,PHEADER,PBODYE,KREPORT,KHEADER,KBODYE,
!                      PGLOBCMA,KGLOBCMA,KGLCMAP,KCMAARL,KNOCMAM,
!                      PGLOBBUF,KGLOBBUF,KGLBUFP,KBUFARL,KNOBUFM,
!                      KBUFMEL ,
!                      KSATIDS ,KNOSATOB                            )
!     WHERE :
!            KBUFREP = BUFR REPORT(S)
!            PBUFREP = BUFR REPORT(S)
!            KBUFLEN = LEN. OF BUFR REPORT(S)
!            KBOBTYP = OBS. TYPE (CMA)
!            KBCDTYP = CODE TYPE (CMA)
!            KFLPOS  = BUFR FLAG POSITIONS
!            KSBPOS  = BUFR SUBSTITUTION VALUES POSITIONS
!            KBUPROR = BUFR STATS. FOR NO. OF PROCESSED REPS.
!            KBUREPE = BUFR STATS. FOR NO. OF EXTRACTED REPS.
!            KBUREPR = BUFR STATS. FOR NO. OF RETREIVED REPS.
!            KCMPROR = CMA STATS. FOR NO. OF PROCESSED REPS.
!            KCMREPE = CMA STATS. FOR NO. OF PROCESSED REPS.
!            KCMREPR = CMA STATS. FOR NO. OF PROCESSED REPS.
!            KCMREPL = CMA STATS. FOR REPS. LENS.
!            KREPSQN = REPORT SEQUENCE NO.
!            KNOSOL  = SCAT. INTERFACE NO SOLUTION COUNTER
!            KNOREPS = ORIGINAL NO. OF BUFR REPORTS IN THE MESSAGE
!            KREP    = CURRENT REPORT NO.
!            KMXRRL  = MAX. LEN. OF REPORT
!            KSUP    = INPUT BUFR SUP. ARRAY
!            KSEC0   = INPUT BUFR SECTION 0
!            KSEC1   = INPUT BUFR SECTION 1
!            KSEC2   = INPUT BUFR SECTION 2
!            KSEC3   = INPUT BUFR SECTION 3
!            KSEC4   = INPUT BUFR SECTION 4
!            KKEY    = INPUT BUFR KEY
!            KSUPO   = OUTPUT BUFR SUP. ARRAY
!            KSEC0O  = OUTPUT BUFR SECTION 0
!            KSEC1O  = OUTPUT BUFR SECTION 1
!            KSEC2O  = OUTPUT BUFR SECTION 2
!            KSEC3O  = OUTPUT BUFR SECTION 3
!            KSEC4O  = OUTPUT BUFR SECTION 4
!            KEYO    = OUTPUT BUFR KEY
!            PSUPO   = OUTPUT BUFR SUP. ARRAY
!            PSEC0O  = OUTPUT BUFR SECTION 0
!            PSEC1O  = OUTPUT BUFR SECTION 1
!            PSEC2O  = OUTPUT BUFR SECTION 2
!            PSEC3O  = OUTPUT BUFR SECTION 3
!            PSEC4O  = OUTPUT BUFR SECTION 4
!            PKEYO   = OUTPUT BUFR KEY
!            KTDLST  = INPUT NON EXPANDED DESCRIPTORS
!            KTDLEN  = LEN. OF KTDLST
!            KTDEXP  = INPUT EXPANDED DESCRIPTORS
!            KTDEXL  = LEN. OF KTDEXP
!            KTDLSTO = OUTPUT NON EXPANDED DESCRIPTORS
!            KTDLENO = LEN. OF KTDLSTO
!            KTDEXPO = OUTPUT EXPANDED DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXPO
!            PTDLSTO = OUTPUT NON EXPANDED DESCRIPTORS
!            PTDEXPO = OUTPUT EXPANDED DESCRIPTORS
!            KDATA   = ARRAY FOR BUFR ENCODING
!            PDATA   = ARRAY FOR BUFR ENCODING
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  = EXPANDED CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            PREPORT = CMA REPORT
!            PHEADER = CMA REPORT HEADER
!            PBODYE  = CMA REPORT BODY
!            KREPORT = CMA REPORT
!            KHEADER = CMA REPORT HEADER
!            KBODYE  = CMA REPORT BODY
!            PGLOBCMA= GLOBAL OUTPUT CMA ARRAY
!            KGLOBCMA= GLOBAL OUTPUT CMA ARRAY
!            KGLCMAP = CURRENT POSITION OF GLOBAL OUTPUT CMA ARRAY
!            KCMAARL = LENGTH OF CMA OUTPUT ARRAY
!            KNOCMAM = NO. OF OUTPUT CMA REPORTS
!            PGLOBBUF= GLOBAL OUTPUT BUFR ARRAY
!            KGLOBBUF= GLOBAL OUTPUT BUFR ARRAY
!            KGLBUFP = CURRENT POSITION OF GLOBAL OUTPUT BUFR ARRAY
!            KNOBUFM = NO. OF OUTPUT BUFR REPORTS
!            KBUFARL = LENGTH OF BUFR OUTPUT ARRAY
!            KNOBUFM = NO. OF OUTPUT BUFR REPORTS
!            KBUFMEL = LENGTHS OF BUFR REPORTS
!            KSATIDS = SAT. IDs
!            KNOSATOB= NO. OF SAT. OBS.

!        OBSCREEN IS CALLED BY SUBROUTINE SCANBUFR

!     METHOD
!     ------

!        AN APPROPIRIATE OBS. PROCESSING IS CALLED.


!     EXTERNALS
!     ---------

!        EXPBUFSC- EXPAND BUFR SECTIONS
!        BUOCTMAP- BUFR OBS./CODE TYPE MAPPING
!        CMOCTMAP- CMA OBS./CODE TYPE MAPPING
!        EXPBUFR - EXPAND BUFR MESSAGE
!        BUFRFOT - CHECK BUFR FORMAT
!        PRESPLIT- PREPARE BUFR SPLIT
!        BUF2CMAT- MAP BUFR OBS./CODE TYPES TO CMA
!        GETHEADL- GET CMA REPORT HEADER LEN.
!        GETBODYL- GET CMA BODY ENTRY LEN.
!        LANSUIN - PROCESS LAND SURFACE REPORTS
!        SEASUIN - PROCESS SEA SURFACE REPORTS
!        AIREPIN - PROCESS AIREP REPORTS
!        UPPAIIN - PROCESS UPPERAIR REPORTS
!        SATSOIN - PROCESS SATELLITE REPORTS
!        SATOBIN - PROCESS SATOB REPORTS
!        SATAMIN - PROCESS SATOB AMV REPORTS
!        PAOBSIN - PROCESS PAOB REPORTS
!        SCATSIN - PROCESS SCAT. REPORTS
!        PRTBUFR - PRINT BUFR REPORT(S)
!        INT2CHAR- INTEGER TO CHARACTER CONVERSION
!        ADDCMAR - ADD CMA REPORT
!        RETBUFR - RETRIAVE BUFR REPORT
!        RETCMA  - RETRIAVE CMA REPORT
!        BUCOMP  - SPLIT COMPRESSED BUFR
!        SPLITCR - SPLIT COMPRESSED BUFR
!        ADDBUFRR- ADD BUFR REPORT
!        ENDRUN  - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGRBUL ,NMXBR    ,
     &            NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NBUFRED  ,NPBUFRE  ,LBUFRFC  ,LBOPRPRO ,LBSSPLIT ,
     &            LBFCFAIL
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE COMSUP   , ONLY : NSP005   ,NSP006
      USE COMSEC0  , ONLY : NS0003
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE YOMCOCTP , ONLY : NSATEM
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,
     &            NBLSSTH2 ,NBLSSTAS ,NBLSSTH3 ,NBOTSSUR ,NBSSSTD1 ,
     &            NBSSSTAS ,NBSSSTRS ,NBSSSTS1 ,NBSSSTS2 ,NBSSSTD2 ,
     &            NBSSSTD3 ,NBOTUPAS ,NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,
     &            NBUSSTTS ,NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTSATS ,
     &            NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,NBSSTPAO ,
     &            NBSSTSLT ,NBSSTSPW ,NBSSTSHT ,NBSSTSME ,NBSSTTLT ,
     &            NBSSTTPW ,NBSSTTHT ,NBSSTTME ,NBOTAIRE ,NBAISTAI ,
     &            NBAISTCO ,NBAISTAM ,NBAISTAC ,NBOTSATO ,NBSOSTTW ,
     &            NBSOSTWO ,NBSOSTT1 ,NBSOSTT2 ,NBSOST86 ,NBSOST87,
     &            NBOTERS1 ,
     &            NBERST01 ,NBERST02 ,NBERST03 ,NBOTPAOB ,NBPAST01
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMCMHDR , ONLY : NCMSID
      USE YOMMKCMA , ONLY : LIFDBACK
      USE YOMGLP   , ONLY : LBOTLSUR ,LBLSSTSY ,LBLSSTH1 ,LBLSSTSA ,
     &            LBLSSTH2 ,LBLSSTAS ,LBLSSTH3 ,LBOTSSUR ,LBSSSTD1 ,
     &            LBSSSTAS ,LBSSSTRS ,LBSSSTS1 ,LBSSSTS2 ,LBSSSTD2 ,
     &            LBSSSTD3 ,LBOTUPAS ,LBUSSTPI ,LBUSSTPS ,LBUSSTWP ,
     &            LBUSSTTS ,LBUSSTTD ,LBUSSTTM ,LBUSSTTE ,LBOTSATS ,
     &            LBSSTHT1 ,LBSSTHT2 ,LBSSTHT3 ,LBSSTHT4 ,LBSSTSLT ,
     &            LBSSTSPW ,LBSSTSHT ,LBSSTSME ,LBSSTTLT ,LBSSTTPW ,
     &            LBSSTTHT ,LBSSTTME ,LBOTAIRE ,LBAISTAI ,LBAISTCO ,
     &            LBAISTAM ,LBAISTAC ,LBOTSATO ,LBSOSTTW ,LBSOSTWO ,
     &            LBSOSTT1 ,LBSOSTT2 ,LBSOST86 ,LBSOST87 ,LBOTERS1 ,
     &            LBERST01 ,LBERST02 ,LBERST03 ,LBOTPAOB ,LBPAST01
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRBUFR
      USE YOMCIOD  , ONLY : CTEMPBF
      USE YOMIOD   , ONLY : NOUT     ,NTEMPBF

#include "implic.h"
      CHARACTER*14 CLUNIT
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
     & PBUFREP (KBUFLEN    )  , PBUFSPL(NPBFLI) 

     & ,PVALUES (KDIM1,KDIM2)

     & ,PSUPO   (NPSUP      )  , PSEC0O (NPSEC0) , PSEC1O(NPSEC1)
     & ,PSEC2O  (NPSEC2     )  , PSEC3O (NPSEC3) , PSEC4O(NPSEC4)
     & ,PKEYO   (NPKEY      )

     & ,PTDLSTO (NPELEM     )  , PTDEXPO(NPELEM)

     & ,PDATA   (NPELEM     )

     & ,PREPORT (NMXCRL     )  , PHEADER(NMXHEL) , PBODYE(NMXBEL)

     & ,PGLOBCMA(NMXGRCML   )

     & ,PGLOBBUF(NMXGRBUL   )

!-----------------------------------------------------------------------

      INTEGER
     & KBUFREP (KBUFLEN      ) , KBUFSPL(NPBFLI       )

     & ,KSUP    (NPSUP        ) , KSEC0  (NPSEC0       ) , 
     &  KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2       ) , KSEC3  (NPSEC3       ) , 
     &  KSEC4 (NPSEC4)
     & ,KKEY    (NPKEY        )

     & ,KSUPO   (NPSUP        ) , KSEC0O (NPSEC0       ) , 
     &  KSEC1O(NPSEC1)
     & ,KSEC2O  (NPSEC2       ) , KSEC3O (NPSEC3       ) , 
     &  KSEC4O(NPSEC4)
     & ,KEYO    (NPKEY        )

     & ,KTDLST  (NPELEM       ) , KTDEXP (NPELEM       )

     & ,KTDLSTO (NPELEM       ) , KTDEXPO(NPELEM       )

     & ,KDATA   (NPELEM       )

     & ,KREPORT (NMXCRL       ) , KHEADER(NMXHEL       ) , 
     &  KBODYE(NMXBEL)

     & ,KBUPROR (NMXBST,NMXBOT) , KBUREPE(NMXBST,NMXBOT)
     & ,KBUREPR (NMXBST,NMXBOT)

      INTEGER
     & KCMPROR (NMXOCT,NMXOTP) , KCMREPE(NMXOCT,NMXOTP)
     & ,KCMREPR (NMXOCT,NMXOTP) , KCMREPL(NMXOCT,NMXOTP)

     & ,KFLPOS  (KDIM1,KDIM2  ) , KSBPOS (KDIM1,KDIM2  )

     & ,KGLOBCMA(NMXGICML     )

     & ,KGLOBBUF(NMXGRBUL     )

     & ,KBUFMEL (NMXBR        )

     & ,KSATIDS (NMXSATS      ) , KNOSATOB(NMXSATS     )

      integer k_seqno_list(knum_seqno_list)                           

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET LOCAL VARIABLES
!                       ----------------------

      LLPRMRP  = .FALSE.
      ISLOT    = 1
!*
!-----------------------------------------------------------------------

!        1.             PREPARE BUFR MESSAGE PROCESSING
!                       -------------------------------


!*          1.1         DECODE BUFR SECTIONS 0,1 AND 2

      IERR   = 0
      LLFAIL = .TRUE.
      CALL EXPBUFSC(KREPUQN,KBUFREP,PBUFREP,KBUFLEN,
     &              KSUP,KSEC0,KSEC1,KSEC2,
     &              LLFAIL,IERR                     )

!*          1.2         CHECK BUFR EDITION

      DO JBE = 1 , NPBUFRE
        IF(KSEC0(NS0003).EQ.NBUFRED(JBE))            THEN
          GO TO 130
        ENDIF
      ENDDO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
      WRITE(NOUT,'('' NOT EXPECTED BUFR EDITION'')')
      WRITE(NOUT,'('' FOUND BUFR EDITION   :'',I10)') KSEC0(NS0003)
      CALL ENDRUN

!*          1.3         GET BUFR OBS./CODE TYPE

 130  CONTINUE
      IBOBTYP = KSEC1   (NS1006)
      IBCDTYP = KSEC1   (NS1007)
      IF(IBOBTYP.NE.KBOBTYP.AND.
     &   IBCDTYP.NE.KBCDTYP     )              THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
        WRITE(NOUT,'('' BUFR OBS./SUB-TYPE MIX UP'')')
        WRITE(NOUT,'('' INPUT BUFR OBS. TYPE:'',I10)') KBOBTYP
        WRITE(NOUT,'('' INPUT BUFR SUB-TYPE :'',I10)') KBCDTYP
        WRITE(NOUT,'('' FOUND BUFR OBS. TYPE:'',I10)') IBOBTYP
        WRITE(NOUT,'('' FOUND BUFR SUB-TYPE :'',I10)') IBCDTYP
        CALL ENDRUN
      ENDIF

!*          1.4         BUFR ARRAYS DIMENSIONS

      IDIM2   = KSUP    (NSP006)
      IDIM1   = NPVALS/IDIM2
      IF(IDIM1 .NE.KDIM1  .AND.
     &   IDIM2 .NE.KDIM2       )              THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
        WRITE(NOUT,'('' BUFR DIMENSIONS MIX UP'')')
        WRITE(NOUT,'('' INPUT BUFR DIM. 1:'',I10)') KDIM1
        WRITE(NOUT,'('' INPUT BUFR DIM. 2:'',I10)') KDIM2
        WRITE(NOUT,'('' FOUND BUFR DIM. 1:'',I10)') IDIM1
        WRITE(NOUT,'('' FOUND BUFR DIM. 2:'',I10)') IDIM2
        CALL ENDRUN
      ENDIF
      INOREPS = KSUP    (NSP006)

!*          1.5         CHECK FOR COMPRESSED MESSAGES IF
!                       BUFR OBS. PRE-PROCESSING ON

      IF(LBOPRPRO)           THEN
        IF(INOREPS.GT.1)       THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
          WRITE(NOUT,'('' BUFR OBS. PRE-PROCESSING ON,'',
     &     '' COMPRESSED BUFR MESSAGES STILL PRESENT'')')
          CALL ENDRUN
        ENDIF
      ENDIF

!*          1.7         MAP BUFR OBS./CODE TYPES IN SQ. NOS.

      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO)

!*          1.8         CHECK FOR BUFR OBS./SUB-TYPE ASKED FOR


!*          1.8.1       LAND SURFACE

      IF(IBOBTYP.EQ.NBOTLSUR)          THEN
        IF(.NOT.LBOTLSUR                          .OR.
     &   (IBCDTYP.EQ.NBLSSTSY.AND..NOT.LBLSSTSY).OR.
     &   (IBCDTYP.EQ.NBLSSTH1.AND..NOT.LBLSSTH1).OR.
     &   (IBCDTYP.EQ.NBLSSTSA.AND..NOT.LBLSSTSA).OR.
     &   (IBCDTYP.EQ.NBLSSTH2.AND..NOT.LBLSSTH2).OR.
     &   (IBCDTYP.EQ.NBLSSTAS.AND..NOT.LBLSSTAS).OR.
     &   (IBCDTYP.EQ.NBLSSTH3.AND..NOT.LBLSSTH3)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  
         

!*          1.8.2       SEA SURFACE

      ELSEIF(IBOBTYP.EQ.NBOTSSUR)     THEN
        IF(.NOT.LBOTSSUR                          .OR.
     &   (IBCDTYP.EQ.NBSSSTD1.AND..NOT.LBSSSTD1).OR.
     &   (IBCDTYP.EQ.NBSSSTAS.AND..NOT.LBSSSTAS).OR.
     &   (IBCDTYP.EQ.NBSSSTRS.AND..NOT.LBSSSTRS).OR.
     &   (IBCDTYP.EQ.NBSSSTS1.AND..NOT.LBSSSTS1).OR.
     &   (IBCDTYP.EQ.NBSSSTS2.AND..NOT.LBSSSTS2).OR.
     &   (IBCDTYP.EQ.NBSSSTD2.AND..NOT.LBSSSTD2).OR.
     &   (IBCDTYP.EQ.NBSSSTD3.AND..NOT.LBSSSTD3)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.3       UPPER AIR SOUNDINGS

      ELSEIF(IBOBTYP.EQ.NBOTUPAS)     THEN
!       IF(IBCDTYP.EQ.NBUSSTPS)          THEN
!         WRITE(NOUT,'(''0****************************'')')
!         WRITE(NOUT,'('' SUBROUTINE OBSCREEN'')')
!         WRITE(NOUT,'('' PILOT SHIP FOUND'')')
!         WRITE(NOUT,'('' NOT SEEN BEFORE'')')
!         WRITE(NOUT,'(''0****************************'')')
!         CALL ENDRUN
!       ENDIF  
!        IF(IBCDTYP.EQ.NBUSSTTD)          THEN
!           WRITE(NOUT,'(''0****************************'')')
!           WRITE(NOUT,'('' SUBROUTINE OBSCREEN'')')
!           WRITE(NOUT,'('' TEMP DROP FOUND'')')
!           WRITE(NOUT,'('' NOT SEEN BEFORE'')')
!           WRITE(NOUT,'(''0****************************'')')
!           CALL ENDRUN
!        ENDIF  
!        IF(IBCDTYP.EQ.NBUSSTTM)          THEN
!           WRITE(NOUT,'(''0****************************'')')
!           WRITE(NOUT,'('' SUBROUTINE OBSCREEN'')')
!           WRITE(NOUT,'('' MOBILE TEMP FOUND'')')
!           WRITE(NOUT,'('' NOT SEEN BEFORE'')')
!           WRITE(NOUT,'(''0****************************'')')
!           CALL ENDRUN
!        ENDIF  

        IF(.NOT.LBOTUPAS                          .OR.
     &   (IBCDTYP.EQ.NBUSSTPI.AND..NOT.LBUSSTPI).OR.
     &   (IBCDTYP.EQ.NBUSSTPS.AND..NOT.LBUSSTPS).OR.
     &   (IBCDTYP.EQ.NBUSSTWP.AND..NOT.LBUSSTWP).OR.
     &   (IBCDTYP.EQ.NBUSSTTS.AND..NOT.LBUSSTTS).OR.
     &   (IBCDTYP.EQ.NBUSSTTD.AND..NOT.LBUSSTTD).OR.
     &   (IBCDTYP.EQ.NBUSSTTM.AND..NOT.LBUSSTTM).OR.
     &   (IBCDTYP.EQ.NBUSSTTE.AND..NOT.LBUSSTTE)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.4       SATELLITE SOUNDINGS

      ELSEIF(IBOBTYP.EQ.NBOTSATS)     THEN
        IF(IBCDTYP.EQ.NBSSTPAO)          THEN
          WRITE(NOUT,'(''0****************************'')')
          WRITE(NOUT,'('' SUBROUTINE OBSCREEN'')')
          WRITE(NOUT,'('' PAOB AS SAT. REPORT NOT EXPECTED'')')
          WRITE(NOUT,'(''0****************************'')')
          CALL ENDRUN
        ENDIF  

        IF(.NOT.LBOTSATS                          .OR.
     &   (IBCDTYP.EQ.NBSSTHT1.AND..NOT.LBSSTHT1).OR.
     &   (IBCDTYP.EQ.NBSSTHT2.AND..NOT.LBSSTHT2).OR.
     &   (IBCDTYP.EQ.NBSSTHT3.AND..NOT.LBSSTHT3).OR.
     &   (IBCDTYP.EQ.NBSSTHT4.AND..NOT.LBSSTHT4).OR.
     &   (IBCDTYP.EQ.NBSSTSLT.AND..NOT.LBSSTSLT).OR.
     &   (IBCDTYP.EQ.NBSSTSPW.AND..NOT.LBSSTSPW).OR.
     &   (IBCDTYP.EQ.NBSSTSHT.AND..NOT.LBSSTSHT).OR.
     &   (IBCDTYP.EQ.NBSSTSME.AND..NOT.LBSSTSME).OR.
     &   (IBCDTYP.EQ.NBSSTTLT.AND..NOT.LBSSTTLT).OR.
     &   (IBCDTYP.EQ.NBSSTTPW.AND..NOT.LBSSTTPW).OR.
     &   (IBCDTYP.EQ.NBSSTTHT.AND..NOT.LBSSTTHT).OR.
     &   (IBCDTYP.EQ.NBSSTTME.AND..NOT.LBSSTTME)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.5       AIREPS

      ELSEIF(IBOBTYP.EQ.NBOTAIRE)     THEN
        IF(.NOT.LBOTAIRE                          .OR.
     &   (IBCDTYP.EQ.NBAISTAI.AND..NOT.LBAISTAI).OR.
     &   (IBCDTYP.EQ.NBAISTCO.AND..NOT.LBAISTCO).OR.
     &   (IBCDTYP.EQ.NBAISTAM.AND..NOT.LBAISTAM).OR.
     &   (IBCDTYP.EQ.NBAISTAC.AND..NOT.LBAISTAC)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.6       SATOBS

      ELSEIF(IBOBTYP.EQ.NBOTSATO)     THEN
        IF(.NOT.LBOTSATO                          .OR.
     &   (IBCDTYP.EQ.NBSOSTTW.AND..NOT.LBSOSTTW).OR.
     &   (IBCDTYP.EQ.NBSOSTWO.AND..NOT.LBSOSTWO).OR.
     &   (IBCDTYP.EQ.NBSOSTT1.AND..NOT.LBSOSTT1).OR.
     &   (IBCDTYP.EQ.NBSOSTT2.AND..NOT.LBSOSTT2).OR.
     &   (IBCDTYP.EQ.NBSOST86.AND..NOT.LBSOST86).OR.
     &   (IBCDTYP.EQ.NBSOST87.AND..NOT.LBSOST87)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.7       SCAT/SSMI

      ELSEIF(IBOBTYP.EQ.NBOTERS1)     THEN
        IF(.NOT.LBOTERS1                          .OR.
     &   (IBCDTYP.EQ.NBERST01.AND..NOT.LBERST01).OR.
     &   (IBCDTYP.EQ.NBERST02.AND..NOT.LBERST02).OR.
     &   (IBCDTYP.EQ.NBERST03.AND..NOT.LBERST03)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.8       PAOB

      ELSEIF(IBOBTYP.EQ.NBOTPAOB)     THEN
        IF(.NOT.LBOTPAOB                          .OR.
     &   (IBCDTYP.EQ.NBPAST01.AND..NOT.LBPAST01)    ) THEN
          KREPSQN  = KREPSQN + INOREPS
          GO TO 8
        ENDIF  

!*          1.8.9       UNKNOWN BUFR OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
        WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE'')')
        WRITE(NOUT,'('' BUFR OBS. TYPE: '',I10)') IBOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             PREPARE BUFR MESSAGE FOR CMA CREATION
!                       -------------------------------------


!*          2.1         EXPAND BUFR MESSAGE

      LLWDEBUG = .TRUE.
      CALL EXPBUFR(KBUFREP,PBUFREP,KBUFLEN,LLWDEBUG,KREPUQN,
     &             KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &             KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &             PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!*          2.2         TEST FOR EXPECTED FORMAT/SUB-TYPE CHANGE

      LLSWAPST = .FALSE.
      LLBUFRFC = LBUFRFC
      LLPRINT  = .TRUE.

!*          2.2.1       SPECIAL CASE FOR LAND SURFACE OBS.

      IF(IBOBTYP.EQ.NBOTLSUR)          THEN
         IF(IBCDTYP.EQ.NBLSSTSY.OR.
     &      IBCDTYP.EQ.NBLSSTSA.OR.
     &      IBCDTYP.EQ.NBLSSTAS    )          THEN
           LLBUFRFC = .TRUE.
           LLPRINT  = .FALSE.
         ENDIF
      ENDIF

!*          2.2.2       FORMAT TEST

 222  CONTINUE
      IF(.NOT.LLBUFRFC)                                   GO TO 230
      LLFAIL  = .FALSE.
      CALL BUFRFOT(IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO
     &,            KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY
     &,            KDIM1,KDIM2
     &,            KTDLST,KTDLEN,KTDEXP,KTDEXL
     &,            CDNAMES,CDUNITS,CDVALS,PVALUES
     &,            LLFAIL,LLPRINT                              )

!*          2.2.2.1     FORMAT TEST FAILED, BUT LAND SURFACE OBS.
!                       TRY CHANGING SUB-TYPE

      IF(LLFAIL)     THEN

!*          2.2.2.1.1   SUB-TYPE CHANGE DID NOT HELP

        IF(LLSWAPST)        THEN
          WRITE(NOUT,'(''0OBSCREEN; BUFR SUBTYPE CHANGE'',
     &     '' DID NOT HELP'')')
          IF(LBFCFAIL)        THEN
             CALL ENDRUN
          ENDIF
        ENDIF

!*          2.2.2.1.2   CHANGE SUB-TYPE

        IF(IBOBTYP.EQ.NBOTLSUR)          THEN
           IF(IBCDTYP.EQ.NBLSSTSY)          THEN
             IBCDTYP = NBLSSTH1
           ELSEIF(IBCDTYP.EQ.NBLSSTSA)     THEN
             IBCDTYP = NBLSSTH2
           ELSEIF(IBCDTYP.EQ.NBLSSTAS)     THEN
             IBCDTYP = NBLSSTH3
           ELSE
             IF(LBFCFAIL)        THEN
               CALL ENDRUN
             ENDIF
           ENDIF
           CALL BUOCTMAP(NOUT,
     &      'CODETOSQ',IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO )
           LLSWAPST = .TRUE.
           LLPRINT  = .TRUE.
           GO TO 222
        ELSE
           IF(LBFCFAIL)        THEN
             CALL ENDRUN
           ENDIF
        ENDIF
      ENDIF

!*          2.2.2.2     IF SUB-TYPE CHECK AGAIN IF ASKED FOR

      IF(LLSWAPST)        THEN
        IF(IBCDTYP.EQ.NBLSSTH1.AND..NOT.LBLSSTH1)       GO TO 8
        IF(IBCDTYP.EQ.NBLSSTH2.AND..NOT.LBLSSTH2)       GO TO 8
        IF(IBCDTYP.EQ.NBLSSTH3.AND..NOT.LBLSSTH3)       GO TO 8
      ENDIF

!*          2.3         LENGTH OF EXPANDED MESSAGES

 230  CONTINUE
      ILIM    = KSUP    (NSP005)

!*          2.4         CHECK FOR COMPRESSED MESSAGES IF
!                       BUFR OBS. PRE-PROCESSING ON

      LLCOMPR = .FALSE.
      IPLAT   = 0
      IPLON   = 0
      IPYEAR  = 0
      IPMON   = 0
      IPDAY   = 0
      IPHOUR  = 0
      IPMIN   = 0
      IPSEC   = 0
      IPSTID  = 0
      IPSTID2 = 0
      ISTY    = 0
      IF(.NOT.LBOPRPRO)                    THEN
        IF(KSUP(NSP006).GT.1.AND.
     &   LIFDBACK              )           THEN
          LLCOMPR = .TRUE.
          IF(LBSSPLIT)                             GO TO 3
          CALL PRESPLIT(KREPUQN,KDATA,
     &     IPLAT,IPLON,
     &     IPYEAR,IPMON,IPDAY,IPHOUR,IPMIN,IPSEC,
     &     IPSTID,IPSTID2,ISTY,
     &     KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY,
     &     KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO,
     &     KTDLST ,KTDLEN ,KTDEXP ,KTDEXL ,
     &     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &     CDNAMES,KDIM1,KDIM2                          )
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             PREPARE CMA REPORT CREATION
!                       ---------------------------

 3    CONTINUE

!*          3.1         MAP BUFR OBS./CODE TYPES INTO CMA ONES

      CALL BUF2CMAT(IBOBTYP,IBCDTYP,ICOBTYP,ICCDTYP)

!*          3.2         MAP CMA OBS./CODE TYPES IN SQ. NOS.

      CALL CMOCTMAP('CODETOSQ',NOUT,ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO)

!*          3.3         GET CMA HEADER LENGTH

      IHEADFL  = 0
      IHEADOL  = 0
      IHEADERL = IHEADFL + IHEADOL
      CALL GETHEADL(ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &              IHEADFL,IHEADOL,IHEADERL          )

!*          3.4         GET CMA BODY ENTRY LENGTH

      IBODYEFL = 0
      IBODYERL = 0
      IBODYETL = 0
      IBODYEL  = IBODYEFL + IBODYERL + IBODYERL
      CALL GETBODYL(ICOBTYP ,ICCDTYP ,ICOBSQNO,ICCDSQNO,
     &              IBODYEFL,IBODYERL,IBODYETL,IBODYEL  )
!*
!-----------------------------------------------------------------------

!        4.             LOOP OVER BUFR REPORTS WITHIN THE MESSAGE
!                       -----------------------------------------

      DO JN  = 1 , INOREPS
        IN       = JN
        LLMESAGE = .FALSE.
        LLTAKEN  = .FALSE.
        IREPLEN  = 0

!*          4.1         UPDATE PROCESSED CMA's COUNTER

        KCMPROR(ICCDSQNO,ICOBSQNO) = KCMPROR(ICCDSQNO,ICOBSQNO) + 1

!*          4.2         UPDATE CMA REPORT SEQUENCE NO.

        KREPSQN  = KREPSQN + 1
        IF(LMPP)                             THEN
          if (KREPSQN .le. knum_seqno_list)    then
            irepsqn  = k_seqno_list(KREPSQN)
          else
            irepsqn  = 0
            WRITE(NOUT,'(''0WARNING IN SUBROUTINE OBSCREEN'')')
            WRITE(NOUT,'('' ATTEMPT TO EXCEED CMA SEQ. NO. LIST'',
     &                   '' LENGTH'')')
            WRITE(NOUT,'('' LIST LENGTH = '',I10)') knum_seqno_list
            WRITE(NOUT,'('' LIST INDEX  = '',I10)') KREPSQN
            WRITE(NOUT,'('' ==> CMA SEQ. NO. SET TO '',I10)') irepsqn
          endif
        ELSE
          irepsqn  = KREPSQN
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.             BRANCH OFF 
!                       ----------


!*          5.1         LAND SURFACE

        IF(IBOBTYP.EQ.NBOTLSUR)          THEN
          CALL LANSUIN(IN,
     &     IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &     ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &     KFLPOS,KSBPOS,ILIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,irepsqn,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )

!*          5.2         SEA SURFACE

        ELSEIF(IBOBTYP.EQ.NBOTSSUR)     THEN
          CALL SEASUIN(IN,
     &     IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &     ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &     KFLPOS,KSBPOS,ILIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,irepsqn,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )

!*          5.3         UPPER AIR SOUNDINGS

        ELSEIF(IBOBTYP.EQ.NBOTUPAS)     THEN
          CALL UPPAIIN(IN,
     &     IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &     ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &     KFLPOS,KSBPOS,ILIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,irepsqn,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )

!*          5.4         SATELLITE SOUNDINGS

        ELSEIF(IBOBTYP.EQ.NBOTSATS)     THEN
          CALL SATSOIN(IN,
     &     IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &     ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &     KFLPOS,KSBPOS,ILIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,irepsqn,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )

!*          5.5         AIREPS

        ELSEIF(IBOBTYP.EQ.NBOTAIRE)     THEN
          CALL AIREPIN(IN,
     &     IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &     ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &     KFLPOS,KSBPOS,ILIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,irepsqn,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )

!*          5.6         SATOBS

        ELSEIF(IBOBTYP.EQ.NBOTSATO)     THEN
          IF( (IBCDTYP.EQ.NBSOSTTW) .OR.
     &        (IBCDTYP.EQ.NBSOSTWO) .OR.
     &        (IBCDTYP.EQ.NBSOSTT1) .OR.
     &        (IBCDTYP.EQ.NBSOSTT2) .OR.
     &        (IBCDTYP.EQ.NBSOST86)      ) THEN

            CALL SATOBIN(IN,
     &       IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &       ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &       KFLPOS,KSBPOS,ILIM,
     &       PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &       LLMESAGE,LLTAKEN,
     &       PREPORT,KREPORT,IREPLEN,irepsqn,
     &       PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &       PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &       IBODYETL )
          ELSEIF(IBCDTYP.EQ.NBSOST87) THEN
            CALL SATAMIN(IN,
     &       IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &       ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &       KFLPOS,KSBPOS,ILIM,
     &       PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &       LLMESAGE,LLTAKEN,
     &       PREPORT,KREPORT,IREPLEN,irepsqn,
     &       PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &       PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &       IBODYETL )
          ENDIF  


!*          5.7         SCAT/SSMI

        ELSEIF(IBOBTYP.EQ.NBOTERS1)     THEN

!*          5.7.1       SCAT

          IF(IBCDTYP.EQ.NBERST01.OR.
     &     IBCDTYP.EQ.NBERST02    )      THEN
            CALL SCATSIN(IN,
     &                   IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &                   ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &                   KFLPOS,KSBPOS,ILIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LLMESAGE,LLTAKEN,
     &                   PREPORT,KREPORT,IREPLEN,irepsqn,KNOSOL,
     &                   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &                   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &                                                     IBODYETL )
          ELSEIF(IBCDTYP.EQ.NBERST03)     THEN
            CALL SSMISIN(IN,
     &                   IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &                   ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &                   KFLPOS,KSBPOS,ILIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LLMESAGE,LLTAKEN,
     &                   PREPORT,KREPORT,IREPLEN,irepsqn,
     &                   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &                   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &                                                     IBODYETL )
          ENDIF  

!*          5.8         PAOB

        ELSEIF(IBOBTYP.EQ.NBOTPAOB)     THEN
          CALL PAOBSIN(IN,
     &     IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,
     &     ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO,
     &     KFLPOS,KSBPOS,ILIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,irepsqn,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )

!*          5.9         UNKNOWN BUFR OBS. TYPE

        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
          WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE'')')
          WRITE(NOUT,'('' BUFR OBS. TYPE: '',I10)') IBOBTYP
          CALL ENDRUN
        ENDIF

!*          5.10        MESSAGE TO BE PRINTED

        IF(LLMESAGE)        THEN
          WRITE(NOUT,'('' BUFR MES. NO. :'',I10)')   KREPUQN
          WRITE(NOUT,'('' REPORT NO.    :'',I10)')   IN
          WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)')   IBOBTYP
          WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)')   IBCDTYP
          IF(LLPRMRP)          THEN
            CALL PRTBUFR(IN,IN,
     &                   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &                   KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
          ENDIF
        ENDIF
!*
!-----------------------------------------------------------------------

!        6.             ADD REPORT ONTO A FILE OR A COLLECTION ARRAY
!                       --------------------------------------------

        IF(.NOT.LLTAKEN)                               GO TO 7

!*          6.0         FIND OUT/CHECK SLOT NO.


!*          6.0.1       SLOT NO.

!     IOBSCDAT = IYMD2C(KREPORT(NCMDAT))
!     IOBSSTIM = KREPORT(NCMETM)
!     IOBSETIM = KREPORT(NCMETM)
!     CALL CHKDATE(IOBSCDAT,IOBSSTIM,IOBSETIM)
!     IDAY=IOBSCDAT - IANCDAY + NCENDA
!     IHOUR=KREPORT(NCMETM)/100
!     IMIN =KREPORT(NCMETM)-(KREPORT(NCMETM)/100)*100
!     IHOUR=MIN0(IMIN+29,60)/60 + IHOUR
!     ITIME=(IHOUR+IDAY*24) - NANTIM/(100*100) +
!    1          NCENHO
!     ITIME=(ITIME-1)/NTIMSL + 1

!*          6.0.2       CHECK SLOT NO.

!     IF(ITIME.LT.1 .OR. ITIME.GT.NUMTIM) THEN
!        WRITE(NOUT,'('' TIME SLOT OUT OF RANGE'',
!    1                '';OBS. T.='',I4,'';AN. T.='',I4,
!    2                '';SLOT NO.='',I6)')
!    3   KREPORT(NCMETM),NANTIM/100,ITIME
!        GO TO 7
!     ENDIF

!     IF(.NOT.L3DVAR.AND.LNOEDGES)   THEN
!        LLEDGE = .FALSE.
!        IF(ITIME.EQ.1)                 THEN
!           IF(IMIN.GE.30.OR.IMIN.LE.0)    THEN
!              LLEDGE = .TRUE.
!           ENDIF
!        ELSE IF(ITIME.EQ.NUMTIM)       THEN
!           IF(IMIN.LT.30.AND.IMIN.GT.0)   THEN
!              LLEDGE = .TRUE.
!           ENDIF
!        ENDIF
!        IF(LLEDGE)    THEN
!           WRITE(NOUT,'('' TIME EDGE CHECK:'',
!           WRITE(NOUT,'('' TIME SLOT OUT OF RANGE'',
!    1                   '';OBS. T.='',I4,'';AN. T.='',I4,
!    2                   '';SLOT NO.='',I6)')
!    3         KREPORT(NCMETM),NANTIM/100,ITIME
!           GO TO 7
!        ENDIF
!     ENDIF

!*          6.1         STATISTICS ON EXTRACTED REPORTS


!*          6.1.1       ACCUMULATION ARRAYS AND COUNTERS

        KBUREPE(IBCDSQNO,IBOTSQNO) = KBUREPE(IBCDSQNO,IBOTSQNO) + 1
        KCMREPE(ICCDSQNO,ICOBSQNO) = KCMREPE(ICCDSQNO,ICOBSQNO) + 1
        IF(IREPLEN.GT.KMXRRL)      THEN
          KMXRRL = IREPLEN
        ENDIF

!*          6.1.2       TOTAL LENGTH OF CMA REPORTS

        KCMREPL(ICCDSQNO,ICOBSQNO) = KCMREPL(ICCDSQNO,ICOBSQNO) +
     &   IREPLEN

!*          6.1.3       UPDATE SAT. ID./COUNTERS

        IF(ICOBTYP.EQ.NSATEM)      THEN
          CALL INT2CHAR(CLSATID,KREPORT(NCMSID ),1,8,8)
          READ (CLSATID,'(I8)') ISATID
          DO JSAT = 1 , NMXSATS
            IF(KSATIDS(JSAT).NE.0)           THEN
              IF(ISATID.EQ.KSATIDS(JSAT))      THEN
                KNOSATOB(JSAT) = KNOSATOB(JSAT) + 1
                GO TO 620
              ENDIF
            ENDIF
          ENDDO

          DO JSAT = 1 , NMXSATS
            IF(     KSATIDS(JSAT).EQ.0)      THEN
              KSATIDS (JSAT) = ISATID
              KNOSATOB(JSAT) = KNOSATOB(JSAT) + 1
              GO TO 620
            ENDIF
          ENDDO

          WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
          WRITE(NOUT,'('' TOO MANY SATELLITES'')')
          DO JSAT = 1 , NMXSATS
            WRITE(NOUT,'('' SATELLITE: '',I2,'' ID: '',I4)') 
     &       JSAT,KSATIDS(JSAT)
          ENDDO
          WRITE(NOUT,'('' UNEXPECTED ID : '',I4)') ISATID
          CALL ENDRUN
        ENDIF

!*          6.2         ADD A CMA REPORT

 620    CONTINUE
        CALL ADDCMAR (PREPORT ,KREPORT ,IREPLEN,
     &   ISLOT   ,
     &   PGLOBCMA,KGLOBCMA,KCMAARL,KGLCMAP,KNOCMAM)

!*          6.3         PRINT REPORTS


!*          6.3.1       IS THIS BUFR REPORT TO BE PRINTED OUT

        IF(LOPRBUFR)            THEN
          CALL RETBUFR(IN,IN,
     &     KBUREPR,KBUFREP,PBUFREP,KBUFLEN,
     &     IBOBTYP,IBCDTYP,KREPUQN,
     &     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &     KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
        ENDIF

!*          6.3.2       IS THIS CMA REPORT TO BE PRINTED OUT

        IF(LOPRCMA )            THEN
!        CALL CONRCM2I(PREPORT,KREPORT)
          CALL RETCMA  (KREPORT,PREPORT,IREPLEN,KCMREPR)
        ENDIF

!*          6.4         ADD OR WRITE BUFR REPORT OUT (FOR FEEDBACK)

        IF(LIFDBACK)               THEN

!*          6.4.1       IF COMPRESSED CREATE A SINGLE REPORT AND ADD

          IF(LLCOMPR)                 THEN
            IFIRST   = IN
            ILAST    = IN
            IBUFSPLL = NPBFLI

!*          6.4.1.1     BUFR SOFTWARE SPLIT TOOL

            IF(.NOT.LBSSPLIT)                             GO TO 6412
            LLADDREP = .FALSE.
            IERR = 0
            CALL BUCOMP(IFIRST,ILAST,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,
     &                  KSEC4,KDIM1,CDNAMES,CDUNITS,NPVALS,PVALUES,
     &                  CDVALS,KTDLEN,KTDLST,KTDEXL,KTDEXP,
     &                  IBUFSPLL,KBUFSPL,IERR)
            IF(IERR.NE.0)               THEN
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSCREEN'')')
              WRITE(NOUT,'('' ERROR SPLITTING COMPRESED'',
     &         '' BUFR MESSAGE'')')
              WRITE(NOUT,'('' ERROR         :'',I10)') IERR
              WRITE(NOUT,'('' BUFR MES. NO. :'',I10)') KREPUQN
              WRITE(NOUT,'('' REPORT NO.    :'',I10)') IN
              WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') IBOBTYP
              WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') IBCDTYP
              CALL ENDRUN
            ENDIF
            GO TO 6413

!*          6.4.1.2     OUR SPLIT TOOL

 6412       CONTINUE
            CALL SPLITCR(ISLOT,IFIRST,ILAST,
     &                   IPLAT,IPLON,
     &                   IPYEAR,IPMON,IPDAY,IPHOUR,IPMIN,IPSEC,
     &                   IPSTID,IPSTID2,ISTY,
     &                   LLADDREP,KREPUQN,KBUFSPL,PBUFSPL,IBUFSPLL,
     &                   KDATA,PDATA,
     &                   KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY ,
     &                   KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO ,
     &                   PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO,
     &                   KTDLST ,KTDLEN ,KTDEXP ,KTDEXL ,
     &                   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                   PTDLSTO,        PTDEXPO,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   PGLOBBUF,KGLOBBUF,KGLBUFP,
     &                   KBUFMEL ,KBUFARL ,KNOBUFM                     )

!*          6.4.1.3     ADD NEWLY CREATED BUFR REPORT

 6413       CONTINUE
            IF(.NOT.LLADDREP)          THEN
              IUNIT = NTEMPBF(ISLOT)
              CLUNIT= CTEMPBF(ISLOT)
              CALL ADDBUFRR(PBUFSPL ,KBUFSPL ,IBUFSPLL,
     &         ISLOT   ,IUNIT   ,CLUNIT  ,
     &         PGLOBBUF,KGLOBBUF,KGLBUFP ,
     &         KBUFMEL ,KBUFARL ,KNOBUFM  )
            ENDIF

!*          6.4.2       SINGLE REPORT; JUST ADD IT

          ELSE
            IUNIT = NTEMPBF(ISLOT)
            CLUNIT= CTEMPBF(ISLOT)
            CALL ADDBUFRR(PBUFREP ,KBUFREP ,KBUFLEN,
     &                    ISLOT   ,IUNIT   ,CLUNIT  ,
     &                    PGLOBBUF,KGLOBBUF,KGLBUFP,
     &                    KBUFMEL ,KBUFARL ,KNOBUFM )
          ENDIF
        ENDIF
!*
!-----------------------------------------------------------------------

!        7.             CLOSE THE LOOP
!                       --------------

    7   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

 8    CONTINUE
      RETURN
      END SUBROUTINE OBSCREEN
