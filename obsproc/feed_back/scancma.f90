      SUBROUTINE SCANCMA (CDRUN   ,KBUFI   ,PBUFI   ,
     &  KPLPAKET,KPLTYP   ,KPLSTP   ,
     &  KSUP    ,KSEC0    ,KSEC1    ,KSEC2    ,KSEC3    ,KSEC4   ,
     &  KKEY    ,KTDLST   ,KTDEXP   ,
     &  KPLSUP  ,KPLSEC0  ,KPLSEC1  ,KPLSEC2  ,KPLSEC3  ,KPLSEC4 ,
     &  KPLKEY  ,KPLTDLST ,KPLTDEXP ,KPLTDLEN ,KPLTDEXL ,
     &  PVALUES ,CDNAMES  ,CDUNITS  ,CDVALS   ,
     &  PPLVAL  ,CDPLNAM  ,CDPLUNI  ,CDPLVAL  ,
     &  PIGLOBUF,KIGLOBUF ,KIBUFARL ,KIGLBUFP ,KIBUFMEL ,
     &  KNOIBUFM,KBURUQNF ,KBURUQNT ,
     &  POGLOBUF,KOGLOBUF ,KOBUFARL ,KOGLBUFP ,KOBUFMEL ,KNOOBUFM,
     &  KBUPROR ,KBUREPE  ,KBUREPR  ,
     &  PREPORT ,KREPORT  ,
     &  PIGLOCMA,KIGLOCMA ,KICMAARL ,KIGLCMAP ,
     &  KNOICMAM,KCMRUQNF ,KCMRUQNT ,
     &  KCMPROR ,KCMREPE  ,KCMREPR                  )

!**** SUBROUTINE SCANCMA - PROCESS INPUT CMA DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT BUFR DATA

!**   INTERFACE
!     ---------

!        CALL SCANCMA (CDRUN   ,KBUFI   ,PBUFI   ,
!          KPLPAKET,KPLTYP   ,KPLSTP   ,
!          KSUP    ,KSEC0    ,KSEC1    ,KSEC2    ,KSEC3    ,KSEC4   ,
!          KKEY    ,KTDLST   ,KTDEXP   ,
!          KPLSUP  ,KPLSEC0  ,KPLSEC1  ,KPLSEC2  ,KPLSEC3  ,KPLSEC4 ,
!          KPLKEY  ,KPLTDLST ,KPLTDEXP ,KPLTDLEN ,KPLTDEXL ,
!          PVALUES ,CDNAMES  ,CDUNITS  ,CDVALS   ,
!          PPLVAL  ,CDPLNAM  ,CDPLUNI  ,CDPLVAL  ,
!          PIGLOBUF,KIGLOBUF ,KIBUFARL ,KIGLBUFP ,KIBUFMEL ,
!          KNOIBUFM,KBURUQNF ,KBURUQNT ,
!          POGLOBUF,KOGLOBUF ,KOBUFARL ,KOGLBUFP ,KOBUFMEL ,KNOOBUFM,
!          KBUPROR ,KBUREPE  ,KBUREPR  ,
!          PREPORT ,KREPORT  ,
!          PIGLOCMA,KIGLOCMA ,KICMAARL ,KIGLCMAP ,
!          KNOICMAM,KCMRUQNF ,KCMRUQNT ,
!          KCMPROR ,KCMREPE  ,KCMREPR                  )
!     WHERE:
!           CDRUN    = RUN TYPE
!           KBUFI    = BUFR REPORT(S)
!           PBUFI    = BUFR REPORT(S)
!           KPLPAKET =
!           KPLTYP   =
!           KPLSTP   =
!           KSUP     = BUFR SUP. ARRAY
!           KSEC0    = BUFR SEC. 0
!           KSEC1    = BUFR SEC. 1
!           KSEC2    = BUFR SEC. 2
!           KSEC3    = BUFR SEC. 3
!           KSEC4    = BUFR SEC. 4
!           KKEY     = BUFR KEY
!           KTDLST   = BUFR DESCRIPTORS (UNEXPANDED)
!           KTDEXP   = BUFR DESCRIPTORS (EXPANDED)
!           KPLSUP   =
!           KPLSEC0  =
!           KPLSEC1  =
!           KPLSEC2  =
!           KPLSEC3  =
!           KPLSEC4  =
!           KPLTDLST =
!           KPLTDEXP =
!           KPLTDLEN =
!           KPLTDEXL =
!           PVALUES  = BUFR VALUES
!           CDNAMES  = BUFR NAMES
!           CDUNITS  = BUFR UNITS
!           CDVALS   = BUFR CHARACTER VALUES
!           PPLVAL   =
!           CDPLNAM  =
!           CDPLUNI  =
!           CDPLVAL  =
!           PIGLOBUF = INPUT GLOBAL BUFR ARRAY
!           KIGLOBUF = INPUT GLOBAL BUFR ARRAY
!           KIGLBUFP = INPUT GLOBAL BUFR ARRAY CURRENT POINTER
!           KIBUFMEL = INPUT GLOBAL BUFR ARRAY REPORT LENGTHS
!           KNOIBUFM = NO. OF INPUT BUFR REPORTS
!           KBURUQNF = FIRST BUFR REPORT NO.
!           KBURUQNT = LAST BUFR REPORT NO. 
!           POGLOBUF = OUTPUT GLOBAL BUFR ARRAY
!           KOGLOBUF = OUTPUT GLOBAL BUFR ARRAY
!           KOGLBUFP = OUTPUT GLOBAL BUFR ARRAY CURRENT POINTER
!           KOBUFMEL = OUTPUT GLOBAL BUFR ARRAY REPORT LENGTHS
!           KNOOBUFM = NO. OF OUTPUT BUFR REPORTS
!           KBUPROR  = 
!           KBUREPE  =
!           KBUREPR  =
!           PREPORT  = CMA REPORT
!           KREPORT  = CMA REPORT
!           PIGLOCMA = GLOBAL CMA ARRAY
!           KIGLOCMA = GLOBAL CMA ARRAY
!           KIGLCMAP = GLOBAL CMA ARRAY CURRENT POINTER
!           KNOICMAM = NO. OF CMA REPORTS
!           KCMPROR  =
!           KCMREPE  =
!           KCMREPR  =

!        SCANCMA IS CALLED BY BUFDBACK

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, LOOPING OVER INPUT BUFR FILES
!     IS STARTED. ONCE THE BUFR SECTIONS 0, 1 AND 2 ARE DECODED
!     AN APPROPRIATE ROUTINE IS CALLED.

!     EXTERNALS
!     ---------

!        GETICMAR - GET CMA REPORT
!        GETIBUFR - GET BUFR REPORT
!        EXPBUFSC - DECODE BUFR SECTIONS 0,1 AND 2
!        IOREQ    - I/O
!        REPSEL   - REPORT SELECTION
!        EXPBUFR  - EXPAND BUFR REPORT
!        BUFRFOT  - BUFR FORMAT CHECK
!        BUF2CMAT - BUFR TO CMA OBS./CODE TYPE CONVERSION
!        GETREPP  - GET REPORT PARAMETERS FROM BUFR,
!        OBSDTTM  - FIND OUT CMA DATE/TIME
!        CHAR2INT - CHARACTER TO INTEGER CONVERSION
!        SYNOPOUT - PROCESS SYNOP REPORTS
!        AIREPOUT - PROCESS AIREP REPORTS
!        DRIBUOUT - PROCESS DRIBU REPORTS
!        SATOBOUT - PROCESS SATOB REPORTS
!        TEMPOUT  - PROCESS TEMP REPORTS
!        PILOTOUT - PROCESS PILOT REPORTS
!        HRTOVOUT - PROCESS HIGH RES. TOVS
!        HRATOVOUT- PROCESS HIGH RES. ATOVS
!        TOSAOUT  - PROCESS SATEM/TOVS REPORTS
!        PAOBSOUT - PROCESS PAOB REPORTS
!        SCATSOUT - PROCESS SCAT. REPORTS
!        CMOCTMAP - MAP CMA OBS./CODE TYPES
!        BUOCTMAP - MAP BUFR OBS./CODE TYPES
!        ENCBUFR  - ENCODE BUFR REPORT
!        ADDBUFRR - ADD BUFR REPORT
!        RETBUFR  - RETRIEVE BUFR REPORT
!        RETCMA   - RETRIEVE CMA REPORT
!        ENDRUN   - ABORT

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXCRL   ,LICMAMER
      USE YOMGLP   , ONLY : NOCMA    ,NOBF
      USE YOMFDBAC , ONLY : LFDBKPR  ,LFEEDTPR ,LFEEDTP  ,LFEEDRA  ,
     &            LSINGFBF ,LBUFRCOM ,
     &            LFDBKMUP ,LFDBKOCC ,LFDBKDTC ,LFDBKPOC ,LFDBKSIC
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXGRBUL ,
     &            NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPDREP   ,NPCVALS  ,
     &            NPPLELM  ,NPPLPKT  ,NPPLPFM  ,
     &            NBUFCELM ,NBUFCPKT ,NBUFCPFM ,
     &            NBUFRED  ,LBUFRFC  ,LIBUFMER ,
     &            LOBUFMER ,NPBUFRE  ,LBFCFAIL
      USE COMSUP   , ONLY : NSP005   ,NSP006
      USE COMSEC0  , ONLY : NS0003
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,
     &            NCMSID   ,NCMSID2  ,NCMSID3  ,NCMSID4  ,NCMSID5  ,
     &            NCMSID6  ,NCMSID7  ,NCMSID8  ,NCMLAT   ,NCMLON   ,
     &            NCDTBP   ,NCDTOC
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NGTHRB   ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,
     &            NSCATT   ,NRARAD
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,
     &            NBLSSTH2 ,NBLSSTAS ,NBLSSTH3 ,
     &            NBOTERS1 ,NBERST01 ,NBERST02 ,NBERST03 ,
     &            NBOTSATS ,NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,
     &                      NBSSTHT5 ,NBSSSTTR ,
     &           NBOTSSUR  ,NBOTUPAS ,NBOTAIRE ,NBOTSATO ,NBOTPAOB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,RMDI     ,EPSMAC
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRBUFR ,NBURAN1  ,NBURAN2  ,
     &            NSKIPBR  ,LODEBEN
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,
     &            CSCATIO  ,CSSMIIO  ,CA1BUIO  ,CA2BUIO  ,CTEMPBF  ,
     &            CBUGRE
      USE YOMIOD   , ONLY : NOUT     ,NCONVIO  ,NTOVSIO  ,NATOVIO  ,
     &            NSCATIO  ,NSSMIIO  ,NA1BUIO  ,NA2BUIO  ,NTEMPBF  ,
     &            NBUGRE   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES (NPELEM )
     & ,CDPLNAM(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS (NPELEM )
     & ,CDPLUNI(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS  (NPCVALS)
     & ,CDPLVAL(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*8
     & CLPLID  (        NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      REAL
     & PBUFI   (NPBFLI  )  ,  ZBUFO   (NPBFLI  )

     & ,PVALUES (NPVALS  )  ,  ZVALUES (NPVALS  )

     & ,ZSUP    (NPSUP   )  ,  ZSEC0   (NPSEC0  ) , ZSEC1 (NPSEC1)
     & ,ZSEC2   (NPSEC2  )  ,  ZSEC3   (NPSEC3  ) , ZSEC4 (NPSEC4)
     & ,ZKEY    (NPKEY   )

     & ,ZTDLST  (NPELEM  )  ,  ZTDEXP  (NPELEM)

     & ,ZDATA   (NPDREP  )

     & ,PREPORT (NMXCRL  )

     & ,PIGLOCMA(NMXGRCML)

     & ,PIGLOBUF(NMXGRBUL)  ,  POGLOBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      REAL
     & PPLVAL  (NPVALS,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFI   (NPBFLI         ) , IBUFO  (NPBFLI)

     & ,KSUP    (NPSUP          ) , KSEC0  (NPSEC0) , KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2         ) , KSEC3  (NPSEC3) , KSEC4 (NPSEC4)
     & ,KKEY    (NPKEY          )

     & ,ISUP    (NPSUP          ) , ISEC0  (NPSEC0) , ISEC1 (NPSEC1)
     & ,ISEC2   (NPSEC2         ) , ISEC3  (NPSEC3) , ISEC4 (NPSEC4)
     & ,IKEY    (NPKEY          )

     & ,ITDLST  (NPELEM         ) , ITDEXP (NPELEM)
     & ,KTDLST  (NPELEM         ) , KTDEXP (NPELEM)

     & ,IDATA   (NPDREP       )

     & ,KREPORT (NMXCRL         )

     & ,KBUPROR (NMXBST ,NMXBOT ) , KBUREPE (NMXBST ,NMXBOT )
     & ,KBUREPR (NMXBST ,NMXBOT )

     & ,KCMPROR (NMXOCT ,NMXOTP ) , KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP )

     & ,KIGLOCMA(NMXGICML       )

     & ,KIGLOBUF(NMXGIBUL       ) , KOGLOBUF(NMXGIBUL       )

     & ,KIBUFMEL(NMXBR          ) , KOBUFMEL(NMXBR          )

     & ,ICMSTID (              8) , IBUSTID (              8)

!-----------------------------------------------------------------------

      INTEGER
     & KPLSUP  (NPSUP ,NPPLPFM ,NOBF),KPLSEC0(NPSEC0,NPPLPFM ,NOBF)
     & ,KPLSEC1 (NPSEC1,NPPLPFM ,NOBF),KPLSEC2(NPSEC2,NPPLPFM ,NOBF)
     & ,KPLSEC3 (NPSEC3,NPPLPFM ,NOBF),KPLSEC4(NPSEC4,NPPLPFM ,NOBF)
     & ,KPLKEY  (NPKEY ,NPPLPFM ,NOBF)

      INTEGER
     & KPLTDLEN (       NPPLPFM ,NOBF),KPLTDEXL (       NPPLPFM ,NOBF)
     & ,KPLTDLST (NPELEM,NPPLPFM ,NOBF),KPLTDEXP (NPELEM,NPPLPFM ,NOBF)

     & ,KPLPAKET (NPPLPFM ,NOBF),KPLTYP (NPPLPFM ,NOBF)
     & ,KPLSTP   (NPPLPFM ,NOBF)

      INTEGER
     & IPLNOELN(NPPLPFM,NOBF)

     & ,IPFMNUM (        NOBF)

!-----------------------------------------------------------------------

#include "stmfun.h"

!*       0.             PRESET
!                       ------


!*          0.0         CMA/BUFR MESSAGES TO BE PROCESSED

      WRITE(NOUT,'(''0SUBROUTINE SCANCMA'')')
      LLTAKEN = .FALSE.
      IPASSTO = 0
      IPASSATO= 0
      DO JOBF= 1 , NOBF
        IPFMNUM (JOBF)     =  0
        DO JPL = 1 , NPPLPFM
          CLPLID  (JPL,JOBF) = '        '
          KPLPAKET(JPL,JOBF) =  0
          KPLTYP  (JPL,JOBF) = -1
          KPLSTP  (JPL,JOBF) = -1
          IPLNOELN(JPL,JOBF) =  0
        ENDDO
      ENDDO

!*          0.1         CMA/BUFR MESSAGES TO BE PROCESSED

      IF(LICMAMER)                     THEN
        WRITE(NOUT,'('' INPUT CMA REPORTS IN MEMORY'')')
        WRITE(NOUT,'('' LEN. OF CMA ARRAY  :'',I10)') KICMAARL
        WRITE(NOUT,'('' CURRENT CMA POINTER:'',I10)') KIGLCMAP
        WRITE(NOUT,'('' NO. OF CMA REPORTS :'',I10)') KNOICMAM
        WRITE(NOUT,'('' CMA REPORTs NOS. TO PROCESS'',
     &   '' FROM:'',I10,'' TO:'',I10)') KCMRUQNF,KCMRUQNT
      ENDIF

      IF(LIBUFMER)                     THEN
        WRITE(NOUT,'('' INPUT BUFR MESSAGES IN MEMORY'')')
        WRITE(NOUT,'('' LEN. OF BUFR ARRAY  :'',I10)') KIBUFARL
        WRITE(NOUT,'('' CURRENT BUFR POINTER:'',I10)') KIGLBUFP
        WRITE(NOUT,'('' NO. OF BUFR MESSAGES:'',I10)') KNOIBUFM
        WRITE(NOUT,'('' BUFR MESSAGEs NOS. TO PROCESS'',
     &   '' FROM:'',I10,'' TO:'',I10)') KBURUQNF,KBURUQNT
      ENDIF

      IF(LOBUFMER)                     THEN
        WRITE(NOUT,'('' OUTPUT BUFR MESSAGES IN MEMORY'')')
        WRITE(NOUT,'('' LEN. OF BUFR ARRAY  :'',I10)') KOBUFARL
        WRITE(NOUT,'('' CURRENT BUFR POINTER:'',I10)') KOGLBUFP
        WRITE(NOUT,'('' NO. OF BUFR MESSAGES:'',I10)') KNOOBUFM
      ENDIF

!*          0.2         PRESET:
!                       1. ITDLENI = LEN. OF UNEXPANDED BUFR DESCRIPTOR
!                       2. ITDEXLI = LEN. OF EXPANDED BUFR DESCRIPTOR

      ITDLENI = NPELEM
      ITDEXLI = NPELEM

!*          0.3         PRESET:
!                       1. INEXTCML = LOCAL NEXT CMA REPORT NO.
!                       2. INEXTCMI = INPUT NEXT CMA REPORT NO.
!                       3. INEXTBML = LOCAL NEXT BUFR REPORT NO.
!                       4. INEXTBMI = LOCAL NEXT BUFR REPORT NO.

      INEXTCML= 1
      INEXTCMI= INEXTCML
      IF(LICMAMER)                     THEN
        INEXTCMI= KCMRUQNF
      ENDIF

      INEXTBML= 1
      INEXTBMI= INEXTBML
      IF(LIBUFMER)                     THEN
        INEXTBMI= KBURUQNF
      ENDIF

!*          0.4         PRESET:
!                       1. I/O REQUEST TYPE
!                       2. FILE NAME
!                       3. FILE TYPE
!                       4. UNIT NO.
!                       5. UNIT NAME

      IORQTYP  = NIORQTYP(21)
      CLFILEN  = 'BUFR'  
      IFILETYP = NFILETYP( 3)

!*          0.5         POSITION CHECK TOLERANCE

      ITOL     = 1

!*          0.6         LOOP OVER TIME SLOTS

      DO JSLOT = 1 , NOCMA
        ISLOTIN  = JSLOT
        LLCMAEND = .FALSE.
        LLBUFEND = .FALSE.
!*
!-----------------------------------------------------------------------

!        1.             READ CMA/BUFR REPORT IN
!                       -----------------------

 1      CONTINUE

!*          1.0         PRESET BUFR REPORT ARRAYS

        DO J0 = 1 , NPBFLI
          KBUFI(J0) = 0
          IBUFO(J0) = 0
        ENDDO

!*          1.1         LOOP OVER BUFR FILES/MEMORY ARRAY


!*          1.2         GET NEXT CMA/BUFR MESSAGE


!*          1.2.1       CHECK IF PASSED LAST REPORT (ONLY FOR INPUT
!                       CMA/BUFR MEMORY RESIDENT OPTIONS)

        IF(LICMAMER)                     THEN
          IF(INEXTCMI.GT.KCMRUQNT)          THEN
            GO TO 6
          ENDIF
        ENDIF

        IF(LIBUFMER)                     THEN
          IF(INEXTBMI.GT.KBURUQNT)          THEN
            GO TO 6
          ENDIF
        ENDIF

!*          1.2.2       GET NEXT CMA REPORT

        ICMALEN = NMXCRL
        CALL GETICMAR(ISLOTIN ,
     &   PREPORT ,KREPORT ,ICMALEN ,
     &   PIGLOCMA,KIGLOCMA,KIGLCMAP,KICMAARL,
     &   LLCMAEND                            )

!*          1.2.2.0     FIND OUT STATION ID.

        ICMSTID( 1)  = KREPORT(NCMSID )
        ICMSTID( 2)  = KREPORT(NCMSID2)
        ICMSTID( 3)  = KREPORT(NCMSID3)
        ICMSTID( 4)  = KREPORT(NCMSID4)
        ICMSTID( 5)  = KREPORT(NCMSID5)
        ICMSTID( 6)  = KREPORT(NCMSID6)
        ICMSTID( 7)  = KREPORT(NCMSID7)
        ICMSTID( 8)  = KREPORT(NCMSID8)
        CLCMSTID     = '        '
        CALL INT2CHAR(CLCMSTID,ICMSTID,1,8,8)

!*          1.2.2.1     CHECK IF EOF/END OF ARRAY

        IF(LLCMAEND)                        GO TO 6

!*          1.2.2.2     CHECK IF SIM. OBS.

        LLSIMUL = .FALSE.
        IF(CLCMSTID.EQ.'SIM     ')       THEN
          LLSIMUL = .TRUE.
        ENDIF

!*          1.2.3       GET NEXT BUFR REPORT

        IBUFIL      = 0
        LLFILE      = .TRUE.
        IPASS       = 8
        IF(LLSIMUL)                         GO TO 130
        CALL GETIBUFR(PBUFI   ,KBUFI   ,IBUFIL    ,
     &   PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,
     &   KIBUFMEL,KNOIBUFM,INEXTBML,
     &   ISLOTIN ,IPASS   ,LLFILE  ,LLBUFEND )  

!*          1.2.3.1     IF EOF/END OF ARRAY

        IF(LLBUFEND)                        GO TO 6

!*          1.2.3.2     CHECK FOR RANGE OF BUFR MESSAGES TO BE
!                       WRITTEN OUT

        IF(INEXTBMI.GE.NBURAN1.AND.
     &   INEXTBMI.LE.NBURAN2     )       THEN
          ILENIN     = IBUFIL 
          ILENOUT    = ILENIN
          IBGRUNT    = 0
          CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,NBUGRE,CBUGRE,
     &     KBUFI  ,ILENIN,ILENOUT,IBGRUNT)
!    1              PBUFI  ,ILENIN,ILENOUT,IBGRUNT)
          IF(IBGRUNT.NE.-1)                 THEN
            WRITE(NOUT,'('' WARNING IN SUBROUTINE SCANCMA '')')
            WRITE(NOUT,'('' IO PROBLEM ON DEBUGGING (FOR RANGE)'',
     &                   '' FILE'')')
            WRITE(NOUT,'('' UNIT NAME  :'',A)')   CBUGRE
            WRITE(NOUT,'('' UNIT NO.   :'',I10)') NBUGRE
            WRITE(NOUT,'('' UNIT STATUS:'',I10)') IBGRUNT
          ENDIF
        ENDIF

!*          1.2.4       CHECK IF CMA/BUFR REPORT TO BE SKIPPED

        IC = 0
 1241   CONTINUE
        IC = IC + 1
        IF(IC.GT.JPMXSRLL)                           GO TO 130
        IF(NSKIPBR(IC).NE.0)         THEN
          IF(INEXTBMI.EQ.NSKIPBR(IC).OR.
     &     INEXTCMI.EQ.NSKIPBR(IC)    )   THEN
            WRITE(NOUT,'(''0SUBROUTINE SCANCMA '')')
            WRITE(NOUT,'('' BUFR MESSAGE NO.: '',I10,
     &                   '' SKIPPED'')')             INEXTBMI
            WRITE(NOUT,'('' CMA REPORT NO. : '',I10,
     &                   '' SKIPPED'')')             INEXTCMI
            GO TO 5
          ELSE
            GO TO 1241
          ENDIF
        ENDIF

!*          1.3         PULL RELEVANT PARAMETERS OUT OF CMA REPORT

 130    CONTINUE

!*          1.3.1       OBS./CODE TYPE, LAT/LON, DATE/TIME

        ICOTYP = KREPORT(NCMOTP)
        ICCTYP = IBITS(KREPORT(NCMOCH),NCDTBP,       NCDTOC )
        CALL CMOCTMAP('CODETOSQ',NOUT,ICOTYP,ICCTYP,ICOTSQNO,ICCTSQNO)

        ZLAT         = PREPORT(NCMLAT)*RDEGREE
        ZLON         = PREPORT(NCMLON)*RDEGREE

        IDATE        = KREPORT(NCMDAT )
        ITIME        = KREPORT(NCMETM )

!*          1.3.2       UPDATE COUNTER

        KCMPROR(ICCTSQNO,ICOTSQNO) = KCMPROR(ICCTSQNO,ICOTSQNO) + 1

!*          1.3.3       IF SIM. OBS. GO FOR NEXT

        IF(LLSIMUL)                         GO TO 5

!*          1.4         DECODE BUFR SECTIONS 0,1 AND 2 AND PULL
!                       RELEVANT PARAMETERS OUT

        IERR   = 0
        LLFAIL = .TRUE.
        CALL EXPBUFSC(INEXTBMI,KBUFI  ,PBUFI  ,IBUFIL ,
     &   KSUP,KSEC0,KSEC1,KSEC2,
     &   LLFAIL,IERR                     )

!*          1.4.1       CHECK BUFR EDITION

        DO JBE = 1 , NPBUFRE
          IF(KSEC0(NS0003).EQ.NBUFRED(JBE))            THEN
            GO TO 142
          ENDIF
        ENDDO

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCANCMA '')')
        WRITE(NOUT,'('' NOT EXPECTED BUFR EDITION'')')
        WRITE(NOUT,'('' FOUND BUFR EDITION   :'',I3)') KSEC0(NS0003)
        CALL ENDRUN

!*          1.4.2       GET BUFR OBS./CODE TYPE

 142    CONTINUE
        IBOTYP = KSEC1   (NS1006)
        IBSTYP = KSEC1   (NS1007)
        CALL BUOCTMAP(NOUT,
     &   'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)

!*          1.4.3       BUFR ARRAYS DIMENSIONS

        IDIM2  = KSUP    (NSP006)
        IDIM1  = NPVALS/IDIM2

!*          1.4.4       UPDATE COUNTERS

        KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) + 1

!*          1.5         CHECK IF OBS./CODE/AREA WANTED

        LLREMOVE = .FALSE.
        CALL REPSEL(LLREMOVE,ICOTYP ,ICCTYP ,ZLAT,ZLON)
        IF(LLREMOVE)                                     GO TO 5

!*          1.6         EXPAND BUFR AND TEST FOR EXPECTED FORMAT


!*          1.6.1       EXPAND BUFR

        LLWDEBUG = .TRUE.
        CALL EXPBUFR(KBUFI,PBUFI,IBUFIL,LLWDEBUG,INEXTBMI,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &   KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)

!*          1.6.2       TEST FOR EXPECTED FORMAT AND POSSIBLE
!                       SUB-TYPE CHANGE

        LLSWAPST = .FALSE.
        LLBUFRFC = LBUFRFC
        LLPRINT  = .TRUE.

!*          1.6.2.1     SPECIAL CASE FOR LAND SURFACE OBS.

        IF(IBOTYP.EQ.NBOTLSUR)          THEN
          IF(IBSTYP .EQ.NBLSSTSY.OR.
     &      IBSTYP .EQ.NBLSSTSA.OR.
     &      IBSTYP .EQ.NBLSSTAS    )          THEN
            LLBUFRFC = .TRUE.
            LLPRINT  = .FALSE.
          ENDIF
        ENDIF

!*          1.6.2.2     FORMAT TEST

 1622   CONTINUE
        IF(.NOT.LLBUFRFC)                                   GO TO 170
        LLFAIL  = .FALSE.
        CALL BUFRFOT(IBOTYP ,IBSTYP ,IBOTSQNO,IBSTSQNO,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &   IDIM1,IDIM2,
     &   KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &   CDNAMES,CDUNITS,CDVALS,PVALUES,
     &   LLFAIL,LLPRINT                              )

!*          1.6.2.2.1   FORMAT TEST FAILED, BUT LAND SURFACE OBS.
!                       TRY CHANGING SUB-TYPE

        IF(LLFAIL)     THEN
          IF(LLSWAPST)        THEN
            WRITE(NOUT,'(''0SCANCMA; BUFR SUBTYPE CHANGE'',
     &                   '' DID NOT HELP'')')
            IF(LBFCFAIL)        THEN
              CALL ENDRUN
            ENDIF
          ENDIF

!*          1.6.2.2.2   CHANGE SUB-TYPE

          IF(IBOTYP.EQ.NBOTLSUR)          THEN
             IF(IBSTYP .EQ.NBLSSTSY)          THEN
               IBSTYP  = NBLSSTH1
             ELSEIF(IBSTYP .EQ.NBLSSTSA)     THEN
               IBSTYP  = NBLSSTH2
             ELSEIF(IBSTYP .EQ.NBLSSTAS)     THEN
               IBSTYP  = NBLSSTH3
             ELSE
               IF(LBFCFAIL)        THEN
                 CALL ENDRUN
               ENDIF
             ENDIF
             CALL BUOCTMAP(NOUT,
     &        'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO )
             LLSWAPST = .TRUE.
             LLPRINT  = .TRUE.
             GO TO 1622
          ELSE
            IF(LBFCFAIL)        THEN
              CALL ENDRUN
            ENDIF
          ENDIF
        ENDIF

!*          1.7         CROSS-CHECK FEW PARAMETERS

 170    CONTINUE

!*          1.7.1       GET BUFR PARAMETERS FOR CHECKING

        IBUCOTYP = NMDI
        IBUCCTYP = NMDI
        CALL BUF2CMAT(IBOTYP,IBSTYP,IBUCOTYP,IBUCCTYP) 

        ZBULAT   = RMDI
        ZBULON   = RMDI
        IBUYEAR  = NMDI
        IBUMONTH = NMDI
        IBUDAY   = NMDI
        IBUHOUR  = NMDI
        IBUMIN   = NMDI
        IBUSEC   = NMDI
        CLBUSTID = '        '
        IN       = 1
        IDUMMY   = 0
        CALL GETREPP(IBOTYP  ,IBSTYP  ,IBOTSQNO,IBSTSQNO,
     &   IN,
     &   PVALUES ,CDVALS  ,IDIM1   ,IDIM2   ,
     &   IBUYEAR ,IBUMONTH,IBUDAY  ,IBUHOUR ,IBUMIN,IBUSEC,
     &   CLBUSTID,IDUMMY  ,
     &   ZBULAT  ,ZBULON  ,ZBUALT                          )
        IBUDATE = NMDI
        IBUTIME = NMDI
        CALL OBSDTTM(IBUYEAR,IBUMONTH,IBUDAY,IBUHOUR,IBUMIN,IBUSEC,
     &   IBUDATE,IBUTIME)
        CALL CHAR2INT(CLBUSTID,IBUSTID,1,8,8)

!*          1.7.2       CROSS-CHECK MATCHUP PARAMETERS

        IF(LFDBKMUP)       THEN

!*          1.7.2.1     CHECK OBS./CODE TYPE

          IF(LFDBKOCC)       THEN
            IF(IBUCOTYP.NE.ICOTYP.OR.
     &         IBUCCTYP.NE.ICCTYP    )       THEN
              WRITE(NOUT,'(''0SCANCMA; BUFR AND CMA OBS. OR CODE'',
     &         '' TYPES DIFFER'')')
              GO TO 1726
            ENDIF
          ENDIF

!*          1.7.2.2     CHECK DATE/TIME

          IF(LFDBKDTC)       THEN
            IF(IDATE .NE.IBUDATE.OR.
     &         ITIME .NE.IBUTIME    )         THEN
              WRITE(NOUT,'(''0SCANCMA; BUFR AND CMA DATE OR'',
     &         '' TIME DIFFER'')') 
              GO TO 1726 
            ENDIF
          ENDIF

!*          1.7.2.3     CHECK POSITION

          IF(LFDBKPOC)       THEN
            ILAT   = NINT(ZLAT*100000.)
            ILON   = NINT(ZLON*100000.)
            IBULAT = NINT(ZLAT*100000.)
            IBULON = NINT(ZLON*100000.)
            IF((IABS(ILAT  -IBULAT).GT.ITOL).OR.
     &         (IABS(ILON  -IBULON).GT.ITOL)    )       THEN
              WRITE(NOUT,'(''0SCANCMA; BUFR AND CMA POSITIONS'',
     &         '' DIFFER'')') 
              GO TO 1726 
            ENDIF
          ENDIF

!*          1.7.2.4     CHECK STATION ID.

          IF(LFDBKSIC)       THEN
            IF(ICMSTID( 1).NE.IBUSTID( 1).OR.
     &         ICMSTID( 2).NE.IBUSTID( 2).OR.
     &         ICMSTID( 3).NE.IBUSTID( 3).OR.
     &         ICMSTID( 4).NE.IBUSTID( 4).OR.
     &         ICMSTID( 5).NE.IBUSTID( 5).OR.
     &         ICMSTID( 6).NE.IBUSTID( 6).OR.
     &         ICMSTID( 7).NE.IBUSTID( 7).OR.
     &         ICMSTID( 8).NE.IBUSTID( 8)    )          THEN
              WRITE(NOUT,'(''0SCANCMA; BUFR AND CMA ST. ID.'',
     &         '' DIFFERS'')') 
              GO TO 1726 
            ENDIF
          ENDIF

!*          1.7.2.5     CHECK OK

          GO TO 2

!*          1.7.2.6     CHECK FAILED

 1726     CONTINUE
          WRITE(NOUT,'('' BUFR CMA OBS. TYPE:'',I10)')   IBUCOTYP
          WRITE(NOUT,'('' CMA OBS. TYPE     :'',I10)')   ICOTYP
          WRITE(NOUT,'('' BUFR CMA CODE TYPE:'',I10)')   IBUCCTYP
          WRITE(NOUT,'('' CMA CODE TYPE     :'',I10)')   ICCTYP
          WRITE(NOUT,'('' BUFR DATE         :'',I10)')   IBUDATE
          WRITE(NOUT,'('' CMA DATE          :'',I10)')   IDATE
          WRITE(NOUT,'('' BUFR TIME         :'',I10)')   IBUTIME
          WRITE(NOUT,'('' CMA TIME          :'',I10)')   ITIME
          WRITE(NOUT,'('' BUFR LAT.         :'',F9.2)')  ZBULAT
          WRITE(NOUT,'('' CMA LAT.          :'',F9.2)')  ZLAT
          WRITE(NOUT,'('' BUFR LON.         :'',F9.2)')  ZBULON
          WRITE(NOUT,'('' CMA LON.          :'',F9.2)')  ZLON
          WRITE(NOUT,'('' BUFR ST. ID.      :'',8(A1))')
     &     IBUSTID( 1),IBUSTID( 2),IBUSTID( 3),IBUSTID( 4)
     &     ,        IBUSTID( 5),IBUSTID( 6),IBUSTID( 7),IBUSTID( 8)
          WRITE(NOUT,'('' CMA ST. ID.       :'',8(A1))')
     &     ICMSTID( 1),ICMSTID( 2),ICMSTID( 3),ICMSTID( 4)
     &     ,        ICMSTID( 5),ICMSTID( 6),ICMSTID( 7),ICMSTID( 8)
          WRITE(NOUT,'('' CMA REPORT NO.    :'',I10)')   INEXTCMI
          WRITE(NOUT,'('' BUFR REPORT NO.   :'',I10)')   INEXTBMI
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        2.             SAVE INPUT BUFR DESCRIPTORS AND VALUES TO
!                       -----------------------------------------
!                       OUTPUT ARRAYS
!                       -------------

 2      CONTINUE

!*          2.1         OUTPUT BUFR DESCRIPTORS

        DO J=1,ITDLENI
          ITDLST (J) = KTDLST(J)
        ENDDO
        ITDLENO= ITDLENI

        DO J=1,ITDEXLI
          ITDEXP (J) = KTDEXP(J)
        ENDDO
        ITDEXLO= ITDEXLI

!*          2.2         OUTPUT BUFR VALUES

        DO J=1,KSUP(NSP005)
          ZVALUES(J) = PVALUES(J)
        ENDDO
        IVLENO = KSUP(NSP005)

!*          2.3         BUFR SECTIONS

        DO J=1,NPSUP
          ISUP   (J) = KSUP   (J)
        ENDDO

        DO J=1,NPSEC0
          ISEC0  (J) = KSEC0  (J)
        ENDDO

        DO J=1,NPSEC1
          ISEC1  (J) = KSEC1  (J)
        ENDDO

        DO J=1,NPSEC2
          ISEC2  (J) = KSEC2  (J)
        ENDDO

        DO J=1,NPSEC3
          ISEC3  (J) = KSEC3  (J)
        ENDDO

        DO J=1,NPSEC4
          ISEC4  (J) = KSEC4  (J)
        ENDDO

        DO J=1,NPKEY
          IKEY   (J) = KKEY   (J)
        ENDDO

!*          2.4         DELAYED DESCRIPTOR REPLICATION FACTORS

        DO J0=1,NPDREP
          IDATA(J0) = 0
        ENDDO
!*
!-----------------------------------------------------------------------

!        3.             BRANCH OFF ACCORDING TO CMA OBS./CODE TYPE
!                       ------------------------------------------


!*          3.0         PRESET

        LLTAKEN = .FALSE.
        ISLOTOUT= ISLOTIN
        CALL DT2BUTS(IBUDATE,IBUTIME,ISLOTOUT)
        IUNIT   = NTEMPBF(ISLOTOUT)
        CLUNIT  = CTEMPBF(ISLOTOUT)

!*          3.1         SYNOP

        IF(ICOTYP.EQ.NSYNOP)          THEN
          CALL SYNOPOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.2         AIREP

        ELSEIF(ICOTYP.EQ.NAIREP)     THEN
          CALL AIREPOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.3         SATOB

        ELSEIF(ICOTYP.EQ.NSATOB)     THEN
          CALL SATOBOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.4         DRIBU

        ELSEIF(ICOTYP.EQ.NDRIBU)     THEN
          CALL DRIBUOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.5         TEMP

        ELSEIF(ICOTYP.EQ.NTEMP )     THEN
          CALL TEMPOUT (LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.6         PILOTS

        ELSEIF(ICOTYP.EQ.NPILOT)     THEN
          CALL PILOTOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.7         SATEM (TOVS)

        ELSEIF(ICOTYP.EQ.NSATEM)     THEN

!*          3.7.1       HIGH RESOLUTION TOVS/RTOVS

          IF(ICCTYP.EQ.NGTHR2.OR.
     &     ICCTYP.EQ.NGTHR1    )      THEN

!*          3.7.1.1     THIC./PWC AND RAD. TO FORM ONE FEEDBACK REP.

            IF(LFEEDTPR)                  THEN
              CALL HRTOVOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
              IF(.NOT.LSINGFBF)             THEN
                IUNIT   = NTOVSIO(ISLOTOUT)
                CLUNIT  = CTOVSIO(ISLOTOUT)
              ENDIF

!*          3.7.1.2     THIC./PWC AND RAD. TO FORM TWO FEEDBACK REP.

            ELSEIF(LFEEDTP.AND.LFEEDRA)  THEN
              IPASSTO =  IPASSTO + 1
              IF(IPASSTO.EQ.1)              THEN  
                LFEEDRA = .FALSE.
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA1BUIO(ISLOTOUT)
                  CLUNIT  = CA1BUIO(ISLOTOUT)
                ENDIF
              ELSEIF(IPASSTO.EQ.2)         THEN
                LFEEDTP = .FALSE.
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA2BUIO(ISLOTOUT)
                  CLUNIT  = CA2BUIO(ISLOTOUT)
                ENDIF
              ENDIF
              CALL HRTOVOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
              IF(IPASSTO.EQ.1)              THEN  
                LFEEDRA = .TRUE.
              ELSEIF(IPASSTO.EQ.2)         THEN
                LFEEDTP = .TRUE.
              ENDIF

!*          3.7.1.3     EITHER THIC./PWC OR RAD. TO FORM FEEDBACK REP.

            ELSE
              CALL HRTOVOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
              IF(LFEEDTP)       THEN  
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA1BUIO(ISLOTOUT)
                  CLUNIT  = CA1BUIO(ISLOTOUT)
                ENDIF
              ELSEIF(LFEEDRA)  THEN
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA2BUIO(ISLOTOUT)
                  CLUNIT  = CA2BUIO(ISLOTOUT)
                ENDIF
              ELSE
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NTOVSIO(ISLOTOUT)
                  CLUNIT  = CTOVSIO(ISLOTOUT)
                ENDIF
              ENDIF
            ENDIF

!*          3.7.2       HIGH RESOLUTION ATOVS

          ELSEIF(ICCTYP.EQ.NGTHRB    )      THEN

!*          3.7.2.1     THIC./PWC AND RAD. TO FORM ONE FEEDBACK REP.

            IF(LFEEDTPR)                  THEN
              CALL RAD1COUT (LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
              IF(.NOT.LSINGFBF)             THEN
                IUNIT   = NATOVIO(ISLOTOUT)
                CLUNIT  = CATOVIO(ISLOTOUT)
              ENDIF

!*          3.7.2.2     THIC./PWC AND RAD. TO FORM TWO FEEDBACK REP.

            ELSEIF(LFEEDTP.AND.LFEEDRA)  THEN
              IPASSATO =  IPASSATO + 1
              IF(IPASSATO.EQ.1)              THEN  
                LFEEDRA = .FALSE.
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA1BUIO(ISLOTOUT)
                  CLUNIT  = CA1BUIO(ISLOTOUT)
                ENDIF
              ELSEIF(IPASSATO.EQ.2)         THEN
                LFEEDTP = .FALSE.
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA2BUIO(ISLOTOUT)
                  CLUNIT  = CA2BUIO(ISLOTOUT)
                ENDIF
              ENDIF
              CALL RAD1COUT (LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
              IF(IPASSATO.EQ.1)              THEN  
                LFEEDRA = .TRUE.
              ELSEIF(IPASSATO.EQ.2)         THEN
                LFEEDTP = .TRUE.
              ENDIF

!*          3.7.2.3     EITHER THIC./PWC OR RAD. TO FORM FEEDBACK REP.

            ELSE
              CALL RAD1COUT (LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
              IF(LFEEDTP)       THEN  
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA1BUIO(ISLOTOUT)
                  CLUNIT  = CA1BUIO(ISLOTOUT)
                ENDIF
              ELSEIF(LFEEDRA)  THEN
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NA2BUIO(ISLOTOUT)
                  CLUNIT  = CA2BUIO(ISLOTOUT)
                ENDIF
              ELSE
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NATOVIO(ISLOTOUT)
                  CLUNIT  = CATOVIO(ISLOTOUT)
                ENDIF
              ENDIF
            ENDIF

!*          3.7.3       STANDARD STEM/TOVS

          ELSEIF(ICCTYP.EQ.NSTMCD.OR.
     &     ICCTYP.EQ.NSTOVS    ) THEN
            IF(LFEEDTP)                   THEN
              CALL TOSAOUT (LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &         ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &         KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &         ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &         ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &         IDIM1,IDIM2,IVLENO,
     &         PREPORT,KREPORT                         )
            ENDIF
            IF(.NOT.LSINGFBF)             THEN
              IUNIT   = NCONVIO(ISLOTOUT)
              CLUNIT  = CCONVIO(ISLOTOUT)
            ENDIF

!*          3.7.4       SSMI/TRMM

          ELSEIF(ICCTYP.EQ.NSSMI )     THEN
            IF(IBOTYP.EQ.NBOTSATS.AND.IBSTYP.EQ.NBSSSTTR)   THEN
              CALL TRMMSOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &                      ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &                      KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &                      ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &                      ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &                      IDIM1,IDIM2,IVLENO,
     &                      PREPORT,KREPORT                          )
            ELSE
              CALL SSMISOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &                      ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &                      KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &                      ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &                      ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &                      IDIM1,IDIM2,IVLENO,
     &                      PREPORT,KREPORT                          )
            ENDIF
            IF(.NOT.LSINGFBF)             THEN
              IUNIT   = NSSMIIO(ISLOTOUT)
              CLUNIT  = CSSMIIO(ISLOTOUT)
            ENDIF
          ELSE
            WRITE(NOUT,'(''0SUBROUTINE SCANCMA'')')
            WRITE(NOUT,'('' FEEDBACK FOR CODE TYPE:'',I5,
     &                   '' NOT PREPARED YET'')') ICCTYP
          ENDIF

!*          3.8         PAOB

        ELSEIF(ICOTYP.EQ.NPAOB )     THEN
          CALL PAOBOUT (LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NCONVIO(ISLOTOUT)
            CLUNIT  = CCONVIO(ISLOTOUT)
          ENDIF

!*          3.9         ERS-1

        ELSEIF(ICOTYP.EQ.NSCATT)     THEN
          CALL SCATSOUT(LLTAKEN,IBOTYP,IBSTYP,ICOTYP,ICCTYP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     KTDLST,ITDLENI,KTDEXP,ITDEXLI,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDATA,
     &     IDIM1,IDIM2,IVLENO,
     &     PREPORT,KREPORT                          )
          IF(.NOT.LSINGFBF)             THEN
            IUNIT   = NSCATIO(ISLOTOUT)
            CLUNIT  = CSCATIO(ISLOTOUT)
          ENDIF

!*          3.10        RAW RADIANCES

        ELSEIF(ICOTYP.EQ.NRARAD)     THEN
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF BUFR FEEDBACK REPORT
!                       -------------------------------

        IF(.NOT.LLTAKEN)      THEN
          IF(ICCTYP.EQ.NGTHR2.OR.
     &     ICCTYP.EQ.NGTHR1    )      THEN
            IF(IPASSTO.GE.1)      THEN
              IF(IPASSTO.EQ.1)      THEN
                GO TO 2  
              ELSEIF(IPASSTO.EQ.2) THEN
                IPASSTO = 0
                GO TO 5  
              ELSE
                WRITE(NOUT,'(''0SCANCMA; UNEXPANDED TOVS'',
     &           '' PASS NO.:'',I5)') IPASSTO
                CALL ENDRUN
              ENDIF  
            ELSE
              GO TO 5
            ENDIF
          ELSEIF(ICCTYP.EQ.NGTHRB    ) THEN
            IF(IPASSATO.GE.1)      THEN
              IF(IPASSATO.EQ.1)      THEN
                GO TO 2  
              ELSEIF(IPASSATO.EQ.2) THEN
                IPASSATO = 0
                GO TO 5  
              ELSE
                WRITE(NOUT,'(''0SCANCMA; UNEXPANDED ATOVS'',
     &           '' PASS NO.:'',I5)') IPASSATO
                CALL ENDRUN
              ENDIF  
            ELSE
              GO TO 5
            ENDIF
          ENDIF
        ENDIF

!*          4.1         ENCODE OUTPUT BUFR REPORT


!*          4.1.1       CONVERT CMA MISSING DATA INDICATORS TO THE
!                       BUFR VALUE

!OCL SCALAR
        DO J=KSUP(NSP005)+1,IVLENO
          IF(ZVALUES(J).EQ.RMDI) THEN
            ZVALUES(J)=RMDB
          ENDIF
        ENDDO

!*          4.1.2       SEE IF PRINT ASKED

        IF(LFDBKPR)                THEN
          WRITE(NOUT,'('' LIST OF UNEXPANDED DESCRIPTOR FOLLOWS:'')')
          DO JPR=1,ITDLENO
            WRITE(NOUT,'('' SEQ. NO.= '',I5,'' DESCRIPTOR= '',I10)')
     &       JPR,ITDLST(JPR)
          ENDDO
          WRITE(NOUT,'('' LIST OF VALUES FOLLOWS:'')')
          DO JPR=1,IVLENO
            WRITE(NOUT,'('' SEQ. NO.= '',I5,'' VALUE= '',F15.5)')
     &       JPR,ZVALUES(JPR)
          ENDDO
        ENDIF

!*          4.1.3       ENCODE IT

        LLENSING = .FALSE.
        LLENCOMP = .FALSE.
        INOREPS  = 1
        IBUFOL   = NPBFLI
        IPLPAKET = 0
        IPPLELM  = 0
        IPPLPFM  = 0

!*          4.1.3.1     BUFR COMPRESSSION

        IF(LBUFRCOM.AND.NBUFCPKT(IBSTYP).GT.1)       THEN
          IPLPAKET  = NBUFCPKT(IBSTYP)
          IPPLELM   = NBUFCELM(IBSTYP)
          IPPLPFM   = NBUFCPFM(IBSTYP)

!*          4.1.3.1.9   COMPRESSS IT

          CALL PREPLCOM(CLBUSTID,IBOTYP,IBOTSQNO,IBSTYP,IBSTSQNO,
     &     INEXTBML,1,ISLOTOUT,
     &     IPPLPFM,IPPLELM,
     &     NPPLPFM,NPPLELM,IPLPAKET,NOBF,
     &     CLPLID,KPLTYP,KPLSTP,KPLPAKET,IPFMNUM ,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     CDNAMES,CDUNITS,CDVALS,ZVALUES,IVLENO,
     &     KPLSUP ,KPLSEC0,KPLSEC1,KPLSEC2,
     &     KPLSEC3,KPLSEC4,KPLKEY,
     &     KPLTDLST,KPLTDLEN,KPLTDEXP,KPLTDEXL,
     &     CDPLNAM,CDPLUNI,CDPLVAL,PPLVAL,IPLNOELN,
     &     IBUFO,IBUFOL,INOREPS,LLENCOMP)
          GO TO 420
        ENDIF

!*          4.1.3.2     ENCODE IT AS A SINGLE BUFR REPORT

        LLDEBUG = LODEBEN
        IDIM1   = IVLENO
        IDIM2   = IVLENO
        CALL ENCBUFR(INEXTBML,1,LLDEBUG,
     &               IBUFO,ZBUFO,IBUFOL,IDATA,ZDATA,
     &               ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &               ZSUP,ZSEC0,ZSEC1,ZSEC2,ZSEC3,ZSEC4,ZKEY,
     &               ITDLST,ZTDLST,ITDLENO,
     &               ITDEXP,ZTDEXP,ITDEXLO,
     &               ZVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)
        LLENSING = .TRUE.

!*          4.2         ADD OR WRITE OUT BUFR FEEDBACK REPORT

 420    CONTINUE
        IF(LLENSING.OR.LLENCOMP)    THEN
          CALL ADDBUFRR(ZBUFO   ,IBUFO   ,IBUFOL ,
     &     ISLOTOUT,IUNIT   ,CLUNIT ,
     &     POGLOBUF,KOGLOBUF,KOGLBUFP,
     &     KOBUFMEL,KOBUFARL,KNOOBUFM)
        ENDIF

!*          4.3         STATISTICS


!*          4.3.1       ACCUMULATION ARRAYS AND COUNTERS

        KCMREPE(ICCTSQNO,ICOTSQNO) = KCMREPE(ICCTSQNO,ICOTSQNO) + 1
        IF(LLENSING)      THEN
          KBUREPE(IBSTSQNO,IBOTSQNO) = KBUREPE(IBSTSQNO,IBOTSQNO) +
     &     1
        ELSEIF(LLENCOMP) THEN
          KBUREPE(IBSTSQNO,IBOTSQNO) = KBUREPE(IBSTSQNO,IBOTSQNO) +
     &     INOREPS
        ENDIF

!*          4.4         REPORT PRINT OUT


!*          4.4.1       IS THIS BUFR FEEDBACK REPORT TO BE PRINTED OUT

        IF(LOPRBUFR.AND.(LLENSING.OR.LLENCOMP))      THEN
          IERR   = 0
          LLFAIL = .TRUE.
          CALL EXPBUFSC(INEXTBML,IBUFO,ZBUFO,IBUFOL,
     &     ISUP,ISEC0,ISEC1,ISEC2,
     &     LLFAIL,IERR                )
          IDIM2    = ISUP    (NSP006)
          IDIM1    = NPVALS/IDIM2
          ITDLEN   = NPELEM
          ITDEXL   = NPELEM
          LLWDEBUG = .TRUE.
          CALL EXPBUFR(IBUFO,ZBUFO,IBUFOL,LLWDEBUG,INEXTBML,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &     ITDLST,ITDLEN,ITDEXP,ITDEXL,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)
          ISTART = 1
          IEND   = 1
          IF(LLENCOMP)       THEN
            IEND   = INOREPS
          ENDIF
          CALL RETBUFR(ISTART,IEND,
     &     KBUREPR,IBUFO  ,ZBUFO  ,IBUFOL,
     &     IBOTYP ,IBSTYP ,INEXTBML,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &     ITDLST,ITDLEN,ITDEXP,ITDEXL,
     &     ZVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)
        ENDIF

!*          4.4.2       IS THIS CMA REPORT TO BE PRINTED OUT

        IF(LOPRCMA )            THEN
          CALL RETCMA(KREPORT,PREPORT,ICMALEN,KCMREPR)
        ENDIF

!*          4.5         IF TOVS, SEE FOR NEXT PASS

        IF(ICCTYP.EQ.NGTHR2.OR.
     &   ICCTYP.EQ.NGTHR1    )      THEN
          IF(IPASSTO.GE.1)        THEN
            IF(IPASSTO.EQ.1)        THEN
              GO TO 2
            ELSEIF(IPASSTO.EQ.2)   THEN
              IPASSTO = 0
            ELSE
              WRITE(NOUT,'(''0SCANCMA; UNEXPANDED TOVS'',
     &         '' PASS NO.:'',I5)') IPASSTO
              CALL ENDRUN
            ENDIF
          ENDIF
        ELSEIF(ICCTYP.EQ.NGTHRB   )  THEN
          IF(IPASSATO.GE.1)        THEN
            IF(IPASSATO.EQ.1)        THEN
              GO TO 2
            ELSEIF(IPASSATO.EQ.2)   THEN
              IPASSATO = 0
            ELSE
              WRITE(NOUT,'(''0SCANCMA; UNEXPANDED ATOVS'',
     &         '' PASS NO.:'',I5)') IPASSATO
              CALL ENDRUN
            ENDIF
          ENDIF
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.             GO FOR NEXT REPORT
!                       ------------------

 5      CONTINUE
        INEXTCML  = INEXTCML + 1
        INEXTCMI  = INEXTCMI + 1
        IF(.NOT.LLSIMUL)             THEN
          INEXTBML  = INEXTBML + 1
          INEXTBMI  = INEXTBMI + 1
        ENDIF
        GO TO 1
!*
!-----------------------------------------------------------------------

!        6.             GO FOR NEXT FILE
!                       ----------------

    6   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        7.             IF BUFR COMPRESSION ON, SEE IF ANYTHIG LEFT
!                       -------------------------------------------

      IF(LBUFRCOM)      THEN

!*          7.0         LOOP OVER TIME SLOTS

        DO JOBF = 1 , NOBF
          ISLOTOUT = JOBF

!*          7.1         CHECK FOR NON EMPTY PACKETS

          DO JCP = 1 , NPPLPFM
            IF(KPLPAKET(JCP,ISLOTOUT).NE.0)     THEN
              INOREPS = KPLPAKET(JCP,ISLOTOUT)
              IBOTYP = KPLSEC1(NS1006,   JCP,ISLOTOUT)
              IBSTYP = KPLSEC1(NS1007,   JCP,ISLOTOUT)
              CALL BUOCTMAP(NOUT,
     &         'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)
              CALL BUF2CMAT(IBOTYP ,IBSTYP  ,ICOTYP ,ICCTYP )

!*          7.1.0       BASIC OUTPUT UNIT, PACKET SIZE

              IUNIT    = NTEMPBF (ISLOTOUT)
              CLUNIT   = CTEMPBF (ISLOTOUT)
              IPTFPACK = NBUFCPKT(  IBSTYP)
              IPPLPFM  = NBUFCPFM(  IBSTYP)
              IPPLELM  = NBUFCELM(  IBSTYP)

!*          7.1.1       OUTPUT UNIT, PACKET SIZE


!*          7.1.1.0     CONVENTIONAL OBS.

              IF(IBOTYP.EQ.NBOTLSUR.OR.
     &           IBOTYP.EQ.NBOTSSUR.OR.
     &           IBOTYP.EQ.NBOTUPAS.OR.
     &           IBOTYP.EQ.NBOTAIRE.OR.
     &           IBOTYP.EQ.NBOTSATO.OR.
     &           IBOTYP.EQ.NBOTPAOB    ) THEN
                IF(.NOT.LSINGFBF)             THEN
                  IUNIT   = NCONVIO(ISLOTOUT)
                  CLUNIT  = CCONVIO(ISLOTOUT)
                ENDIF

!*          7.1.1.1     SAT. SOUNDINGS

              ELSE IF(IBOTYP.EQ.NBOTSATS) THEN

!*          7.1.1.1.1   TOVS/RTOVS

                IF(IBSTYP.EQ.NBSSTHT1.OR.
     &             IBSTYP.EQ.NBSSTHT2.OR.
     &             IBSTYP.EQ.NBSSTHT3    ) THEN
                  IF(.NOT.LSINGFBF)          THEN
                    IUNIT   = NTOVSIO(ISLOTOUT)
                    CLUNIT  = CTOVSIO(ISLOTOUT)
                  ENDIF

!*          7.1.1.1.2   ATOVS

                ELSE IF(IBSTYP.EQ.NBSSTHT4.OR.
     &                  IBSTYP.EQ.NBSSTHT5    ) THEN
                  IF(.NOT.LSINGFBF)               THEN
                    IUNIT   = NATOVIO(ISLOTOUT)
                    CLUNIT  = CATOVIO(ISLOTOUT)
                  ENDIF

!*          7.1.1.1.3   TRMM
                ELSE IF(IBSTYP.EQ.NBSSSTTR)     THEN
                  IF(.NOT.LSINGFBF)               THEN
                    IUNIT   = NSSMIIO(ISLOTOUT)
                    CLUNIT  = CSSMIIO(ISLOTOUT)
                  ENDIF

!*          7.1.1.1.4   CONVENTIONAL

                ELSE
                  IF(.NOT.LSINGFBF)             THEN
                    IUNIT   = NCONVIO(ISLOTOUT)
                    CLUNIT  = CCONVIO(ISLOTOUT)
                  ENDIF
                ENDIF

!*          7.1.1.2     SCAT.

              ELSE IF(IBOTYP.EQ.NBOTERS1)  THEN

!*          7.1.1.2.1   ERS

                IF(IBSTYP.EQ.NBERST01.OR.
     &             IBSTYP.EQ.NBERST02    )   THEN
                  IF(.NOT.LSINGFBF)             THEN
                    IUNIT   = NSCATIO(ISLOTOUT)
                    CLUNIT  = CSCATIO(ISLOTOUT)
                  ENDIF

!*          7.1.1.1.2   SSMI

                ELSE IF(IBSTYP.EQ.NBERST03)  THEN
                  IF(.NOT.LSINGFBF)             THEN
                    IUNIT   = NSSMIIO(ISLOTOUT)
                    CLUNIT  = CSSMIIO(ISLOTOUT)
                  ENDIF
                ENDIF
              ENDIF

!*          7.1.2       ENCODE REMAINING PACKETS

              IPLNOELO              = KPLSUP  (NSP005,JCP,ISLOTOUT)
              KPLSUP  (NSP005,JCP,ISLOTOUT)  = IPLNOELN(JCP,ISLOTOUT)
              DO JO = IPLNOELO+1 , IPLNOELN(JCP,ISLOTOUT)
                KPLTDEXP(JO,JCP,ISLOTOUT) = 0
              ENDDO
              CALL ENCPFM(IPPLELM,IPTFPACK,NPPLPFM,
     &         KPLPAKET(JCP,ISLOTOUT),
     &         JCP,ISLOTOUT,NOBF,
     &         -1,-1,IBOTYP,IBOTSQNO,IBSTYP,IBSTSQNO,
     &         IBUFO,IBUFOL,
     &         KPLSUP  (1,JCP,ISLOTOUT),
     &         KPLSEC0 (1,JCP,ISLOTOUT),
     &         KPLSEC1 (1,JCP,ISLOTOUT),
     &         KPLSEC2 (1,JCP,ISLOTOUT),
     &         KPLSEC3 (1,JCP,ISLOTOUT),
     &         KPLSEC4 (1,JCP,ISLOTOUT),
     &         KPLKEY  (1,JCP,ISLOTOUT),
     &         KPLTDLST(1,JCP,ISLOTOUT),
     &         KPLTDLEN(  JCP,ISLOTOUT),
     &         KPLTDEXP(1,JCP,ISLOTOUT),
     &         KPLTDEXL(  JCP,ISLOTOUT),
     &         CDPLNAM (1,JCP,ISLOTOUT),
     &         CDPLUNI (1,JCP,ISLOTOUT),
     &         CDPLVAL (1,JCP,ISLOTOUT),
     &         PPLVAL                                  )
              KPLSUP  (NSP005,JCP,ISLOTOUT) = IPLNOELO

!*          7.1.3       ADD IT

              CALL ADDBUFRR(ZBUFO   ,IBUFO   ,IBUFOL ,
     &         ISLOTOUT,IUNIT   ,CLUNIT ,
     &         POGLOBUF,KOGLOBUF,KOGLBUFP,
     &         KOBUFMEL,KOBUFARL,KNOOBUFM)
              KBUREPE(IBSTSQNO,IBOTSQNO) = KBUREPE(IBSTSQNO,IBOTSQNO) +
     &         INOREPS

!*          7.1.4       PRINT, IF ANY, BUFR FEEDBACK REPORT

              IF(LOPRBUFR)            THEN
                IERR   = 0
                LLFAIL = .TRUE.
                CALL EXPBUFSC(INEXTBML,IBUFO,ZBUFO,IBUFOL,
     &           ISUP,ISEC0,ISEC1,ISEC2,
     &           LLFAIL,IERR                )
                IDIM2    = ISUP    (NSP006)
                IDIM1    = NPVALS/IDIM2
                ITDLEN   = NPELEM
                ITDEXL   = NPELEM
                LLWDEBUG = .TRUE.
                CALL EXPBUFR(IBUFO,ZBUFO,IBUFOL,LLWDEBUG,INEXTBML,
     &           ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &           ITDLST,ITDLEN,ITDEXP,ITDEXL,
     &           ZVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)
                ISTART = 1
                IEND   = INOREPS
                CALL RETBUFR(ISTART,IEND,
     &           KBUREPR,IBUFO  ,ZBUFO  ,IBUFOL,
     &           IBOTYP ,IBSTYP ,INEXTBML,
     &           ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &           ITDLST,ITDLEN,ITDEXP,ITDEXL,
     &           ZVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)
              ENDIF
            ENDIF

!*          7.1.5       CLOSE THE LOOP

          ENDDO

!*          7.2         CLOSE THE TIME SLOT LOOP

        ENDDO
      ENDIF
!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SCANCMA
