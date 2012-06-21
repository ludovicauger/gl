      SUBROUTINE SCANBUFR(CDRUN   ,
     &                    KBUFREP ,PBUFREP ,KBUFSPL ,PBUFSPL ,
     &                    KSUP    ,KSEC0   ,KSEC1   ,KSEC2   ,KSEC3   ,
     &                    KSEC4   ,KKEY    ,KTDLST  ,KTDEXP  ,
     &                    PVALUES ,CDNAMES ,CDUNITS ,CDVALS  ,
     &                    PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,KIBUFMEL,
     &                    KNOIBUFM,KBUMUQNF,KBUMUQNT,
     &                    POGLOBUF,KOGLOBUF,KOBUFARL,KOGLBUFP,KOBUFMEL,
     &                    KNOOBUFM,KBUPROR ,KBUREPE ,KBUREPR ,
     &                    KREPSQN ,k_seqno_list, knum_seqno_list,
     &                                               KNOSOLUT,
     &                    PREPORT ,PHEADER ,PBODYE  ,
     &                    KREPORT ,KHEADER ,KBODYE  ,
     &                    POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
     &                    KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &                    KSATIDS ,KNOSATOB                            )

!**** SUBROUTINE SCANBUFR - PROCESS INPUT BUFR DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT BUFR DATA

!**   INTERFACE
!     ---------

!        CALL SCANBUFR(CDRUN   ,
!                      KBUFREP ,PBUFREP ,KBUFSPL ,PBUFSPL ,
!                      KSUP    ,KSEC0   ,KSEC1   ,KSEC2   ,KSEC3   ,
!                      KSEC4   ,KKEY    ,KTDLST  ,KTDEXP  ,
!                      PVALUES ,CDNAMES ,CDUNITS ,CDVALS  ,
!                      PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,KIBUFMEL,
!                      KNOIBUFM,KBUMUQNF,KBUMUQNT,
!                      POGLOBUF,KOGLOBUF,KOBUFARL,KOGLBUFP,KOBUFMEL,
!                      KNOOBUFM,KBUPROR ,KBUREPE ,KBUREPR ,
!                      KREPSQN ,KNOSOLUT,
!                      PREPORT ,PHEADER ,PBODYE  ,
!                      KREPORT ,KHEADER ,KBODYE  ,
!                      POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
!                      KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
!                      KSATIDS ,KNOSATOB                            )
!     WHERE:
!           CDRUN    = RUN TYPE
!           KBUFREP  = INPUT BUFR MESSAGE
!           PBUFREP  = INPUT BUFR MESSAGE
!           KBUFSPL  = AUX. ARRAY FOR SPLITTING COMPRESSED BUFR
!           PBUFSPL  = AUX. ARRAY FOR SPLITTING COMPRESSED BUFR
!           KSUP     = BUFR SUP. ARRAY
!           KSEC0    = BUFR SEC. 0
!           KSEC1    = BUFR SEC. 1
!           KSEC2    = BUFR SEC. 2
!           KSEC3    = BUFR SEC. 3
!           KSEC4    = BUFR SEC. 4
!           KKEY     = BUFR KEY
!           KTDLST   = BUFR DESCRIPTORS (UNEXPANDED)
!           KTDEXP   = BUFR DESCRIPTORS (EXPANDED)
!           PVALUES  = BUFR VALUES
!           CDNAMES  = BUFR NAMES
!           CDUNITS  = BUFR UNITS
!           CDVALS   = BUFR CHARACTER VALUES
!           PIGLOBUF = INPUT GLOBAL BUFR ARRAY
!           KIGLOBUF = INPUT GLOBAL BUFR ARRAY
!           KIGLBUFP = CURRENT POINTER OF INPUT BUFR GLOBAL ARRAY
!           KIBUFMEL = LENGTHS OF IDIVIDUAL INPUT BUFR MESSAGES
!           KNOIBUFM = INPUT NO. OF INPUT BUFR MESSAGES
!           KBUMUQNF = STARTING NO. OF BUFR MESSEGE TO PROCESS
!           KBUMUQNT = ENDING NO. OF BUFR MESSEGE TO PROCESS
!           POGLOBUF = OUTPUT GLOBAL BUFR ARRAY
!           KOGLOBUF = OUTPUT GLOBAL BUFR ARRAY
!           KOGLBUFP = CURRENT POINTER OF OUTPUT BUFR GLOBAL ARRAY
!           KOBUFMEL = LENGTHS OF IDIVIDUAL OUTPUT BUFR MESSAGES
!           KNOOBUFM = OUTPUT NO. OF INPUT BUFR MESSAGES
!           KBUPROR  = ACCUMULATION ARRAY FOR PROCESSED BUFR MESSAGES
!           KBUREPE  = ACCUMULATION ARRAY FOR EXTRACTED BUFR MESSAGES
!           KBUREPR  = ACCUMULATION ARRAY FOR RETREIVED BUFR MESSAGES
!           KREPSQN  = REPORT SEQUENCE NO. TO BE INCREMENTED
!           KNOSOLUT = SCAT. INTERFACE NO. SOLUTION COUNTER
!           PREPORT  = CMA REPORT
!           PHEADER  = CMA HEADER
!           PBODYE   = CMA BODY ENTRY
!           KREPORT  = CMA REPORT
!           KHEADER  = CMA HEADER
!           KBODYE   = CMA BODY ENTRY
!           POGLOCMA = OUTPUT GLOBAL CMA ARRAY
!           KOGLOCMA = OUTPUT GLOBAL CMA ARRAY
!           KOGLCMAP = CURRENT POINTER OF OUTPUT GLOBAL CMA ARRAY
!           KNOOCMAM = NO. OF OUTPUT CMA REPORTS
!           KMXCMARL = MAX. OF A CMA REOPORT
!           KCMPROR  = ACCUMULATION ARRAY FOR PROCESSED CMA REPORTS
!           KCMREPE  = ACCUMULATION ARRAY FOR EXTRACTED CMA REPORTS
!           KCMREPR  = ACCUMULATION ARRAY FOR RETREIVED CMA REPORTS
!           KCMREPL  = ACCUMULATION ARRAY FOR CMA REPORTS LENGTHS
!           KSATIDS  = SATELLITE IDs
!           KNOSATOB = NO. OF SATELLITE OBS. PER ID

!        SCANBUFR IS CALLED BY MAKECMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, LOOPING OVER INPUT BUFR FILES
!     IS STARTED. ONCE THE BUFR SECTIONS 0, 1 AND 2 ARE DECODED
!     AN APPROPIRIATE ACTION TAKEN.

!     EXTERNALS
!     ---------

!        GETIBUFR- GET INPIT BUFR OBS.
!        IOREQ   - IO FOR OBSERVATIONS
!        EXPBUFSC- DECODE BUFR SECTIONS 0,1 AND 2
!        BUOCTMAP- MAP OBS./CODE TYPE TO SQ. NOS.
!        OBSCREEN- SCREEN BUFR OBS.
!        BOPREPRO- PREPARE/PROCESS BUFR MESSAGE
!        SPLITCR - SPLIT BUFR REPORTS
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXGRBUL ,
     &            NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPCVALS  ,NBUFRED  ,NPBUFRE  ,LBOPRPRO ,
     &            LIBUFMER
      USE YOMGLP   , ONLY : NO6HTSL  ,NOBFPTS
      USE COMSUP   , ONLY : NSP006
      USE COMSEC0  , ONLY : NS0003
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : NBURAN1  ,NBURAN2  ,NSKIPBR
      USE YOMCIOD  , ONLY : CBUGRE
      USE YOMIOD   , ONLY : NOUT     ,NBUGRE   ,NIORQTYP ,NFILETYP
      USE COMRUN   , ONLY : LMPP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS  (NPCVALS)

!-----------------------------------------------------------------------

      CHARACTER*64
!    1 CLNAMES (JPELEM )
     & CLNAMES (NPELEM )

!-----------------------------------------------------------------------
      CHARACTER*80
!    1 CLVALS  (JPCVALS)
     & CLVALS  (NPCVALS)

!-----------------------------------------------------------------------

      REAL
     & PVALUES (NPVALS  )  ,  PBUFREP (NPBFLI   )  ,  PBUFSPL(NPBFLI)
!    2,ZBUFA   (JPBFLI  )  ,  ZVALUES (JPVALS   )
     & ,ZBUFA   (NPBFLI  )  ,  ZVALUES (NPVALS   )

!    1,ZDATA   (JPELEM  )
     & ,ZDATA   (NPELEM  )

!    1,ZTDLST  (JPELEM  )  ,  ZTDEXP  (JPELEM   )
     & ,ZTDLST  (NPELEM  )  ,  ZTDEXP  (NPELEM   )

!    1,ZSUP    (JPSUP   )  ,  ZSEC0   (JPSEC0   )  ,  ZSEC1  (JPSEC1)
!    2,ZSEC2   (JPSEC2  )  ,  ZSEC3   (JPSEC3   )  ,  ZSEC4  (JPSEC4)
!    3,ZKEY    (JPKEY   )
     & ,ZSUP    (NPSUP   )  ,  ZSEC0   (NPSEC0   )  ,  ZSEC1  (NPSEC1)
     & ,ZSEC2   (NPSEC2  )  ,  ZSEC3   (NPSEC3   )  ,  ZSEC4  (NPSEC4)
     & ,ZKEY    (NPKEY   )

     & ,PREPORT (NMXCRL  )  ,  PHEADER (NMXHEL   )  ,  PBODYE (NMXBEL)

     & ,POGLOCMA(NMXGRCML)

     & ,PIGLOBUF(NMXGRBUL)  ,  POGLOBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
!    1 KBUFREP (NPBFLI)          , KBUFSPL(NPBFLI) , IDATA (JPELEM)
!    2,IBUFA   (JPBFLI)
     & KBUFREP (NPBFLI)          , KBUFSPL(NPBFLI) , IDATA (NPELEM)
     & ,IBUFA   (NPBFLI)

     & ,KSUP    (NPSUP          ) , KSEC0  (NPSEC0) , KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2         ) , KSEC3  (NPSEC3) , KSEC4 (NPSEC4)
     & ,KKEY    (NPKEY          )

!    1,ISUP    (JPSUP          ) , ISEC0  (JPSEC0) , ISEC1  (JPSEC1)
!    2,ISEC2   (JPSEC2         ) , ISEC3  (JPSEC3) , ISEC4  (JPSEC4)
!    3,IKEY    (JPKEY          )
     & ,ISUP    (NPSUP          ) , ISEC0  (NPSEC0) , ISEC1  (NPSEC1)
     & ,ISEC2   (NPSEC2         ) , ISEC3  (NPSEC3) , ISEC4  (NPSEC4)
     & ,IKEY    (NPKEY          )

!    1,ISUPA   (JPSUP          ) , ISEC0A (JPSEC0) , ISEC1A (JPSEC1)
!    2,ISEC2A  (JPSEC2         ) , ISEC3A (JPSEC3) , ISEC4A (JPSEC4)
!    3,IKEYA   (JPKEY          )
     & ,ISUPA   (NPSUP          ) , ISEC0A (NPSEC0) , ISEC1A (NPSEC1)
     & ,ISEC2A  (NPSEC2         ) , ISEC3A (NPSEC3) , ISEC4A (NPSEC4)
     & ,IKEYA   (NPKEY          )

     & ,KTDLST  (NPELEM         ) , KTDEXP (NPELEM)

!    1,ITDLST  (JPELEM         ) , ITDEXP (JPELEM)
     & ,ITDLST  (NPELEM         ) , ITDEXP (NPELEM)

!    1,ITDLSTA (JPELEM         ) , ITDEXPA(JPELEM)
     & ,ITDLSTA (NPELEM         ) , ITDEXPA(NPELEM)

     & ,KREPORT (NMXCRL         ) , KHEADER(NMXHEL) , KBODYE(NMXBEL)

     & ,KBUPROR (NMXBST ,NMXBOT ) , KBUREPE (NMXBST ,NMXBOT )
     & ,KBUREPR (NMXBST ,NMXBOT )

     & ,KCMPROR (NMXOCT ,NMXOTP ) , KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP ) , KCMREPL (NMXOCT ,NMXOTP )

!    1,IFLPOS  (JPVALS         ) , ISBPOS  (JPVALS         )
      INTEGER
     & IFLPOS  (NPVALS         ) , ISBPOS  (NPVALS         )

     & ,KOGLOCMA(NMXGICML       )

     & ,KIGLOBUF(NMXGIBUL       ) , KOGLOBUF(NMXGIBUL       )

     & ,KIBUFMEL(NMXBR          ) , KOBUFMEL(NMXBR          )

     & ,KSATIDS (NMXSATS        ) , KNOSATOB(NMXSATS        )

      integer k_seqno_list(knum_seqno_list)                           

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZBUFA  (1),IBUFA  (1))

!    1,(ZSUP (1),ISUP (1)),(ZSEC0(1),ISEC0(1)),(ZSEC1(1),ISEC1(1))
!    2,(ZSEC2(1),ISEC2(1)),(ZSEC3(1),ISEC3(1)),(ZSEC4(1),ISEC4(1))
!    3,(ZKEY (1),IKEY (1))

!    1,(ZDATA(1),IDATA(1))

!    1,(ZTDLST (1),ITDLST (1)),(ZTDEXP (1),ITDEXP (1))

!-----------------------------------------------------------------------

#include "stmfun.h"

!*       1.             PRESET
!                       ------

      WRITE(NOUT,'(''0SUBROUTINE SCANBUFR'')')

!*          1.0         OUTPUT TIME SLOT

      ISLOT = 1

!*          1.1         BUFR MESSAGES TO BE PROCESSED

      IF(LIBUFMER)                     THEN
        WRITE(NOUT,'('' BUFR MESSAGES IN MEMORRY:'')')
        WRITE(NOUT,'(''    NO. OF MESSAGES   :'',I10)') KNOIBUFM
        WRITE(NOUT,'(''    MESSAGES NOS.'',
     &   '' FROM:'',I10,'' TO:'',I10)')
     &   KBUMUQNF  ,   KBUMUQNT
        WRITE(NOUT,'(''    BUFR MESSAGES LEN.:'',I10)') KIBUFARL
        WRITE(NOUT,'(''    INITIAL POINTER   :'',I10)') KIGLBUFP
      ENDIF

!*          1.2         PRESET:
!                       1. ITDLEN  = LEN. OF UNEXPANDED BUFR DESCRIPTOR
!                       2. ITDEXL  = LEN. OF EXPANDED BUFR DESCRIPTOR

      ITDLEN = NPELEM
      ITDEXL = NPELEM

!*          1.3         PRESET:
!                       1. INEXTBML= LOCAL NEXT BUFR MESSAGE NO.
!                       2. INEXTBMI= INPUT NEXT BUFR MESSAGE NO.

      INEXTBML= 1
      INEXTBMI= INEXTBML
      IF(LIBUFMER)                     THEN
        INEXTBMI= KBUMUQNF
      ENDIF

!*          1.4         STARTING CMA REPORTS SQ. NO.

      if (LMPP) then
         if (knum_seqno_list .ge. KREPSQN+1) then
            WRITE(NOUT,'('' CMA SEQ. NO. TO START FROM:'',I10,A,I10)') 
     &           k_seqno_list(KREPSQN+1),
     &           ' ,SEQ. NO. FROM A LIST AT INDEX =',
     &           KREPSQN+1
         else
            WRITE(NOUT,'('' CMA SEQ. NO. LIST IS EMPTY:'')')
         endif
      else
         WRITE(NOUT,'('' CMA SEQ. NO. TO START FROM:'',I10)') 
     &        KREPSQN+1
      endif
!*
!-----------------------------------------------------------------------

!        2.             READ BUFR REPORT IN
!                       -------------------


!*          2.0         PRESET


!*          2.0         TIME SLOT/BUFR FILE PASS

      IPASSSL = 0

!*          2.0.2       BUFR REPOERT ARRAY

      DO J0 = 1 , NPBFLI
        KBUFREP(J0) = 0
      ENDDO

!*          2.1         LOOP OVER 6HR TIME SLOTS

 210  CONTINUE
      IF(.NOT.LIBUFMER)                     THEN
        IPASSSL = IPASSSL + 1
        IF(IPASSSL.GT.NO6HTSL )               GO TO 5
      ENDIF  
      IPASSFL = 0

!*          2.2         LOOP OVER BUFR FILES/MEMORY ARRAY

 220  CONTINUE
      LLEND    = .FALSE.

!*          2.2.1       IF FILE RESIDENT BUFR OBS.

      IF(.NOT.LIBUFMER)                     THEN
        IPASSFL  = IPASSFL + 1
        IF(IPASSFL.GT.NOBFPTS)               GO TO 210
        LLFILE   = .TRUE.
      ENDIF

!*          2.3         GET NEXT BUFR MESSAGE

 230  CONTINUE

!*          2.3.1       CHECK IF PASSED LAST MESSAGE (ONLY FOR INPUT
!                       BUFR MESSAGES MEMORY RESIDENT OPTION)

      IF(LIBUFMER)                     THEN
        IF(INEXTBMI.GT.KBUMUQNT)         THEN
          GO TO 5
        ENDIF
      ENDIF

!*          2.3.2       GET NEXT BUFR MESSAGE

      ILEN     = 0
      CALL GETIBUFR(PBUFREP ,KBUFREP ,ILEN    ,
     &              PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,
     &              KIBUFMEL,KNOIBUFM,INEXTBML,
     &              IPASSSL ,IPASSFL ,LLFILE  ,LLEND    )  

!*          2.3.3       CHECKS IF FILE RESIDENT

      IF(.NOT.LIBUFMER)                     THEN
        IF(.NOT.LLFILE)                 GO TO 4
        IF(LLEND)                       GO TO 4

!*          2.3.4       CHECKS IF MEMORY RESIDENT

      ELSE
        IF(LLEND)                       GO TO 5
      ENDIF

!*          2.3.6       CHECK FOR RANGE OF BUFR MESSAGES TO BE
!                       WRITTEN OUT

      IF(INEXTBMI.GE.NBURAN1.AND.
     &   INEXTBMI.LE.NBURAN2     )       THEN
        ILENIN     = ILEN
        ILENOUT    = ILENIN
        IUNIT      = NBUGRE
        CLUNIT     = CBUGRE  
        IBGRUNT    = 0
        IORQTYP    = NIORQTYP(21)
        CLFILEN    = 'BUFR'
        IFILETYP   = NFILETYP( 3)
        CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   KBUFREP,ILENIN,ILENOUT,IBGRUNT)
!    1               PBUFREP,ILENIN,ILENOUT,IBGRUNT)
        IF(IBGRUNT.NE.-1)                 THEN
          WRITE(NOUT,'('' WARNING IN SUBROUTINE SCANBUFR'')')
          WRITE(NOUT,'('' IO PROBLEM ON DEBUGGING FILE'')')
        ENDIF
      ENDIF

!*          2.3.7       CHECK IF BUFR MESSAGE TO BE SKIPPED

      IC = 0
 2371 CONTINUE
      IC = IC + 1
      IF(IC.GT.JPMXSRLL)                           GO TO 240
      IF(NSKIPBR(IC).NE.0)         THEN
        IF(INEXTBMI.EQ.NSKIPBR(IC))   THEN
          WRITE(NOUT,'('' BUFR MESSAGE NO.: '',I10,
     &     '' SKIPPED'')')             INEXTBMI
          GO TO 360
        ELSE
          GO TO 2371
        ENDIF
      ENDIF

!*          2.4         DECODE BUFR SECTIONS 0,1 AND 2

 240  CONTINUE
      IERR   = 0
      LLFAIL = .TRUE.
      CALL EXPBUFSC(INEXTBMI,KBUFREP,PBUFREP,ILEN,
     &              KSUP,KSEC0,KSEC1,KSEC2,
     &              LLFAIL,IERR                  )

!*          2.4.1       CHECK BUFR EDITION

      DO JBE = 1 , NPBUFRE
        IF(KSEC0(NS0003).EQ.NBUFRED(JBE))            THEN
          GO TO 250
        ENDIF
      ENDDO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCANBUFR'')')
      WRITE(NOUT,'('' NOT EXPECTED BUFR EDITION'')')
      WRITE(NOUT,'('' FOUND BUFR EDITION   :'',I10)') KSEC0(NS0003)
      CALL ENDRUN

!*          2.5         GET BUFR OBS./CODE TYPE

 250  CONTINUE
      IBOTYP = KSEC1   (NS1006)
      IBSTYP = KSEC1   (NS1007)
      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)

!*          2.6         BUFR ARRAYS DIMENSIONS

      IODIM2 = KSUP    (NSP006)
      IODIM1 = NPVALS/IODIM2

!*          2.7         UPDATE COUNTER

      INOREPS = KSUP    (NSP006)
      KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) +
     &                             INOREPS

!*          2.8         PREPARE LOOP

      ISTART = 1
      IEND   = ISTART

!*          2.9         PREPARE SPLIT

      LLSPLIT  = .FALSE.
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
      IF(LBOPRPRO)        THEN
        IEND = KSUP    (NSP006)
        IF(IEND.GT.1)       THEN
          LLSPLIT = .TRUE.
          CALL BOPRPRO(KBUFREP,PBUFREP,ILEN,
     &     IBOTYP,IBSTYP,INEXTBMI,
     &     IPLAT,IPLON,
     &     IPYEAR,IPMON,IPDAY,IPHOUR,IPMIN,IPSEC,
     &     IPSTID,IPSTID2,ISTY,
     &     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     ZSUP,ZSEC0,ZSEC1,ZSEC2,ZSEC3,ZSEC4,ZKEY, 
     &     KTDLST,ITDLEN ,KTDEXP,ITDEXL ,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZTDLST,        ZTDEXP,        
     &     IDATA,ZDATA,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,IODIM1,IODIM2)
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             PROCESS INPUT BUFR REPORTS
!                       --------------------------

      IBSTYPSV = IBSTYP

!*          3.0         LOOP OVER REPORTS

      DO JREP = ISTART,IEND
        IREP = JREP

!*          3.1         PREPARE OBS.

        ILENA = NPBFLI
        IDIM2  = IODIM2
        IDIM1  = IODIM1
        IF(LBOPRPRO)        THEN

!*          3.1.1       SPLIT THEM UP

          IF(LLSPLIT)              THEN
            LLADDREP = .FALSE.
            IFIRST = JREP
            ILAST  = JREP
            ILENA  = NPBFLI
            CALL SPLITCR(ISLOT,IFIRST,ILAST,
     &                   IPLAT,IPLON,
     &                   IPYEAR,IPMON,IPDAY,IPHOUR,IPMIN,IPSEC,
     &                   IPSTID,IPSTID2,ISTY,
     &                   LLADDREP,INEXTBMI,IBUFA,ZBUFA,ILENA,
     &                   IDATA,ZDATA,
     &                   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &                   ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &                   ZSUP,ZSEC0,ZSEC1,ZSEC2,ZSEC3,ZSEC4,ZKEY,
     &                   KTDLST,ITDLEN ,KTDEXP,ITDEXL ,
     &                   ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &                   ZTDLST,        ZTDEXP,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,IODIM1,IODIM2,
     &                   POGLOBUF,KOGLOBUF,KOGLBUFP,
     &                   KOBUFMEL,KOBUFARL,KNOOBUFM                   )

!*          3.1.1.1     RE-DO BUFR ARRAYS DIMENSIONS

            IDIM2  = 1
            IDIM1  = NPVALS/IDIM2
          ENDIF
        ENDIF

!*          3.2         PREPARED PROCESSING

        IF(LBOPRPRO.AND.
     &   LLSPLIT      )        THEN
          CALL OBSCREEN(IBUFA  ,ZBUFA  ,ILENA,KBUFSPL,PBUFSPL,
     &     IBOTYP,IBSTYP,IFLPOS,ISBPOS,
     &     INEXTBMI,INOREPS,IREP,
     &     KBUPROR,KBUREPE,KBUREPR,
     &     KCMPROR,KCMREPE,KCMREPR,KCMREPL,KREPSQN,
     &     k_seqno_list, knum_seqno_list, KNOSOLUT,
     &     KMXCMARL,
     &     ISUPA,ISEC0A,ISEC1A,ISEC2A,ISEC3A,ISEC4A,IKEYA, 
     &     ISUP ,ISEC0 ,ISEC1 ,ISEC2 ,ISEC3 ,ISEC4 ,IKEY , 
     &     ZSUP ,ZSEC0 ,ZSEC1 ,ZSEC2 ,ZSEC3 ,ZSEC4 ,ZKEY , 
     &     ITDLSTA,ITDLENA ,ITDEXPA,ITDEXLA ,
     &     ITDLST ,ITDLENO ,ITDEXP ,ITDEXLO ,
     &     ZTDLST ,         ZTDEXP ,        
     &     IDATA,ZDATA,
     &     ZVALUES,CLNAMES,CLUNITS,CLVALS,IDIM1,IDIM2,
     &     PREPORT,PHEADER,PBODYE,KREPORT,KHEADER,KBODYE,
     &     POGLOCMA,KOGLOCMA,KOGLCMAP,KOCMAARL,KNOOCMAM,
     &     POGLOBUF,KOGLOBUF,KOGLBUFP,KOBUFARL,KNOOBUFM,
     &     KOBUFMEL,
     &     KSATIDS ,KNOSATOB                            )

!*          3.3         STRAIGHT PROCESSING

        ELSE
          CALL OBSCREEN(KBUFREP,PBUFREP,ILEN ,KBUFSPL,PBUFSPL,
     &     IBOTYP,IBSTYP,IFLPOS,ISBPOS,
     &     INEXTBMI,INOREPS,IREP,
     &     KBUPROR,KBUREPE,KBUREPR,
     &     KCMPROR,KCMREPE,KCMREPR,KCMREPL,KREPSQN,
     &     k_seqno_list, knum_seqno_list, KNOSOLUT,
     &     KMXCMARL,
     &     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     ZSUP,ZSEC0,ZSEC1,ZSEC2,ZSEC3,ZSEC4,ZKEY, 
     &     KTDLST,ITDLEN ,KTDEXP,ITDEXL ,
     &     ITDLST,ITDLENO,ITDEXP,ITDEXLO,
     &     ZTDLST,        ZTDEXP,        
     &     IDATA,ZDATA,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2,
     &     PREPORT,PHEADER,PBODYE,KREPORT,KHEADER,KBODYE,
     &     POGLOCMA,KOGLOCMA,KOGLCMAP,KOCMAARL,KNOOCMAM,
     &     POGLOBUF,KOGLOBUF,KOGLBUFP,KOBUFARL,KNOOBUFM,
     &     KOBUFMEL,
     &     KSATIDS ,KNOSATOB                            )
        ENDIF

!*          3.4         CLOSE THE LOOP

      ENDDO

!*          3.5         CHECK IF SUBTYPE CHANGED

      IF(IBSTYPSV.NE.IBSTYP)     THEN
        KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) -
     &   INOREPS
        CALL BUOCTMAP(NOUT,
     &   'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)
        KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) +
     &   INOREPS
      ENDIF

!*          3.6         GO FOR NEXT MESSAGE

 360  CONTINUE
      INEXTBML  = INEXTBML + 1
      INEXTBMI  = INEXTBMI + 1
      GO TO 230 
!*
!-----------------------------------------------------------------------

!        4.             GO FOR NEXT FILE
!                       ----------------

 4    CONTINUE
      GO TO 220
!*
!-----------------------------------------------------------------------

!        5.             ANYTHING ELSE TO DO
!                       -------------------

 5    CONTINUE
!*
!-----------------------------------------------------------------------

!        6.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SCANBUFR
