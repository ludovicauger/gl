      SUBROUTINE ISPLITR(CDRUN,KBUFI,PBUFI,KBUREPC,KBUREPS,
     &                   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &                   KTDLST ,KTDEXP ,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,
     &                   PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,KIBUFMEL,
     &                   KNOIBUFM,KBUMUQNF,KBUMUQNT,
     &                   POGLOBUF,KOGLOBUF,KOBUFARL,KOGLBUFP,KOBUFMEL,
     &                   KNOOBUFM                                     )

!**** SUBROUTINE ISPLITR - PREPARE THE SPLIT OF COMPRESSED REPORTS

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        PREPARATION FOR SPLIT OF COMPRESSED BUFR REPORTS

!**   INTERFACE
!     ---------

!        CALL ISPLITR(CDRUN,KBUFI,PBUFI,KBUREPC,KBUREPS,
!                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                     KTDLST,KTDEXP,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,
!                     PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,KIBUFMEL,
!                     KNOIBUFM,KBUMUQNF,KBUMUQNT,
!                     POGLOBUF,KOGLOBUF,KOBUFARL,KOGLBUFP,KOBUFMEL,
!                     KNOOBUFM                                     )
!     WHERE:
!            CDRUN   = RUN NAME
!            KBUFI   = UNEXPANDED BUFR REPORT(S)
!            PBUFI   = UNEXPANDED BUFR REPORT(S)
!            KBUREPC = NO. OF COMP. REPORTS ACC. ARRAY
!            KBUREPS = NO. OF SING. REPORTS ACC. ARRAY
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            KTDLST  = NON EXPANDED DESCRIPTORS
!            KTDEXP  = EXPANDED DESCRIPTORS
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  =
!            PIGLOBUF= INPUT GLOBAL BUFR ARRAY
!            KIGLOBUF= INPUT GLOBAL BUFR ARRAY
!            KIBUFARL= LEN. OF INPUT BUFR MESSAGES
!            KIGLBUFP= CURRENT POS. IN INPUT GLOBAL BUFR ARRAY
!            KIBUFMEL= LEN. OF INPUT GLOBAL BUFR ARRAY
!            KNOIBUFM= NO. OF INPUT BUFR MESSAGES
!            KBUMUQNF= BUFR MESSAGE START NO.
!            KBUMUQNT= BUFR MESSAGE END NO.
!            POGLOBUF= OUTPUT GLOBAL BUFR ARRAY
!            KOGLOBUF= OUTPUT GLOBAL BUFR ARRAY
!            KOBUFARL= LEN. OF OUTPUT BUFR MESSAGES
!            KOGLBUFP= CURRENT POS. IN OUTPUT GLOBAL BUFR ARRAY
!            KOBUFMEL= LEN. OF OUTPUT GLOBAL BUFR ARRAY
!            KNOOBUFM= NO. OF OUTPUT BUFR MESSAGES

!        ISPLITR IS CALLED BY SUBROUTINE TOOLS

!     METHOD
!     ------

!        COMPRESSED BUFR REPORTS ARE SPLIT AND SINGLE ONES FORMED.

!     EXTERNALS
!     ---------

!        IOREQ   - IO HANDLER
!        BUS012  - BUFR SECTIONS 0,1,2 AND SUPPLEMENTATY ARRAY
!        EXPBUFR - EXPAND BUFR
!        ENDRUN  - ABORT
!        PRESPLIT- PREPARE BUFR REPRTS SPLITTING
!        BUOCTMAP- MAP BUFR OBS./CODE TYPES
!        BUCOMP  - BUFR SOFTWARE SPLIT
!        SPLITCR - BUFR REPORTS SPLITTING

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXGRBUL ,
     &            NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPCVALS  ,NBUFRED  ,NPBUFRE  ,LBUFRFC  ,
     &            LIBUFMER ,LBSSPLIT ,LBFCFAIL
      USE YOMGLP   , ONLY : NO6HTSL  ,NOBFPTS
      USE COMSUP   , ONLY : NSP006
      USE COMSEC0  , ONLY : NS0003
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE COMSEC3  , ONLY : NS3004   ,NCMPBBP
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,
     &            NBLSSTH2 ,NBLSSTAS ,NBLSSTH3
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : NBURAN1  ,NBURAN2  ,NSKIPBR
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMCIOD  , ONLY : CTEMPBF  ,CBUGRE
      USE YOMIOD   , ONLY : NOUT     ,NTEMPBF  ,NBUGRE   ,NIORQTYP ,
     &            NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (NPCVALS)


!-----------------------------------------------------------------------

      REAL
!    1 PVALUES (NPVALS  )  ,   PBUFI   (NPBFLI  )  ,  ZBUFO  (JPBFLI)
     & PVALUES (NPVALS  )  ,   PBUFI   (NPBFLI  )  ,  ZBUFO  (NPBFLI)

!    1,ZSUPO   (JPSUP   )  ,   ZSEC0O  (JPSEC0  )  ,  ZSEC1O (JPSEC1)
!    2,ZSEC2O  (JPSEC2  )  ,   ZSEC3O  (JPSEC3  )  ,  ZSEC4O (JPSEC4)
!    3,ZKEYO   (JPKEY   )
     & ,ZSUPO   (NPSUP   )  ,   ZSEC0O  (NPSEC0  )  ,  ZSEC1O (NPSEC1)
     & ,ZSEC2O  (NPSEC2  )  ,   ZSEC3O  (NPSEC3  )  ,  ZSEC4O (NPSEC4)
     & ,ZKEYO   (NPKEY   )

!    1,ZTDLSTO (JPELEM  )  ,   ZTDEXPO (JPELEM  )
     & ,ZTDLSTO (NPELEM  )  ,   ZTDEXPO (NPELEM  )

!    1,ZDATA   (JPELEM  )
     & ,ZDATA   (NPELEM  )

     & ,PIGLOBUF(NMXGRBUL)  ,   POGLOBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
!    1 KBUFI   (NPBFLI       )  ,  IBUFO   (JPBFLI)
     & KBUFI   (NPBFLI       )  ,  IBUFO   (NPBFLI)

     & ,KSUP    (NPSUP        )  ,  KSEC0   (NPSEC0)  ,  KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2       )  ,  KSEC3   (NPSEC3)  ,  KSEC4 (NPSEC4)
     & ,KKEY    (NPKEY        )

!    1,ISUPO   (JPSUP        )  ,  ISEC0O  (JPSEC0)  ,  ISEC1O(JPSEC1)
!    2,ISEC2O  (JPSEC2       )  ,  ISEC3O  (JPSEC3)  ,  ISEC4O(JPSEC4)
!    3,IKEYO   (JPKEY        )
     & ,ISUPO   (NPSUP        )  ,  ISEC0O  (NPSEC0)  ,  ISEC1O(NPSEC1)
     & ,ISEC2O  (NPSEC2       )  ,  ISEC3O  (NPSEC3)  ,  ISEC4O(NPSEC4)
     & ,IKEYO   (NPKEY        )

     & ,KTDLST  (NPELEM       )  ,  KTDEXP  (NPELEM)

!    1,ITDLSTO (JPELEM       )  ,  ITDEXPO (JPELEM)
     & ,ITDLSTO (NPELEM       )  ,  ITDEXPO (NPELEM)

!    1,IDATA   (JPELEM       )
     & ,IDATA   (NPELEM       )

     & ,KBUREPC (NMXBST,NMXBOT)  ,  KBUREPS (NMXBST,NMXBOT)

     & ,KIGLOBUF(NMXGIBUL     )  ,  KOGLOBUF(NMXGIBUL     )

     & ,KIBUFMEL(NMXBR        )  ,  KOBUFMEL(NMXBR        )

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZBUFO  (1),IBUFO  (1))

!    1,(ZSUPO  (1),ISUPO  (1)) 
!    2,(ZSEC0O (1),ISEC0O (1))
!    3,(ZSEC1O (1),ISEC1O (1))
!    4,(ZSEC2O (1),ISEC2O (1))
!    5,(ZSEC3O (1),ISEC3O (1))
!    6,(ZSEC4O (1),ISEC4O (1))
!    7,(ZKEYO  (1),IKEYO  (1))

!    1,(ZDATA  (1),IDATA  (1))

!    1,(ZTDLSTO(1),ITDLSTO(1))
!    2,(ZTDEXPO(1),ITDEXPO(1))

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.       PRE-HANDLE BUFR
!                 ---------------


!*          1.0         TIME SLOT

      ISLOT   = 1

!*          1.1         BUFR MESSAGES TO BE PROCESSED

      IF(LIBUFMER)                     THEN
        WRITE(NOUT,'(''0SUBROUTINE ISPLITR;'',
     &   '' BUFR MESSAGES IN MEMORRY'')')
        WRITE(NOUT,'('' NO. OF MESSAGES:'',I10)')   KNOIBUFM
        WRITE(NOUT,'('' MESSAGES NOS.'',
     &   '' FROM:'',I10,'' TO:'',I10)') KBUMUQNF,KBUMUQNT
      ENDIF

!*          1.2         PRE SET BUFR REPORT ADDITION TO A FILE SWITCH

      LLADDREP=.TRUE.

!*          1.3         PRE-SET LENGTHS OF NON AND EXPANDED DESCRIPTORS

      ITDLEN  =NPELEM
      ITDEXL  =NPELEM

!*          1.4         PRE-SET BUFR REPORT ARRAYS

      DO J0 = 1 , NPBFLI
        KBUFI(J0) = 0
        IBUFO(J0) = 0
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             READ BUFR REPORTS IN
!                       --------------------

      IPASSSL = 0
      IREPUQN = 0
      INEXTBML= 1
      INEXTBMI= INEXTBML
      IF(LIBUFMER)                     THEN
        INEXTBMI = KBUMUQNF
      ENDIF

!*          2.1         LOOP OVER 6HR TIME SLOTS

 210  CONTINUE
      IF(.NOT.LIBUFMER)                     THEN
        IPASSSL = IPASSSL + 1
        IF(IPASSSL.GT.NO6HTSL )             GO TO 3
      ENDIF
      IPASSFL = 0

!*          2.2         LOOP OVER BUFR FILES/MEMORY ARRAY

 220  CONTINUE
      LLEND    = .FALSE.

!*          2.2.1       IF FILE RESIDENT BUFR OBS.

      IF(.NOT.LIBUFMER)                     THEN
        IPASSFL  = IPASSFL + 1
        IF(IPASSFL.GT.NOBFPTS )             GO TO 210
        LLFILE   = .TRUE.
      ENDIF

!*          2.3         GET BUFR REPORT

 230  CONTINUE

!*          2.3.1       CHECK IF PASSED LAST MESSAGE (ONLY FOR INPUT
!                       BUFR MESSAGES MEMORY RESIDENT OPTION)

      IF(LIBUFMER)                     THEN
        IF(INEXTBMI.GT.KBUMUQNT)         THEN
          GO TO 3
        ENDIF
      ENDIF

!*          2.3.2       GET NEXT BUFR MESSAGE

      ILEN     = 0
      CALL GETIBUFR(PBUFI   ,KBUFI   ,ILEN    ,
     &              PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,
     &              KIBUFMEL,KNOIBUFM,INEXTBML,
     &              IPASSSL ,IPASSFL ,LLFILE  ,LLEND    )

!*          2.3.3       CHECKS IF FILE RESIDENT

      IF(.NOT.LIBUFMER)                     THEN
        IF(.NOT.LLFILE)                    GO TO 2110
        IF(LLEND)                          GO TO 2110

!*          2.3.4       CHECKS IF MEMORY RESIDENT

      ELSE
        IF(LLEND)                          GO TO 3
      ENDIF

!*          2.3.5       UPDATE COUNTER

      IREPUQN = IREPUQN + 1

!*          2.3.6       CHECK FOR RANGE WRITE OUT

      IF(INEXTBMI.GE.NBURAN1.AND.
     &   INEXTBMI.LE.NBURAN2     )       THEN
        ILENIN   = ILEN
        ILENOUT  = ILENIN
        IBGRUNT  = 0  
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'BUFR'
        IFILETYP = NFILETYP( 3)  
        CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,NBUGRE,CBUGRE,
     &   KBUFI,ILENIN,ILENOUT,IBGRUNT)
!    1               PBUFI,ILENIN,ILENOUT,IBGRUNT)
        IF(IBGRUNT.NE.-1)                 THEN
          WRITE(NOUT,'('' WARNING IN SUBROUTINE ISPLITR'')')
          WRITE(NOUT,'('' IO PROBLEM ON DEBUGGING FILE'')')
        ENDIF
      ENDIF

!*          2.3.7       CHECK IF REPORT TO BE SKIPPED

      IC = 0
 2371 CONTINUE
      IC = IC + 1
      IF(IC.GT.JPMXSRLL)                           GO TO 240
      IF(NSKIPBR(IC).NE.0)         THEN
        IF(INEXTBMI.EQ.NSKIPBR(IC))   THEN
          WRITE(NOUT,'(''0SUBROUTINE ISPLITR'')')
          WRITE(NOUT,'('' REPORT NO.: '',I10,
     &     '' SKIPPED'')')             INEXTBMI
          GO TO 2100
        ELSE
          GO TO 2371
        ENDIF
      ENDIF

!*          2.4         DECODE BUFR SECTIONS 0,1 AND 2

 240  CONTINUE
      IERR   = 0
      LLFAIL = .TRUE.
      CALL EXPBUFSC(INEXTBMI,KBUFI,PBUFI,ILEN,
     &              KSUP,KSEC0,KSEC1,KSEC2,
     &              LLFAIL,IERR              )

!*          2.4.1       CHECK BUFR EDITION

      DO JBE = 1 , NPBUFRE
        IF(KSEC0(NS0003).EQ.NBUFRED(JBE))            THEN
          GO TO 250
        ENDIF  
      ENDDO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE ISPLITR'')')
      WRITE(NOUT,'('' NOT EXPECTED BUFR EDITION'')')
      WRITE(NOUT,'('' FOUND BUFR EDITION   :'',I3)') KSEC0(NS0003)
      CALL ENDRUN

!*          2.5         GET BUFR OBS./CODE TYPE

 250  CONTINUE
      IBOTYP   = KSEC1   (NS1006)
      IBSTYP   = KSEC1   (NS1007)
      IBSTYPSV = IBSTYP
      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)

!*          2.5.1       CREATE A LOCAL BUFR FORMAT CHECKING SWITCH

      LLBUFRFC = LBUFRFC
      IF(IBOTYP.EQ.NBOTLSUR)               THEN
        LLBUFRFC = .TRUE.
      ENDIF

!*          2.6         BUFR ARRAYS DIMENSIONS

      IDIM2  = KSUP    (NSP006)
      IDIM1  = NPVALS/IDIM2
      ILENI  = ILEN
      ILENO  = ILEN

!*          2.7         FIND OUT COMPRESSED BIT

      ICOMPR = IBITS(KSEC3(NS3004),NCMPBBP,        1 )

!*          2.8         COMPRESSED BUFR REPORTS

      IF(KSUP(NSP006).GT.1)        THEN

!*          2.8.1       EXPAND REPORTS

        LLSWAPST = .FALSE.
        LLWDEBUG = .TRUE.
        CALL EXPBUFR(KBUFI,PBUFI,ILENI,LLWDEBUG,INEXTBMI,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &   KTDLST,ITDLEN,KTDEXP,ITDEXL,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)

!*          2.8.2        SEE IF FORMAT CHECKING ON

        IF(.NOT.LLBUFRFC)                               GO TO 286

!*          2.7.3        PRESET FORMAT CHECKING

        IF(IBOTYP.EQ.NBOTLSUR.AND.
     &   (IBSTYP.EQ.NBLSSTSY.OR.
     &   IBSTYP.EQ.NBLSSTSA.OR.
     &   IBSTYP.EQ.NBLSSTAS    ))            THEN
          LLPRINT = .FALSE.
        ELSE
          LLPRINT = .TRUE.
        ENDIF


!*          2.8.4        CHECK FORMAT

 284    CONTINUE
        LLFAIL  = .FALSE.
        CALL BUFRFOT(IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &   IDIM1,IDIM2,
     &   KTDLST,ITDLEN,KTDEXP,ITDEXL,
     &   CDNAMES,CDUNITS,CDVALS,PVALUES,
     &   LLFAIL,LLPRINT                          )

!*          2.8.5        IF FAILED CHECK IF HIGH SYNOP

        IF(LLFAIL)     THEN
          IF(LLSWAPST)        THEN
            WRITE(NOUT,'(''0SUBROUTINE ISPLITR; BUFR SUBTYPE'',
     &       '' CHANGE DID NOT HELP'')')
            IF(LFBCFAIL)         THEN
               CALL ENDRUN
            ENDIF
          ENDIF
          IF(IBOTYP.EQ.NBOTLSUR)          THEN
            IF(IBSTYP.EQ.NBLSSTSY)          THEN
              IBSTYP = NBLSSTH1
            ELSEIF(IBSTYP.EQ.NBLSSTSA)     THEN
              IBSTYP = NBLSSTH2
            ELSEIF(IBSTYP.EQ.NBLSSTAS)     THEN
              IBSTYP = NBLSSTH3
            ELSE
              IF(LFBCFAIL)         THEN
                CALL ENDRUN
              ENDIF
            ENDIF
            LLSWAPST = .TRUE.
            WRITE(NOUT,'(''0SUBROUTINE ISPLITR; BUFR SUBTYPE'',
     &       '' CHANGE'')')
            WRITE(NOUT,'('' INPUT BUFR SUBTYPE: '',I10)') IBSTYPSV
            WRITE(NOUT,'('' NEW BUFR SUBTYPE  : '',I10)') IBSTYP
            CALL BUOCTMAP(NOUT,
     &       'CODETOSQ',IBOTYP ,IBSTYP,IBOTSQNO,IBSTSQNO)
            LLPRINT = .TRUE.
            GO TO 284
          ELSE
            IF(LFBCFAIL)         THEN
              CALL ENDRUN
            ENDIF
          ENDIF
        ENDIF

!*          2.8.6        SPLIT THEM UP

 286    CONTINUE
        IFIRST  = 1
        ILAST   = KSUP(NSP006)
        IBUFOL  = NPBFLI

!*          2.8.6.1      FIND OUT/STORE NECESSERY SPLIT PARAMETERS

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
        IF(LBSSPLIT)                             GO TO 2862
        CALL PRESPLIT(INEXTBMI,IDATA,
     &   IPLAT,IPLON,
     &   IPYEAR,IPMON,IPDAY,IPHOUR,IPMIN,IPSEC,
     &   IPSTID,IPSTID2,ISTY,
     &   KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY ,
     &   ISUPO,ISEC0O,ISEC1O,ISEC2O,ISEC3O,ISEC4O,IKEYO,
     &   KTDLST ,ITDLEN ,KTDEXP ,ITDEXL ,
     &   ITDLSTO,ITDLENO,ITDEXPO,ITDEXLO,
     &   CDNAMES,IDIM1,IDIM2                            )

!*          2.8.6.2      BUFR SOFTWARE SPLIT

2862    CONTINUE
        IF(.NOT.LBSSPLIT)                        GO TO 2863
        DO JSIN = IFIRST , ILAST
          IBUFOL  = NPBFLI
          IERR    = 0
          ISIN    = JSIN
          CALL BUCOMP(ISIN  ,ISIN   ,
     &     KSUP  ,KSEC0  ,KSEC1 ,KSEC2  ,KSEC3,
     &     KSEC4 ,IDIM1 ,CDNAMES,CDUNITS,NPVALS,PVALUES,
     &     CDVALS,ITDLEN,KTDLST ,ITDEXL ,KTDEXP,
     &     IBUFOL,IBUFO ,IERR)
          IF(IERR.NE.0)               THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE ISPLITR'')')
            WRITE(NOUT,'('' ERROR SPLITTING COMPRESED'',
     &                   '' BUFR MESSAGE'')')
            WRITE(NOUT,'('' ERROR         :'',I10)') IERR
            WRITE(NOUT,'('' BUFR MES. NO. :'',I10)') INEXTBMI
            WRITE(NOUT,'('' REPORT NO.    :'',I10)') ISIN
            WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') IBOTYP
            WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') IBSTYP
            CALL ENDRUN
          ENDIF
          IF(LLADDREP)                THEN
            IUNIT  = NTEMPBF(ISLOT)
            CLUNIT = CTEMPBF(ISLOT)
            CALL ADDBUFRR(ZBUFO   ,IBUFO   ,IBUFOL  ,
     &                    ISLOT   ,IUNIT   ,CLUNIT  ,
     &                    POGLOBUF,KOGLOBUF,KOGLBUFP,
     &                    KOBUFMEL,KOBUFARL,KNOOBUFM )
          ENDIF
        ENDDO
        GO TO 287

!*          2.8.6.3      OUR SPLIT

2863    CONTINUE
        CALL SPLITCR(ISLOT,IFIRST,ILAST,
     &   IPLAT,IPLON,
     &   IPYEAR,IPMON,IPDAY,IPHOUR,IPMIN,IPSEC,
     &   IPSTID,IPSTID2,ISTY,
     &   LLADDREP,INEXTBMI,IBUFO,ZBUFO,IBUFOL,
     &   IDATA,ZDATA,
     &   KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY ,
     &   ISUPO,ISEC0O,ISEC1O,ISEC2O,ISEC3O,ISEC4O,IKEYO,
     &   ZSUPO,ZSEC0O,ZSEC1O,ZSEC2O,ZSEC3O,ZSEC4O,ZKEYO,
     &   KTDLST ,ITDLEN ,KTDEXP ,ITDEXL ,
     &   ITDLSTO,ITDLENO,ITDEXPO,ITDEXLO,
     &   ZTDLSTO,        ZTDEXPO,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2,
     &   POGLOBUF,KOGLOBUF,KOGLBUFP,
     &   KOBUFMEL,KOBUFARL,KNOOBUFM                    )

!*          2.8.7       UPDATE COUNTERS

 287    CONTINUE
        KBUREPC(IBSTSQNO,IBOTSQNO) = KBUREPC(IBSTSQNO,IBOTSQNO) +
     &   KSUP   (NSP006)

!*          2.9         WRITE OUT/UPDATE

      ELSE

!*          2.9.1       WRITE OUT

        IF(LLADDREP)                THEN
          IUNIT  = NTEMPBF(ISLOT)
          CLUNIT = CTEMPBF(ISLOT)
          CALL ADDBUFRR(PBUFI   ,KBUFI   ,ILENI   ,
     &     ISLOT   ,IUNIT   ,CLUNIT  ,
     &     POGLOBUF,KOGLOBUF,KOGLBUFP,
     &     KOBUFMEL,KOBUFARL,KNOOBUFM )
        ENDIF

!*          2.9.2       UPDATE COUNTERS

        KBUREPS(IBSTSQNO,IBOTSQNO) = KBUREPS(IBSTSQNO,IBOTSQNO) +
     &   KSUP   (NSP006)
      ENDIF
    

!*          2.10        GO FOR NEXT REPORT ON THE FILE

 2100 CONTINUE
      INEXTBML  = INEXTBML + 1
      INEXTBMI  = INEXTBMI + 1
      GO TO 230

!*          2.11        GO FOR NEXT FILE

 2110 CONTINUE
      GO TO 220
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

 3    CONTINUE
      RETURN
      END SUBROUTINE ISPLITR
