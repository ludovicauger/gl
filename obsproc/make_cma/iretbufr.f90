      SUBROUTINE IRETBUFR(CDRUN,KBUFREP,PBUFREP,KBUPROR,KBUREPR,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &                    KTDLST,KTDEXP,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,
     &                    PGLOBBUF,KGLOBBUF,KBUFARL,KGLBUFP,KBUFMEL,
     &                    KNOIBUFM,KBUMUQNF,KBUMUQNT                )

!**** SUBROUTINE IRETBUFR - BUFR REPORT RETRIEVAL

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        RETRIEVAL OF BUFR REPORT(S)

!**   INTERFACE
!     ---------

!        CALL IRETBUFR(CDRUN,KBUFREP,PBUFREP,KBUPROR,KBUREPR,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                      KTDLST,KTDLEN,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,
!                      PGLOBBUF,KGLOBBUF,KBUFARL,KGLBUFP,KBUFMEL,
!                      KNOIBUFM,KBUMUQNF,KBUMUQNT                )
!     WHERE:
!            CDRUN   = RUN TYPE
!            KBUFREP = UNEXPANDED BUFR REPORT(S)
!            PBUFREP = UNEXPANDED BUFR REPORT(S)
!            KBUPROR = ACCUMULATION ARRAY FOR NO. OF PROCESSED REPS.
!            KBUREPR = ACCUMULATION ARRAY FOR NO. OF RETREIVED REPS.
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
!            CDVALS  = EXPANDED VALUES (CHARACTER)
!            PGLOBBUF= GLOBAL BUFR OBS. ARRAY
!            KGLOBBUF= GLOBAL BUFR OBS. ARRAY

!        IRETBUFR IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        RETRIEVAL OF BUFR REPORT(S) FOR REQUESTED OBS./CODE TYPE AND
!     AREA. BEFORE CALLING THIS ROUTINE ONE HAS TO GET HOLD OF A BUFR
!     REPORT.

!     EXTERNALS
!     ---------

!        BUS012  - BUFR SECTIONS 0,1,2 AND SUPPLEMENTATY ARRAY
!        ENDRUN  - ABORT
!        BUOCTMAP- MAP OBS./CODE TYPE
!        RETBUFR - PRINT BUFR REPORT
!        IOREQ   - IO

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXGRBUL ,
     &            NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPCVALS  ,NBUFRED  ,NPBUFRE  ,LBUFRFC  ,
     &            LIBUFMER ,LBFCFAIL
      USE YOMGLP   , ONLY : NO6HTSL  ,NOBFPTS
      USE COMSUP   , ONLY : NSP006
      USE COMSEC0  , ONLY : NS0003
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE YOMBOCTP , ONLY : NBOTLSUR ,NBLSSTSY ,NBLSSTH1 ,NBLSSTSA ,
     &            NBLSSTH2 ,NBLSSTAS ,NBLSSTH3
      USE PARDIA   , ONLY : JPMXSRLL
      USE COMDIA   , ONLY : NBURAN1  ,NBURAN2  ,NSKIPBR
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMCIOD  , ONLY : CBUGRE
      USE YOMIOD   , ONLY : NOUT     ,NBUGRE   ,NIORQTYP ,NFILETYP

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
     & PVALUES (NPVALS  )  ,   PBUFREP(NPBFLI)

     & ,PGLOBBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFREP (NPBFLI       )

     & ,KSUP    (NPSUP        )  ,  KSEC0  (NPSEC0)   ,   KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2       )  ,  KSEC3  (NPSEC3)   ,   KSEC4 (NPSEC4)
     & ,KKEY    (NPKEY        )

     & ,KTDLST  (NPELEM       )  ,  KTDEXP (NPELEM)

     & ,KBUPROR (NMXBST,NMXBOT)  ,  KBUREPR(NMXBST,NMXBOT)

     & ,KGLOBBUF(NMXGIBUL     )

     & ,KBUFMEL (NMXBR        )

#include "stmfun.h"

!        1.             PRE-HANDLE BUFR
!                       ---------------


!*          1.0         BUFR MESSAGES TO BE PROCESSED

      IF(LIBUFMER)                     THEN
        WRITE(NOUT,'(''0SUBROUTINE IRETBUFR;'',
     &   '' BUFR MESSAGES IN MEMORRY'')')
        WRITE(NOUT,'('' NO. MESSAGES:'',I10)')      KNOIBUFM
        WRITE(NOUT,'('' MESSAGES NOS.'',
     &   '' FROM:'',I10,'' TO:'',I10)') KBUMUQNF,KBUMUQNT
      ENDIF

!*          1.1         PRE SET

      INEXTBML = 1
      INEXTBMI = INEXTBML
      IF(LIBUFMER)                     THEN
        INEXTBMI = KBUMUQNF
      ENDIF

!*          1.2         PRE SET SWITCHES/PARAMETERS

      ITDLEN  =NPELEM
      ITDEXL  =NPELEM

!*          1.3         PRE-SET INPUT GLOBAL BUFR ARRAY PARAMETERS


!*          1.4         PRE-SET BUFR REPORT ARRAY

      DO J0 = 1 , NPBFLI
        KBUFREP(J0) = 0
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             READ BUFR REPORT IN
!                       -------------------

      IPASSSL = 0
      IREPUQN = 0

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
      CALL GETIBUFR(PBUFREP ,KBUFREP ,ILEN   ,
     &              PGLOBBUF,KGLOBBUF,KBUFARL,KGLBUFP,
     &              KBUFMEL ,KNOIBUFM,INEXTBML,
     &              IPASSSL ,IPASSFL ,LLFILE ,LLEND   )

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
     &   INEXTBMI.LE.NBURAN2     )    THEN
        ILENIN = ILEN
        ILENOUT= ILENIN
        IUNIT  = NBUGRE
        CLUNIT = CBUGRE
        IBGRUNT= 0
        IORQTYP  = NIORQTYP(21)
        CLFILEN  = 'BUFR'
        IFILETYP = NFILETYP( 3)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   KBUFREP,ILENIN,ILENOUT,IBGRUNT)
!    1              PBUFREP,ILENIN,ILENOUT,IBGRUNT)
        IF(IBGRUNT.NE.-1)                 THEN
          WRITE(NOUT,'('' WARNING IN SUBROUTINE IRETBUFR'')')
          WRITE(NOUT,'('' IO PROBLEM ON DEBUGGING FILE'')')
        ENDIF
      ENDIF

!*          2.3.7       CHECK IF REPORT TO BE SKIPPED

      IC = 0
 2371 CONTINUE
      IC = IC + 1
      IF(IC.GT.JPMXSRLL)                           GO TO 240
      IF(NSKIPBR(IC).NE.0)         THEN
        IF(INEXTBMI.EQ.NSKIPBR(IC))  THEN
          WRITE(NOUT,'(''0SUBROUTINE IRETBUFR'')')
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
      CALL EXPBUFSC(INEXTBMI,KBUFREP,PBUFREP,ILEN,
     &               KSUP,KSEC0,KSEC1,KSEC2,
     &               LLFAIL,IERR                 )

!*          2.4.1       CHECK BUFR EDITION

      DO JBE = 1 , NPBUFRE
        IF(KSEC0(NS0003).EQ.NBUFRED(JBE))            THEN
          GO TO 250
        ENDIF
      ENDDO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE IRETBUFR'')')
      WRITE(NOUT,'('' NOT EXPECTED BUFR EDITION'')')
      WRITE(NOUT,'('' FOUND BUFR EDITION   :'',I3)') KSEC0(NS0003)
      CALL ENDRUN

!*          2.5         GET BUFR OBS./CODE TYPE

 250  CONTINUE
      IBOTYP   = KSEC1   (NS1006)
      IBSTYP   = KSEC1   (NS1007)
      IBSTYPSV = IBSTYP

!*          2.5.1       GET BUFR OBS./CODE TYPE

      LLBUFRFC = LBUFRFC
      IF(IBOTYP.EQ.NBOTLSUR)               THEN
        LLBUFRFC = .TRUE.
      ENDIF

!*          2.6         BUFR ARRAYS DIMENSIONS

      IDIM2  = KSUP    (NSP006)
      IDIM1  = NPVALS/IDIM2

!*          2.7         ACCOUNT FOR PROCESSED REPORTS

      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)  
      KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) + 
     &                             KSUP   (NSP006)

!*          2.8         EXPAND IT

      LLSWAPST = .FALSE.
      LLWDEBUG = .TRUE.
      CALL EXPBUFR(KBUFREP,PBUFREP,ILEN,LLWDEBUG,INEXTBMI,
     &             KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &             KTDLST,ITDLEN,KTDEXP,ITDEXL,
     &             PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)

!*          2.8.1        SEE IF FORMAT CHECKING ON

      IF(.NOT.LLBUFRFC)                               GO TO 290

!*          2.8.2        PRESET FORMAT CHECKING

      IF(IBOTYP.EQ.NBOTLSUR.AND.
     &   (IBSTYP.EQ.NBLSSTSY.OR.
     &    IBSTYP.EQ.NBLSSTSA.OR.
     &    IBSTYP.EQ.NBLSSTAS    ))            THEN
        LLPRINT = .FALSE.
      ELSE
        LLPRINT = .TRUE.
      ENDIF

!*          2.8.3        CHECK FORMAT

 283  CONTINUE
      LLFAIL  = .FALSE.
      CALL BUFRFOT(IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO,
     &             KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &             IDIM1,IDIM2,
     &             KTDLST,ITDLEN,KTDEXP,ITDEXL,
     &             CDNAMES,CDUNITS,CDVALS,PVALUES,
     &             LLFAIL,LLPRINT                         )

!*          2.8.4        IF FAILED CHECK IF HIGH SYNOP

      IF(LLFAIL)     THEN
        IF(LLSWAPST)        THEN
          WRITE(NOUT,'(''0SUBROUTINE IRETBUFR; BUFR SUBTYPE'',
     &     '' CHANGE DID NOT HELP'')')
          IF(LBFCFAIL)         THEN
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
            IF(LBFCFAIL)         THEN
              CALL ENDRUN
            ENDIF
          ENDIF
          LLSWAPST = .TRUE.
!           WRITE(NOUT,'(''0SUBROUTINE IRETBUFR; BUFR SUBTYPE'',
!    1                   '' CHANGE'')')
!           WRITE(NOUT,'('' INPUT BUFR SUBTYPE: '',I10)') IBSTYPSV
!           WRITE(NOUT,'('' NEW BUFR SUBTYPE  : '',I10)') IBSTYP
          CALL BUOCTMAP(NOUT,
     &     'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)
          LLPRINT = .TRUE.
          GO TO 283
        ELSE
          IF(LBFCFAIL)         THEN
            CALL ENDRUN
          ENDIF
        ENDIF
      ENDIF

!*          2.8.5        IF SUBTYPE CHANGED

      IF(LLSWAPST)        THEN
        CALL BUOCTMAP(NOUT,
     &   'CODETOSQ',IBOTYP,IBSTYPSV,IBOTSQNO,IBSTSQNO)  
        KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) - 
     &   KSUP   (NSP006)
        CALL BUOCTMAP(NOUT,
     &   'CODETOSQ',IBOTYP,IBSTYP,IBOTSQNO,IBSTSQNO)  
        KBUPROR(IBSTSQNO,IBOTSQNO) = KBUPROR(IBSTSQNO,IBOTSQNO) + 
     &   KSUP   (NSP006)
      ENDIF

!*          2.9         RETREIVE IT

 290  CONTINUE
      ISTART = 1
      IEND   = KSUP    (NSP006)
      CALL RETBUFR(ISTART,IEND,
     &             KBUREPR,KBUFREP,PBUFREP,ILEN,
     &             IBOTYP,IBSTYP,INEXTBMI,
     &             KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &             KTDLST,ITDLEN,KTDEXP,ITDEXL,
     &             PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)

!*          2.10        GO FOR NEXT REPORT ON THE FILE

 2100 CONTINUE
      INEXTBML  = INEXTBML + 1
      INEXTBMI  = INEXTBMI + 1
      GO TO 230

!*          2.11        GO FOR NEXT FILE

 2110 CONTINUE
      GO TO 220

!*          2.12        EXIT

!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

 3    CONTINUE
      RETURN
      END SUBROUTINE IRETBUFR
