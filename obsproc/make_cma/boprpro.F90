SUBROUTINE BOPRPRO(KBUFREP,PBUFREP,KBUFLEN,&
                   &KBOBTYP,KBCDTYP,KREPUQN,&
                   &KPLAT,KPLON,&
                   &KPYEAR,KPMON,KPDAY,KPHOUR,KPMIN,KPSEC,&
                   &KPSTID,KPSTID2,KSTY,&
                   &KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY ,&
                   &KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO ,&
                   &PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO,&
                   &KTDLST ,KTDLEN ,KTDEXP ,KTDEXL ,&
                   &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
                   &PTDLSTO,        PTDEXPO,&
                   &KDATA,PDATA,&
                   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2    )

!**** SUBROUTINE BOPRPRO - PROCESS INPUT BUFR DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT BUFR DATA

!**   INTERFACE
!     ---------

!        CALL BOPRPRO(CDRUN   ,KBUFREP ,PBUFREP ,KBUFSPL ,PBUFSPL ,
!                     KSUP    ,KSEC0   ,KSEC1   ,KSEC2   ,KSEC3   ,
!                     KSEC4   ,KKEY    ,KTDLST  ,KTDEXP  ,PVALUES ,
!                     CDNAMES ,CDUNITS ,CDVALS  ,
!                     PIGLOBUF,KIGLOBUF,KIBUFARL,KIGLBUFP,KIBUFMEL,
!                     KNOIBUFM,KBUMUQNF,KBUMUQNT,
!                     POGLOBUF,KOGLOBUF,KOBUFARL,KOGLBUFP,KOBUFMEL,
!                     KNOOBUFM,KBUPROR ,KBUREPE ,KBUREPR ,
!                     PREPORT ,PHEADER ,PBODYE  ,KREPORT ,KHEADER ,
!                     KBODYE  ,
!                     POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
!                     KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL  )
!     WHERE:
!           CDRUN    = RUN TYPE
!           KBUFREP  = BUFR REPORT(S)
!           pBUFREP  = BUFR REPORT(S)
!           KBUFSPL  =
!           PBUFSPL  =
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
!           KIGLBUFP =
!           KIBUFMEL =
!           KNOIBUFM =
!           KBUMUQNF =
!           KBUMUQNT =
!           POGLOBUF = OUTPUT GLOBAL BUFR ARRAY
!           KOGLOBUF = OUTPUT GLOBAL BUFR ARRAY
!           KOGLBUFP =
!           KOBUFMEL =
!           KNOOBUFM =
!           KBUPROR  =
!           KBUREPE  =
!           KBUREPR  =
!           PREPORT  = CMA REPORT
!           PHEADER  = CMA HEADER
!           PBODYE   = CMA BODY ENTRY
!           KREPORT  = CMA REPORT
!           KHEADER  = CMA HEADER
!           KBODYE   = CMA BODY ENTRY
!           POGLOCMA = GLOBAL CMA ARRAY
!           KOGLOCMA = GLOBAL CMA ARRAY
!           KOGLCMAP =
!           KNOOCMAM =
!           KMXCMARL =
!           KCMPRORk =
!           KCMREPE  =
!           KCMREPR  =
!           KCMREPL  =

!        BOPRPRO IS CALLED BY SCANBUFR

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, LOOPING OVER INPUT BUFR FILES
!     IS STARTED. ONCE THE BUFR SECTIONS 0, 1 AND 2 ARE DECODED
!     AN APPROPRIATE ROUTINE IS CALLED.

!     EXTERNALS
!     ---------

!        GETIBUFR- GET INPUT BUFR OBS.
!        IOREQ   - IO FOR OBSERVATIONS
!        EXPBUFSC- DECODE BUFR SECTIONS 0,1 AND 2
!        BUOCTMAP- MAP BUFR OBS./CODE TYPE TO SQ. NOS.
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,&
            &NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,LBUFRFC  ,&
            &LBFCFAIL
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBUFLEN
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KPDAY
INTEGER(KIND=JPIM) :: KPHOUR
INTEGER(KIND=JPIM) :: KPLAT
INTEGER(KIND=JPIM) :: KPLON
INTEGER(KIND=JPIM) :: KPMIN
INTEGER(KIND=JPIM) :: KPMON
INTEGER(KIND=JPIM) :: KPSEC
INTEGER(KIND=JPIM) :: KPSTID
INTEGER(KIND=JPIM) :: KPSTID2
INTEGER(KIND=JPIM) :: KPYEAR
INTEGER(KIND=JPIM) :: KREPUQN
INTEGER(KIND=JPIM) :: KSTY
INTEGER(KIND=JPIM) :: KTDEXL
INTEGER(KIND=JPIM) :: KTDEXLO
INTEGER(KIND=JPIM) :: KTDLEN
INTEGER(KIND=JPIM) :: KTDLENO

CHARACTER*(*)CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::&
 &PBUFREP (KBUFLEN    )&

 &,PVALUES (KDIM1,KDIM2)&

 &,PSUPO   (NPSUP      )  , PSEC0O (NPSEC0) , PSEC1O(NPSEC1)&
 &,PSEC2O  (NPSEC2     )  , PSEC3O (NPSEC3) , PSEC4O(NPSEC4)&
 &,PKEYO   (NPKEY      )&

 &,PTDLSTO (NPELEM     )  , PTDEXPO(NPELEM)&

 &,PDATA   (NPELEM     )

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::&
 &KBUFREP (KBUFLEN    )&

 &,KSUP    (NPSUP      ) , KSEC0  (NPSEC0       ) , KSEC1 (NPSEC1)&
 &,KSEC2   (NPSEC2     ) , KSEC3  (NPSEC3       ) , KSEC4 (NPSEC4)&
 &,KKEY    (NPKEY      )&

 &,KSUPO   (NPSUP      ) , KSEC0O (NPSEC0       ) , KSEC1O(NPSEC1)&
 &,KSEC2O  (NPSEC2     ) , KSEC3O (NPSEC3       ) , KSEC4O(NPSEC4)&
 &,KEYO    (NPKEY      )&

 &,KTDLST  (NPELEM     ) , KTDEXP (NPELEM       )&

 &,KTDLSTO (NPELEM     ) , KTDEXPO(NPELEM       )&

 &,KDATA   (NPELEM     )

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IBCDSQNO, IBCDTYP, IBOBTYP, IBOTSQNO, KBP, KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFAIL, LLPRINT, LLWDEBUG

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"

!*       1.             PREPARE FOR SPLITTING
!                       ---------------------


!*          1.0         GET OBS./CODE TYPE INFO.

IBOBTYP = KBOBTYP
IBCDTYP = KBCDTYP

!*          1.0.1       MAP BUFR OBS./CODE TYPES IN SQ. NOS.

CALL BUOCTMAP(NOUT,'CODETOSQ',IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO)

!*          1.2         EXPAND BUFR

LLWDEBUG = .TRUE.
CALL EXPBUFR(KBUFREP,PBUFREP,KBUFLEN,LLWDEBUG,KREPUQN,&
             &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
             &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
             &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!*          1.3         TEST FOR EXPECTED FORMAT

IF(.NOT.LBUFRFC)                                 GO TO 140
LLPRINT = .TRUE.
LLFAIL  = .FALSE.
CALL BUFRFOT(IBOBTYP,IBCDTYP,IBOTSQNO,IBCDSQNO,&
             &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
             &KDIM1,KDIM2,&
             &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
             &CDNAMES,CDUNITS,CDVALS,PVALUES,&
             &LLFAIL,LLPRINT                              )
IF(LLFAIL.AND.LBFCFAIL)     THEN
  CALL ABOR1('SUBROUTINE BOPRPRO')
ENDIF

!*          1.4         SAVE/FIND SOME PARAMETERS

140 CONTINUE
CALL PRESPLIT(KREPUQN,KDATA,&
              &KPLAT,KPLON,&
              &KPYEAR,KPMON,KPDAY,KPHOUR,KPMIN,KPSEC,&
              &KPSTID,KPSTID2,KSTY,&
              &KSUP ,KSEC0 ,KSEC1 ,KSEC2 ,KSEC3 ,KSEC4 ,KKEY,&
              &KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO,&
              &KTDLST ,KTDLEN ,KTDEXP ,KTDEXL ,&
              &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
              &CDNAMES,KDIM1,KDIM2                          )
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE BOPRPRO
