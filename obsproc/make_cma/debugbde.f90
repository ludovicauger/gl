SUBROUTINE DEBUGBDE(KBUFREP,PBUFREP,&
                    &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, &
                    &KTDLST,KTDEXP,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS)

!**** SUBROUTINE DEBUGBDE - DEBUG BUFR DECODER

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        BUFR DECODER FAILURE DABUG

!**   INTERFACE
!     ---------

!        CALL DEBUGBDE(KBUFREP,PBUFREP,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                      KTDLST,KTDLEN,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS)
!     WHERE:
!            KBUFREP = UNEXPANDED BUFR REPORT(S)
!            PBUFREP = UNEXPANDED BUFR REPORT(S)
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

!        DEBUGBDE IS CALLED BY SUBROUTINE TOOLS

!     METHOD
!     ------

!        IOREQ    - IO REQUEST
!        EXPBUFSC - EXPAND BUFR SECTIONS
!        EXPBUFR  - EXPAND BUFR REPORT
!        ENDRUN   - ABORT
!        PRTBUFR  - PRINT BUFR REPORT

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,&
            &NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,&
            &NPVALS   ,NPCVALS  ,NBUFRED  ,NPBUFRE
USE COMSUP   , ONLY : NSP006
USE COMSEC0  , ONLY : NS0003
USE COMSEC1  , ONLY : NS1006   ,NS1007
USE COMTOOLS , ONLY : LBUGRE
USE PARDIA   , ONLY : JPMXSRLL
USE COMDIA   , ONLY : NSKIPBR
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMCIOD  , ONLY : CBUGDE   ,CBUGRE
USE YOMIOD   , ONLY : NOUT     ,NBUGDE   ,NBUGRE   ,NIORQTYP ,NFILETYP


IMPLICIT NONE
CHARACTER*(*)CDNAMES(NPELEM )

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM )

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (NPCVALS)


!-----------------------------------------------------------------------

REAL_B ::PVALUES(NPVALS )  ,   PBUFREP(NPBFLI)

!-----------------------------------------------------------------------

INTEGER_M ::&
 &KBUFREP(NPBFLI)&

 &,KSUP   (NPSUP )   ,   KSEC0  (NPSEC0)    ,    KSEC1 (NPSEC1)&
 &,KSEC2  (NPSEC2)   ,   KSEC3  (NPSEC3)    ,    KSEC4 (NPSEC4)&
 &,KKEY   (NPKEY )&

 &,KTDLST (NPELEM)   ,   KTDEXP (NPELEM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBOTYP, IBSTYP, IBUFUNT, IC, IDIM1, IDIM2,&
             &IERR, IFILE, IFILETYP, ILEN, ILENIN, ILENOUT, &
             &IORQTYP, IPASS, ITDEXL, ITDLEN, JBE, KBP, &
             &KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFAIL, LLWDEBUG

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILE, CLFILEN

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             PRE-HANDLE BUFR
!                       ---------------

IF(LBUGRE)     THEN
  IFILE  = NBUGRE
  CLFILE = CBUGRE
ELSE
  IFILE  = NBUGDE
  CLFILE = CBUGDE
ENDIF
IORQTYP  = NIORQTYP(11)
CLFILEN  = 'BUFR'
IFILETYP = NFILETYP( 3)

!*          1.2         PRE SET SWITCHES/PARAMETERS

ITDLEN  =NPELEM
ITDEXL  =NPELEM
!*
!-----------------------------------------------------------------------

!        2.             READ IN BUGGED BUFR REPORT AND TRY TO DECODE IT
!                       -----------------------------------------------

IPASS   = 0

!*          2.1         READ IN

210 CONTINUE
ILENIN = NPBFLI
ILENOUT= ILENIN
CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,&
            &KBUFREP,ILENIN,ILENOUT,IBUFUNT)
!    1            PBUFREP,ILENIN,ILENOUT,IBUFUNT)
IF(IBUFUNT /= -1)                              GO TO 280
!     ILEN = LENGTH(NBUGDE)
ILEN = ILENOUT

!*          2.1.1       UPDATE COUNTER

IPASS = IPASS + 1

!*          2.1.2       CHECK IF REPORT TO BE SKIPPED

IC = 0
2121 CONTINUE
IC = IC + 1
IF(IC > JPMXSRLL)                           GO TO 220
IF(NSKIPBR(IC) /= 0)         THEN
  IF(IPASS   == NSKIPBR(IC))   THEN
    WRITE(NOUT,'(''0SUBROUTINE DEBUGBDE'')')
    WRITE(NOUT,'('' REPORT NO.: '',I10,'' SKIPPED'')')             IPASS
    GO TO 210
  ELSE
    GO TO 2121
  ENDIF
ENDIF

!*          2.2         DECODE BUFR SECTIONS 0,1 AND 2

220 CONTINUE
IERR   = 0
LLFAIL = .TRUE.
CALL EXPBUFSC(IPASS,KBUFREP,PBUFREP,ILEN,&
              &KSUP,KSEC0,KSEC1,KSEC2,&
              &LLFAIL,IERR                  )

!*          2.2.1       CHECK BUFR EDITION

DO JBE = 1 , NPBUFRE
  IF(KSEC0(NS0003) == NBUFRED(JBE))            THEN
    GO TO 230
  ENDIF
ENDDO

WRITE(NOUT,'(''0ERROR IN SUBROUTINE DEBUGBDE'')')
WRITE(NOUT,'('' NOT EXPECTED BUFR EDITION'')')
WRITE(NOUT,'('' FOUND BUFR EDITION   :'',I3)') KSEC0(NS0003)
CALL ABOR1('SUBROUTINE DEBUGBDE')

!*          2.3         GET BUFR OBS./CODE TYPE

230 CONTINUE
IBOTYP = KSEC1   (NS1006)
IBSTYP = KSEC1   (NS1007)

!*          2.4         BUFR ARRAYS DIMENSIONS

IDIM2  = KSUP    (NSP006)
IDIM1  = NPVALS/IDIM2

!*          2.5         EXPAND IT

LLWDEBUG = .FALSE.
CALL EXPBUFR(KBUFREP,PBUFREP,ILEN,LLWDEBUG,IPASS,&
             &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
             &KTDLST,ITDLEN,KTDEXP,ITDEXL,&
             &PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)

!*          2.6         PRINT IT

CALL PRTBUFR(1,1,&
             &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
             &KTDLST,ITDLEN,KTDEXP,ITDEXL,&
             &PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM2)

!*          2.7        GO FOR NEXT ONE

GO TO 210

!*          2.8        EXIT

280 CONTINUE
WRITE(NOUT,'(''0DECODER DEBUGGING; NO. OF REPORTS'',&
             &'' PROCESSED: '',I10)') IPASS
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

RETURN
END SUBROUTINE DEBUGBDE
