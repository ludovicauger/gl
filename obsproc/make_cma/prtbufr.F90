SUBROUTINE PRTBUFR(KFIRST,KLAST,&
                   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, &
                   &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
                   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!**** SUBROUTINE PRTBUFR - BUFR REPORT PRINT

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        PREPARATION AND PRINT OUT OF BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL PRTBUFR(KFIRST,KLAST,
!                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                     KTDLST,KTDLEN,KTDEXP,KTDEXL,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
!     WHERE:
!            KFIRST  = UNEXPANDED BUFR REPORT(S)
!            KLAST   = LEN. OF BUFR REPORT(S)
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            KTDLST  = NON EXPANDED DESCRIPTORS
!            KTDLEN  = LEN. OF KTDLST
!            KTDEXP  = EXPANDED DESCRIPTORS
!            KTDEXL  = LEN. OF KTDEXP
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  =
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2

!        PRTBUFR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        REQUESTED BUFR REPORT PRINT.

!     EXTERNALS
!     ---------

!        BUPRS0  - PRINT SECTION 0
!        BUPRS1  - PRINT SECTION 1
!        BUPRS2  - PRINT SECTION 2
!        BUPRS3  - PRINT SECTION 3
!        BUPRT   - PRINT VALUES
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,&
            &NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,&
            &NPCVALS
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KFIRST
INTEGER_M :: KLAST
INTEGER_M :: KTDEXL
INTEGER_M :: KTDLEN

CHARACTER*(*)CDNAMES (NPELEM )

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS (NPELEM )

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS  (NPCVALS)


!-----------------------------------------------------------------------

REAL_B ::PVALUES (NPVALS )

!-----------------------------------------------------------------------

INTEGER_M ::&
 &KSUP   (NPSUP )   ,   KSEC0  (NPSEC0)    ,    KSEC1 (NPSEC1)&
 &,KSEC2  (NPSEC2)   ,   KSEC3  (NPSEC3)    ,    KSEC4 (NPSEC4)&
 &,KKEY   (NPKEY )&

 &,KTDLST (NPELEM)   ,   KTDEXP (NPELEM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, KBP, KVAL, KVAR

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
!*
!-----------------------------------------------------------------------

!        1.        PRESET
!                  ------

!*
!-----------------------------------------------------------------------

!        2.        PRINT BUFR REPORT AND SECTIONS
!                  ------------------------------


!*          2.1    SECTION 0

CALL BUPRS0(KSEC0)

!*          2.2    SECTION 1

CALL BUPRS1(KSEC1)

!*          2.3    EXPAND AND PRINT REPORTS DATA BASE (RDB) KEY

CALL BUPRS2(KSUP,KKEY)

!*          2.4    PRINT BUFR DESCRIPTORS

CALL BUPRS3(KSEC3,KTDLEN,KTDLST,KTDEXL,KTDEXP,NPELEM,CDNAMES)

!*          2.5    PRINT BUFR DATA
IERR  =0
CALL BUPRT(0,KFIRST,KLAST,KDIM1,CDNAMES,CDUNITS,CDVALS,NPVALS,&
           &PVALUES,KSUP,KSEC1,IERR)
IF(IERR /= 0) THEN
  WRITE(NOUT,'('' ERROR PRINTING VALUES'')')
  WRITE(NOUT,'('' IERR = '',I10)') IERR
  CALL ABOR1('SUBROUTINE PRTBUFR')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

RETURN
END SUBROUTINE PRTBUFR
