SUBROUTINE GETEUWI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,KOFFSET,&
                   &PUWI,KUWIFLG,LDBIASCVT)

!**** SUBROUTINE GETEUWI - GET ESA UWI AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET ESA UWI AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETEUWI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PUWI,KUWIFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KFLPOS   = FLAG POS. ARRAY
!            KSBPOS   = SUB. VALUES POS. ARRAY
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC INDICATOR
!            LDBIAS   = BIAS CORRECTION INDICATOR
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PUWI     = UWI
!            KUWIFLG  = UWI FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETEUWI IS CALLED BY SUBROUTINES SCATSIN

!     METHOD
!     ------

!        THE "OBSERVED" UWI AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBUWIPOS
USE YOMBOCTP , ONLY : NBOTERS1
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,RMDI     ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBCDSQNO
INTEGER_M :: KBCDTYP
INTEGER_M :: KBOBTYP
INTEGER_M :: KBOTSQNO
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KN
INTEGER_M :: KOFFSET
INTEGER_M :: KUWIFLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL_B :: PUWI

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IUWI, IUWIFLG, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZUWI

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

!        0.             PRESET
!                       ------

IUWI   =  NBUWIPOS(KBCDSQNO         )
IF(IUWI  /= NMDI)       THEN
  IUWI    = IUWI  + KOFFSET
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETEUWI'')')
  WRITE(NOUT,'('' UWI POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETEUWI')
ENDIF

ZUWI    = RMDI
IUWIFLG =   0
!*
!-----------------------------------------------------------------------

!        2.             SCATTEROMETAR
!                       -------------

IF(KBOBTYP == NBOTERS1)               THEN

!*          2.1         UWI

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IUWI  ,&
   &ZUWI  ,IUWIFLG,LDBIASCVT)
  PUWI    = ZUWI
  KUWIFLG = IUWIFLG
!*
!-----------------------------------------------------------------------

!        3.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETEUWI'')')
  WRITE(NOUT,'('' UNEXPECTED BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETEUWI')
ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

RETURN
END SUBROUTINE GETEUWI
