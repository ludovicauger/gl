SUBROUTINE GETRAIN(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSBPOS,&
                   &KN,PVALUES,CDNAMES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,KOFFSET,&
                   &PRAIN,KRAFLG,PRAPR,KRPFLG,LDBISCVT)

!**** SUBROUTINE GETRAIN - GET RAIN, ITS DURATION AND THEIR FLAGS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET RAIN, ITS DURATION AND THEIR FLAGS BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETRAIN(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,CDNAMES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PRAIN,KRAFLG,PRAPR,KRPFLG,LDBISCVT)
!     WHERE:
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR CODE TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KFLPOS  = FLAG POS.
!            KSBPOS  = SUB. VALUES POS.
!            KN      = BUFR REPORT SQ. NO.  
!            KBCDSQNO= BUFR CODE TYPE SQ. NO.
!            PVALUES = EXPANDED VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDQC    = QC INDICATOR
!            LDBIAS  = BIAS CORRECTION IND.
!            KOFFSET = LOOKUP TABLE OFFSET
!            PRAIN   = RAIN
!            KRAFLG  = RAIN FLAG
!            PRAPR   = TIME PERIOD FOR RAIN INFO.
!            KRPFLG  = TIME PERIOD FOR RAIN INFO. FLAG
!            LDBISCVT= BIAS CORRECTED VALUE TAKEN SWITCH

!        GETRAIN IS CALLED BY SUBROUTINE LANSUIN

!     METHOD
!     ------

!        THE OBSERVED SNOW AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPELEM   ,NBRAIPOS
USE YOMBOCTP , ONLY : NBOTLSUR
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
INTEGER_M :: KRAFLG
INTEGER_M :: KRPFLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBISCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL_B :: PRAIN
REAL_B :: PRAPR

CHARACTER*(*)CDNAMES(NPELEM)

!-----------------------------------------------------------------------

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)     ,    KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IRAFLG, IRAIN, IRPFLG, ITR, KBP, KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LDBIASCVT

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZRAIN, ZRAPR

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

IRAIN  =  NBRAIPOS(KBCDSQNO         )
IF(IRAIN == NMDI)                      THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRAIN'')')
  WRITE(NOUT,'('' RAIN POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETRAIN')
ENDIF

ZRAIN  = RMDI
IRAFLG =    0
ZRAPR  = RMDI
IRPFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

IF(KBOBTYP == NBOTLSUR)                THEN

!*          1.1         RAIN

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IRAIN ,&
   &ZRAIN ,IRAFLG,LDBIASCVT)
  PRAIN  = ZRAIN
  KRAFLG = IRAFLG

!*          1.2         RAIN DURATION

  READ(CDNAMES(IRAIN)(26:27),'(I2.2)') ITR
  ZRAPR  = ITR
  PRAPR  = ZRAPR
  KRPFLG = IRPFLG
!*
!-----------------------------------------------------------------------

!        2.             OTHER OBS. TYPES
!                       ----------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRAIN'')')
  WRITE(NOUT,'('' RAIN INFORMATION IS ASSUMED TO BE ONLY'',&
   &'' PRESENT IN LAND SURFACE OBSERVATIONS'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETRAIN')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE GETRAIN
