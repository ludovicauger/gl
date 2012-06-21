SUBROUTINE GETWMLE(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,KOFFSET,PMLE,KMLEFLG  )

!**** SUBROUTINE GETWMLE - GET ESA MLE AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET ESA MLE AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETWMLE(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,PMLE,KMLEFLG  )
!     WHERE:
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR CODE TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KFLPOS  = FLAG POS. ARRAY
!            KSBPOS  = SUB. VALUES POS. ARRAY
!            KN      = BUFR REPORT SQ. NO.  
!            KBCDSQNO= BUFR CODE TYPE SQ. NO.
!            PVALUES = EXPANDED VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDQC    = QC INDICATOR
!            LDBIAS  = BIAS CORRECTION INDICATOR
!            KOFFSET = LOOKUP TABLE OFFSET
!            PMLE    = MLE
!            KMLEFLG = MLE FLAG

!        GETWMLE IS CALLED BY SUBROUTINES SCATSIN

!     METHOD
!     ------

!        THE "OBSERVED" MLE AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBMLEPOS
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
INTEGER_M :: KMLEFLG
INTEGER_M :: KN
INTEGER_M :: KOFFSET

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL_B :: PMLE

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMLE, IMLEFLG, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZMLE

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM

!     LOCAL LOGICAL VARIABLES
LOGICAL LDBIASCVT   !LDBIASCVT = BIAS CORRECTED VALUE TAKEN SWITCH

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

IMLE   =  NBMLEPOS(KBCDSQNO         )
IF(IMLE  /= NMDI)       THEN
  IMLE    = IMLE  + KOFFSET
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETWMLE'')')
  WRITE(NOUT,'('' MLE POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETWMLE')
ENDIF

ZMLE    = RMDI
IMLEFLG =   0
!*
!-----------------------------------------------------------------------

!        2.             SCATTEROMETAR
!                       -------------

IF(KBOBTYP == NBOTERS1)               THEN

!*          2.1         MLE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IMLE  ,&
   &ZMLE  ,IMLEFLG, LDBIASCVT)
  PMLE    = ZMLE
  KMLEFLG = IMLEFLG
!*
!-----------------------------------------------------------------------

!        3.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETWMLE'')')
  WRITE(NOUT,'('' UNEXPECTED BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETWMLE')
ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

RETURN
END SUBROUTINE GETWMLE
