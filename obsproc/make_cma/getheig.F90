SUBROUTINE GETHEIG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,KOFFSET,&
                   &PHEIG,KHEFLG,LDBIASCVT)

!**** SUBROUTINE GETHEIG - GET HEIGHT AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET HEIGHT AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETHEIG(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PHEIG,KHEFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KFLPOS   = FLAG POS.
!            KSBPOS   = SUB. VALUES POS.
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC INDICATOR
!            LDBIAS   = BIAS CORRECTION IND.
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PHEIG    = HEIGHT
!            KHEFLG   = HEIGHT FLAG
!            LDBIASCVT= HEIGHT FLAG

!        GETHEIG IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE OBSERVED HEIGHT AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBHAIPOS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBOTSATS ,&
            &NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,RMDI     ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDSQNO
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBOTSQNO
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KHEFLG
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KOFFSET

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PHEIG

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KFLPOS (KDIM1,KDIM2)     ,    KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IHEFLG, IHEIP, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG, ZHEIG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

IHEIP  =  NBHAIPOS(KBCDSQNO,KBOTSQNO)
IF(IHEIP /= NMDI)       THEN
  IHEIP   = IHEIP + KOFFSET
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEIG'')')
  WRITE(NOUT,'('' HEIGHT POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETHEIG')
ENDIF

ZHEIG  = RMDI
IHEFLG =    0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

IF(KBOBTYP == NBOTLSUR)                THEN
!*
!-----------------------------------------------------------------------

!        2.             AIREPS
!                       ------

ELSEIF(KBOBTYP == NBOTAIRE)           THEN
!*
!-----------------------------------------------------------------------

!        3.             SATOBS
!                       ------

ELSEIF(KBOBTYP == NBOTSATO)               THEN
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

ELSEIF(KBOBTYP == NBOTUPAS)               THEN

!*          4.1         HEIGHT

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IHEIP ,&
   &ZHEIG ,IHEFLG,LDBIASCVT)
  PHEIG  = ZHEIG
  KHEFLG = IHEFLG
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

ELSEIF(KBOBTYP == NBOTSATS)               THEN

!*          5.1         HEIGHT

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IHEIP ,&
   &ZHEIG ,IHEFLG,LDBIASCVT)
  PHEIG  = ZHEIG
  KHEFLG = IHEFLG
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

ELSEIF(KBOBTYP == NBOTSSUR)               THEN
!*
!-----------------------------------------------------------------------

!        7.             PAOB
!                       ----

ELSEIF(KBOBTYP == NBOTPAOB)               THEN
!*
!-----------------------------------------------------------------------

!        8.             SCATTEROMETAR
!                       -------------

ELSEIF(KBOBTYP == NBOTERS1)               THEN
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEIG'')')
  WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETHEIG')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

RETURN
END SUBROUTINE GETHEIG
