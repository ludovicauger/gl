SUBROUTINE RDBRFLG(KBOT,KBST,KBOTSN,KBSTSN,KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,&
                   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!**** SUBROUTINE RDBRFLG - FORM REPORT RDB FLAGS FROM BUFR INFO.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        RDB REPORT FLAGS

!**   INTERFACE
!     ---------

!        CALL RDBRFLG(KBOT,KBST,KBOTSN,KBSTSN,KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,
!                     KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)
!     WHERE:
!            KBOT   = BUFR OBS. TYPE
!            KBST   = BUFR SUBTYPE
!            KBOTSN = BUFR OBS. TYPE SQ. NO.
!            KBSTSN = BUFR SUBTYPE SQ. NO.
!            KFLPOS = FLAG POSITIONS ARRAY
!            KSBPOS = SUB. VALUES POSITIONS ARRAY
!            KN     = BUFR REPORT SQ. NO.
!            PVALUES= EXPANDED VALUES
!            KDIM1  = DIMENSION 1
!            KDIM2  = DIMENSION 2
!            LDQC   = QC PRESENT
!            LDBIAS = BIAS CORRECTION PRESENT
!            KDTFLG = CMA DATE FLAG
!            KTMFLG = CMA TIME FLAG
!            KLTFLG = CMA LAT. FLAG
!            KLNFLG = CMA LON. FLAG
!            KALFLG = CMA ALT. FLAG

!        RDBRFLG IS CALLED BY

!     METHOD
!     ------

!        FOR EACH BUFR OBS. TYPE FLAGS ARE EITHER SET TO 0 (NO QC) OR
!     WORKED OUT FROM BUFR CONFIDENCE INFO.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT
!        CCON2FLG - CONVERT CONFIDENCE TO FLAGS

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBUSSTPS ,&
            &NBOTSATS ,NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KALFLG
INTEGER(KIND=JPIM) :: KBOT
INTEGER(KIND=JPIM) :: KBOTSN
INTEGER(KIND=JPIM) :: KBST
INTEGER(KIND=JPIM) :: KBSTSN
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KDTFLG
INTEGER(KIND=JPIM) :: KLNFLG
INTEGER(KIND=JPIM) :: KLTFLG
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KTMFLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDQC

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KFLPOS (KDIM1,KDIM2)     ,    KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

KDTFLG=0
KTMFLG=0
KLTFLG=0
KLNFLG=0
KALFLG=0

IF(.NOT.LDQC)                                 GO TO 10
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

IF(KBOT == NBOTLSUR)                THEN

!*          1.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)
!*
!-----------------------------------------------------------------------

!        2.             AIREPS
!                       ------

ELSEIF(KBOT == NBOTAIRE)           THEN

!*          2.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!*          2.2         SET ALT. FLAG TO 0

  KALFLG=0
!*
!-----------------------------------------------------------------------

!        3.             SATOBS
!                       ------

ELSEIF(KBOT == NBOTSATO)               THEN

!*          3.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!*          3.2         SET ALT. FLAG TO 0

  KALFLG=0
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

ELSEIF(KBOT == NBOTUPAS)               THEN

!*          4.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!*          4.2         IF SHIP PILOT SET ALT. FLAG TO 0

  IF(KBST == NBUSSTPS)         THEN
    KALFLG=0
  ENDIF
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

ELSEIF(KBOT == NBOTSATS)               THEN

!*          5.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

ELSEIF(KBOT == NBOTSSUR)               THEN

!*          6.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!*          6.2         SET ALT. FLAG TO 0

  KALFLG=0
!*
!-----------------------------------------------------------------------

!        7.             PAOB
!                       ----

ELSEIF(KBOT == NBOTPAOB)               THEN

!*          7.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!*          7.2         SET ALT. FLAG TO 0

  KALFLG=0
!*
!-----------------------------------------------------------------------

!        8.             SCATTEROMETAR
!                       -------------

ELSEIF(KBOT == NBOTERS1)               THEN

!*          8.1         FLAGS

  CALL CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)
!*
!-----------------------------------------------------------------------

!        9.             NOT KNOWN BUFR OBS. TYPE
!                       ------------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE RDBRFLG'')')
  WRITE(NOUT,'('' NOT BUFR OBS. TYPE'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE= '',I10)') KBOT
  CALL ABOR1('SUBROUTINE RDBRFLG')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

10 CONTINUE
RETURN
END SUBROUTINE RDBRFLG
