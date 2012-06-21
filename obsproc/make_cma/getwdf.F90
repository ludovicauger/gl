SUBROUTINE GETWDF(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                  &KFLPOS,KSBPOS,&
                  &KN,PVALUES,KDIM1,KDIM2,&
                  &LDQC,LDBIAS,KOFFSET,&
                  &PDIR,PSPD,KDIFLG,KSPFLG,LDBIASCVT)

!**** SUBROUTINE GETWDF - GET WIND DIRECTION/SPEED OR U/V COMP.
!                         AND THEIR FLAGS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET WIND DIRECTION/SPEED OR U/V COMP. AND THEIR FLAGS
!     FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETWDF(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                    KFLPOS,KSBPOS,
!                    KN,PVALUES,KDIM1,KDIM2,
!                    LDQC,LDBIAS,KOFFSET,
!                    PDIR,PSPD,KDIFLG,KSPFLG,LDBIASCVT)
!     WHERE:
!            KBOBTYP  = BUFR OBS. TYPE
!            KBCDTYP  = BUFR CODE TYPE
!            KBOTSQNO = BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO = BUFR SUBTYPE SQ. NO.
!            KFLPOS   = FLAG POSITION ARRAY
!            KSBPOS   = SUB. VALUES POSITION ARRAY
!            KN       = BUFR REPORT SQ. NO.  
!            KBCDSQNO = BUFR CODE TYPE SQ. NO.
!            PVALUES  = EXPANDED VALUES
!            KDIM1    = DIMENSION 1
!            KDIM2    = DIMENSION 2
!            LDQC     = QC INDICATOR
!            LDBIAS   = BIAS CORRECTION INDICATOR
!            KOFFSET  = LOOKUP TABLE OFFSET
!            PDIR     = WIND DIRECTION
!            PSPD     = WIND SPEED
!            KDIFLG   = WIND DIRECTION FLAG
!            KSPFLG   = WIND SPEED FLAG
!            LDBIASCVT= WIND SPEED FLAG

!        GETWDF IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED WIND DIRECTION/SPEED AND THEIR FLAGS ARE FOUND
!     FROM BUFR REPORT.


!     EXTERNALS
!     ---------

!        GETVLFL  - GET VALUE/FLAG
!        ENDRUN   - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBWDIPOS ,NBWSPPOS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBOTSATS ,&
            &NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB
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
INTEGER_M :: KDIFLG
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KN
INTEGER_M :: KOFFSET
INTEGER_M :: KSPFLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL_B :: PDIR
REAL_B :: PSPD

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIFLG, IDIR, ISPD, ISPFLG, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZDIR, ZSPD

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

IDIR  = NBWDIPOS(KBCDSQNO,KBOTSQNO)
IF(IDIR == NMDI)   THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETWDF'')')
  WRITE(NOUT,'('' WIND DIRECTION POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETWDF')
ELSE
  IDIR  = IDIR + KOFFSET
ENDIF
ISPD  = NBWSPPOS(KBCDSQNO,KBOTSQNO)
IF(ISPD == NMDI)   THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETWDF'')')
  WRITE(NOUT,'('' WIND SPEED POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETWDF')
ELSE
  ISPD  = ISPD + KOFFSET
ENDIF

ZDIR   = RMDI
IDIFLG =   0
ZSPD   = RMDI
ISPFLG =   0
!*
!-----------------------------------------------------------------------

!        1.             LAND SURFACE
!                       ------------

IF(KBOBTYP == NBOTLSUR)                THEN

!*          1.1         WIND DIRECTION

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IDIR  ,&
   &ZDIR  ,IDIFLG,LDBIASCVT)
  PDIR   = ZDIR
  KDIFLG = IDIFLG

!*          1.2         WIND FORCE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISPD  ,&
   &ZSPD  ,ISPFLG,LDBIASCVT)
  PSPD   = ZSPD
  KSPFLG = ISPFLG
!*
!-----------------------------------------------------------------------

!        2.             AIREPS
!                       ------

ELSEIF(KBOBTYP == NBOTAIRE)           THEN

!*          2.1         WIND DIRECTION

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IDIR  ,&
   &ZDIR  ,IDIFLG,LDBIASCVT)
  PDIR   = ZDIR
  KDIFLG = IDIFLG

!*          2.2         WIND FORCE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISPD  ,&
   &ZSPD  ,ISPFLG,LDBIASCVT)
  PSPD   = ZSPD
  KSPFLG = ISPFLG
!*
!-----------------------------------------------------------------------

!        3.             SATOBS
!                       ------

ELSEIF(KBOBTYP == NBOTSATO)               THEN

!*          3.1         WIND DIRECTION

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IDIR  ,&
   &ZDIR  ,IDIFLG,LDBIASCVT)
  PDIR   = ZDIR
  KDIFLG = IDIFLG

!*          3.2         WIND FORCE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISPD  ,&
   &ZSPD  ,ISPFLG,LDBIASCVT)
  PSPD   = ZSPD
  KSPFLG = ISPFLG
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

ELSEIF(KBOBTYP == NBOTUPAS)               THEN

!*          4.1         WIND DIRECTION

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IDIR  ,&
   &ZDIR  ,IDIFLG,LDBIASCVT)
  PDIR   = ZDIR
  KDIFLG = IDIFLG

!*          4.2         WIND FORCE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISPD  ,&
   &ZSPD  ,ISPFLG,LDBIASCVT)
  PSPD   = ZSPD
  KSPFLG = ISPFLG
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

ELSEIF(KBOBTYP == NBOTSATS)               THEN
!*
!-----------------------------------------------------------------------

!        6.             SEA SURFACE
!                       -----------

ELSEIF(KBOBTYP == NBOTSSUR)               THEN

!*          6.1         WIND DIRECTION

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IDIR  ,&
   &ZDIR  ,IDIFLG,LDBIASCVT)
  PDIR   = ZDIR
  KDIFLG = IDIFLG

!*          6.2         WIND FORCE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISPD  ,&
   &ZSPD  ,ISPFLG,LDBIASCVT)
  PSPD   = ZSPD
  KSPFLG = ISPFLG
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

!*          8.1         WIND DIRECTION

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IDIR  ,&
   &ZDIR  ,IDIFLG,LDBIASCVT)
  PDIR   = ZDIR
  KDIFLG = IDIFLG

!*          8.2         WIND FORCE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISPD  ,&
   &ZSPD  ,ISPFLG,LDBIASCVT)
  PSPD   = ZSPD
  KSPFLG = ISPFLG
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETWDF'')')
  WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETWDF')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

RETURN
END SUBROUTINE GETWDF
