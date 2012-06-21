SUBROUTINE GETRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,KOFFSET,&
                   &PRADI,KRADFLG,LDBIASCVT)

!**** SUBROUTINE GETRADI - GET RADIANCE AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET RADIANCE AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDBIAS,KOFFSET,
!                     PRADI,KRADFLG,LDBIASCVT)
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
!            PRADI    = RADIANCE
!            KRADFLG  = RADIANCE FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN

!        GETRADI IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED RADIANCE AND ITS FLAG ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBRADPOS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBOTSATS ,&
            &NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTHT4 ,NBOTAIRE ,&
            &NBOTSATO ,NBOTERS1 ,NBERST03 ,NBOTPAOB ,NBSSTHT5 ,&
            &NBSSSTTR ,NBSOST89 ,NBSSTHT6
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
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KOFFSET
INTEGER(KIND=JPIM) :: KRADFLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PRADI

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IRAD, IRADFLG, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG, ZRADI






!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

IRAD   =  NBRADPOS(KBCDSQNO,KBOTSQNO)
IF(IRAD  /= NMDI)       THEN
  IRAD    = IRAD  + KOFFSET
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRADI'')')
  WRITE(NOUT,'('' RADIANCE POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETRADI')
ENDIF

ZRADI   = RMDI
IRADFLG =    0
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
  IF(KBCDTYP == NBSOST89)                   THEN

!*          3.1         RADIANCE

    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IRAD  ,&
     &ZRADI ,IRADFLG,LDBIASCVT)
    PRADI   = ZRADI
    KRADFLG = IRADFLG
  ENDIF
!*
!-----------------------------------------------------------------------

!        4.             UPPERAIR SOUND.
!                       ---------------

ELSEIF(KBOBTYP == NBOTUPAS)               THEN
!*
!-----------------------------------------------------------------------

!        5.             SATELLITE SOUND.
!                       ----------------

ELSEIF(KBOBTYP == NBOTSATS)               THEN
  IF(KBCDTYP == NBSSTHT1.OR.&
   &KBCDTYP == NBSSTHT2.OR.&
   &KBCDTYP == NBSSTHT3.OR.&
   &KBCDTYP == NBSSTHT4.OR.&
   &KBCDTYP == NBSSTHT5.OR.&
   &KBCDTYP == NBSSTHT6.OR.&
   &KBCDTYP == NBSSSTTR    )               THEN

!*          5.1         RADIANCE

    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IRAD  ,&
     &ZRADI ,IRADFLG,LDBIASCVT)
    PRADI   = ZRADI
    KRADFLG = IRADFLG
  ENDIF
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

!*          8.1         SSMI

  IF(KBCDTYP == NBERST03)                 THEN
    CALL GETVLFL(KFLPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDBIAS,&
     &IRAD  ,&
     &ZRADI ,IRADFLG,LDBIASCVT)
    PRADI   = ZRADI
    KRADFLG = IRADFLG
  ENDIF
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRADI'')')
  WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETRADI')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

RETURN
END SUBROUTINE GETRADI
