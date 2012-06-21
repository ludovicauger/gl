SUBROUTINE GETSIGM0(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                    &KFLPOS,KSBPOS,&
                    &KN,PVALUES,KDIM1,KDIM2,&
                    &LDQC,LDBIAS,KOFFSET,&
                    &PSIGMA0,KSG0FLG,&
                    &PRIA,KRIAFLG,&
                    &PRBA,KRBAFLG,&
                    &PNF,KNFFLG,&
                    &PMPC,KMPCFLG,&
                    &LDBIASCVT)

!**** SUBROUTINE GETSIGM0 - GET SIGMA 0, ITS RELATED PARAMETERS AND
!                           FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET SIGMA 0, ITS RELATED PARAMETERS AND FLAG FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETSIGM0(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                      KFLPOS,KSBPOS,
!                      KN,PVALUES,KDIM1,KDIM2,
!                      LDQC,LDBIAS,KOFFSET,
!                      PSIGMA0,KSG0FLG,
!                      PRIA,KRIAFLG,
!                      PRBA,KRBAFLG,
!                      PNF,KNFFLG,
!                      PMPC,KMPCFLG,
!                      LDBIASCVT)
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
!            PSIGMA0  = SIGMA 0
!            KSG0FLG  = SIGMA 0 FLAG
!            PRIA     = RADAR INCIDENCE ANGLE
!            KRIAFLG  = RADAR INCIDENCE ANGLE FLAG
!            PRBA     = RADAR BEAM AZIMUTH
!            KRBAFLG  = RADAR BEAM AZIMUTH FLAG
!            PNF      = NOISE FIGURE
!            KNFFLG   = NOISE FIGURE FLAG
!            PMPC     = MISSING PACKET COUNTER
!            KMPCFLG  = MISSING PACKET COUNTER FLAG
!            LDBIASCVT= BIAS CORRECTED VALUE TAKEN SWITCH

!        GETSIGM0 IS CALLED BY SUBROUTINE SCATSIN

!     METHOD
!     ------

!        THE OBSERVED SIGMA 0 (AND ITS RELATED PARAMETERS: RADAR
!     INCIDENCE ANGLE, RADAR BEAM AZIMUTH, NOISE FIGURE, MISSING
!     PACKET COUNTER) AND FLAGS ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        GETVLFL  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBSG0POS ,NBRIAPOS ,NBRBAPOS ,NBNFPOS  ,NBMPCPOS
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
INTEGER(KIND=JPIM) :: KMPCFLG
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KNFFLG
INTEGER(KIND=JPIM) :: KOFFSET
INTEGER(KIND=JPIM) :: KRBAFLG
INTEGER(KIND=JPIM) :: KRIAFLG
INTEGER(KIND=JPIM) :: KSG0FLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PMPC
REAL(KIND=JPRB) :: PNF
REAL(KIND=JPRB) :: PRBA
REAL(KIND=JPRB) :: PRIA
REAL(KIND=JPRB) :: PSIGMA0

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IMPC, IMPCFLG, INF, INFFLG, IRBA, IRBAFLG,&
             &IRIA, IRIAFLG, ISG0FLG, ISIGM0, KBP, KVAL, &
             &KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG, ZMPC, ZNF, ZRBA, ZRIA, ZSIGMA0






!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

ISIGM0 =  NBSG0POS(KBCDSQNO,KBOTSQNO)
IRIA   =  NBRIAPOS(KBCDSQNO,KBOTSQNO)
IRBA   =  NBRBAPOS(KBCDSQNO,KBOTSQNO)
INF    =  NBNFPOS (KBCDSQNO,KBOTSQNO)
IMPC   =  NBMPCPOS(KBCDSQNO,KBOTSQNO)
IF(ISIGM0 == NMDI.OR.&
   &IRIA   == NMDI.OR.&
   &IRBA   == NMDI.OR.&
   &INF    == NMDI.OR.&
   &IMPC   == NMDI    )        THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETSIGM0'')')
  WRITE(NOUT,'('' SIGMA 0 (ITS. RELATED PARAMETERS POS.'','' NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  WRITE(NOUT,'('' ISIGM0        :'',I10)') ISIGM0
  WRITE(NOUT,'('' IRIA          :'',I10)') IRIA
  WRITE(NOUT,'('' IRBA          :'',I10)') IRBA
  WRITE(NOUT,'('' INF           :'',I10)') INF
  WRITE(NOUT,'('' IMPC          :'',I10)') IMPC
  CALL ABOR1('SUBROUTINE GETSIGM0')
ELSE
  ISIGM0 = ISIGM0 + KOFFSET
  IRIA   = IRIA   + KOFFSET
  IRBA   = IRBA   + KOFFSET
  INF    = INF    + KOFFSET
  IMPC   = IMPC   + KOFFSET
ENDIF

ZSIGMA0= RMDI
ISG0FLG=   0

ZRIA   = RMDI
IRIAFLG=   0

ZRBA   = RMDI
IRBAFLG=   0

ZNF    = RMDI
INFFLG =   0

ZMPC   = RMDI
IMPCFLG=   0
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

!*          8.1         SIGMA 0

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &ISIGM0,&
   &ZSIGMA0,ISG0FLG,LDBIASCVT)

  PSIGMA0 = ZSIGMA0
  KSG0FLG = ISG0FLG

!*          8.2         RADAR INCIDENCE ANGLE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IRIA  ,&
   &ZRIA   ,IRIAFLG,LDBIASCVT)
  PRIA    = ZRIA
  KRIAFLG = IRIAFLG

!*          8.3         RADAR BEAM AZIMUTH

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IRBA  ,&
   &ZRBA   ,IRBAFLG,LDBIASCVT)
  PRBA    = ZRBA
  KRBAFLG = IRBAFLG

!*          8.4         NOISE FIGURE

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &INF   ,&
   &ZNF    ,INFFLG ,LDBIASCVT)
  PNF     = ZNF
  KNFFLG  = INFFLG

!*          8.5         MISSING PACKET COUNTER

  CALL GETVLFL(KFLPOS,KSBPOS,&
   &KN,PVALUES,KDIM1,KDIM2,&
   &LDQC,LDBIAS,&
   &IMPC  ,&
   &ZMPC   ,IMPCFLG,LDBIASCVT)
  PMPC    = ZMPC
  KMPCFLG = IMPCFLG
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETSIGM0'')')
  WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETSIGM0')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

RETURN
END SUBROUTINE GETSIGM0
