SUBROUTINE QCCAMAP(LDQC,LDBIAS,KFLPOS,KSBPOS,&
                   &KBOT,KBOTSN,KBST,KBSTSN,&
                   &KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!**** SUBROUTINE QCCAMAP - SEE IF QC PRESENT AND STORE FLAG POSITIONS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        QC 

!**   INTERFACE
!     ---------

!        CALL QCCAMAP(LDQC,LDBIAS,KFLPOS,KSBPOS,
!                     KBOT,KBOTSN,KBST,KBSTSN,
!                     KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)
!     WHERE:
!            LDQC   = QC SWITCH
!            LDBIAS = BIAS SWITCH
!            KFLPOS = FLAG POSITION ARRAY
!            KSBPOS = SUB. VALUES POSITION ARRAY
!            KBOT   = BUFR OBS. TYPE
!            KBOTSN = BUFR OBS. TYPE SQ. NO.
!            KBST   = BUFR SUBTYPE
!            KBSTSN = BUFR SUBTYPE SQ. NO.
!            KN     = BUFR REPORT SQ. NO.
!            KLIM   = BUFR REPORT LIMIT
!            PVALUES= EXPANDED VALUES
!            CDNAMES= EXPANDED NAMES
!            KDIM1  = DIMENSION 1
!            KDIM2  = DIMENSION 2
!            LDQC   = QC PRESENT

!        QCCAMAP IS CALLED BY

!     METHOD
!     ------

!        FIRST, PRESENCE OF THE QC IS FOUND OUT, AND THEN FLAG POSITION
!     ARE STORED FOR FUTURE USE.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBUFRLN  ,NBUFRQC  ,NBDRFPOS
USE YOMBOCTP , ONLY : NBOTLSUR ,NBOTSSUR ,NBOTUPAS ,NBUSSTWP ,&
            &NBUSSTTS ,NBUSSTTD ,NBUSSTTM ,NBUSSTTE ,NBOTSATS ,&
            &NBOTAIRE ,NBOTSATO ,NBOTERS1 ,NBOTPAOB
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,RUPMLIM  ,RDWMLIM  ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBOT
INTEGER_M :: KBOTSN
INTEGER_M :: KBST
INTEGER_M :: KBSTSN
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KLIM
INTEGER_M :: KN

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDQC

CHARACTER*(*)CDNAMES(KDIM1      )

!-----------------------------------------------------------------------

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)      ,      KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDELRPF, IDRF, ILEVELS, ILIM, ILVLNI, IOFF,&
             &IOFFSB, IPOS, IQC, ISBPOS, ISHRLN, JBIAS, &
             &JLOOP, JSET, KBP, KVAL, KVAR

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

!        1.             PRESET
!                       ------


!*          1.0         LOOKUP TABLES POINTERS

ILIM = NBUFRLN (KBSTSN,KBOTSN)
IQC  = NBUFRQC (KBSTSN,KBOTSN)
IOFF = 0
IF(ILIM == NMDI.OR.IQC == NMDI)                 THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCAMAP'')')
  WRITE(NOUT,'('' END OF REPORT/QC POS. NOT DEFINED'')')
  CALL ABOR1('SUBROUTINE QCCAMAP')
ENDIF

!*          1.1         CONVENTIONAL SINGLE LEVEL REPORTS

IF(KBOT == NBOTLSUR.OR.&
   &KBOT == NBOTSSUR.OR.&
   &KBOT == NBOTAIRE.OR.&
   &KBOT == NBOTSATO.OR.&
   &KBOT == NBOTPAOB    )                        THEN

!*          1.2         CONVENTIONAL MULTI LEVEL REPORTS

ELSEIF(KBOT == NBOTUPAS)                       THEN

!*          1.2.1       NON-WIND PORF.

  IF(KBST /= NBUSSTWP)                            THEN
    IDELRPF = NBDRFPOS(KBSTSN,KBOTSN)
    IF(IDELRPF == NMDI)                             THEN
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCAMAP'')')
      WRITE(NOUT,'('' DELAYED REPLICTION FACTOR POS.'','' NOT DEFINED'')')
      CALL ABOR1('SUBROUTINE QCCAMAP')
    ENDIF
    ILVLNI  = ILIM - IDELRPF
    ILEVELS = 1
    IF(.NOT.(PVALUES(IDELRPF,KN) >= RDWMLIM.AND.&
     &PVALUES(IDELRPF,KN) <= RUPMLIM     ))  THEN
      ILEVELS = NINT(PVALUES(IDELRPF,KN))
    ENDIF
    ILEVELS = MAX(1,ILEVELS)
    ILIM = ILIM + (ILEVELS-1)*ILVLNI
    IQC  = ILIM + 1

!*          1.2.2       WIND PORF.

  ELSE
    ILVLNI  = 11
    ILEVELS = 43
    ILIM = ILIM + (ILEVELS-1)*ILVLNI
    IQC  = ILIM + 1
  ENDIF

!*          1.3         SATELLITE MULTI LEVEL REPORTS

ELSEIF(KBOT == NBOTSATS)                       THEN

!*          1.4         SATELLITE SINGLE LEVEL REPORTS

ELSEIF(KBOT == NBOTERS1)                       THEN
ENDIF

!*          1.5         SET QC SWITCH

150 CONTINUE
LDQC=.FALSE.
IF(KLIM > ILIM )                               THEN

!*          1.5.1        STRAIGHT QC

  IF(CDNAMES(IQC  ) == 'QUALITY INFORMATION FOLLOW') THEN
    LDQC=.TRUE.
    IF(CDNAMES(IQC+1) ==&
     &'EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR') THEN
      IOFF = 1
    ENDIF

!*          1.5.2        WIND SHEAR SECTION

  ELSE
    IF(KBOT == NBOTUPAS)                       THEN
      IF(CDNAMES(IQC  ) == 'DELAYED DESCRIPTOR REPLICATION FACTOR') THEN
        IF(.NOT.(PVALUES(IQC    ,KN) >= RDWMLIM.AND.&
         &PVALUES(IQC    ,KN) <= RUPMLIM     ))  THEN
          IDRF  = NINT(PVALUES(IQC,KN))
        ELSE
          WRITE(NOUT,'(''0WARNING IN SUBROUTINE QCCAMAP'')')
          WRITE(NOUT,'('' PROBLEM WITH WIND SHEAR SECTION'')')
          WRITE(NOUT,'('' CAN NOT HANDLE QC/BIAS INFO'')')
          LDQC=.FALSE.
          LDBIAS = .FALSE.
          GO TO 2
        ENDIF
        IF(KBST == NBUSSTTS.OR.&
         &KBST == NBUSSTTD.OR.&
         &KBST == NBUSSTTM.OR.&
         &KBST == NBUSSTTE    )                    THEN
          ISHRLN= 4
        ELSE
          ISHRLN= 5
        ENDIF
        IQC   = IQC + IDRF*ISHRLN + 1
        ILIM  = IQC - 1
        GO TO 150
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*          1.6         SET BIAS SWITCH (TEMPS ONLY)

160 CONTINUE
LDBIAS = .FALSE.
ISBPOS = 0
IOFFSB = 0
!     IF(KBOT.EQ.NBOTUPAS)                            THEN
!        IF(KBST.EQ.NBUSSTTE.OR.
!    1      KBST.EQ.NBUSSTTS.OR.
!    2      KBST.EQ.NBUSSTTD.OR.
!    3      KBST.EQ.NBUSSTTM    )                        THEN

!*          1.6.1       LOOK FOR SUBSTITUTION PATTERN

DO JBIAS = ILIM,KLIM
  IF(CDNAMES(JBIAS  )(1:25) ==&
   &'SUBSTITUTED VALUES FOLLOW')                      THEN
    LDBIAS = .TRUE.
    ISBPOS = JBIAS
    IF(CDNAMES(JBIAS+1) ==&
     &'EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR') THEN
      IOFFSB = 1
    ENDIF
    GO TO 2
  ENDIF
ENDDO
!        ENDIF
!     ENDIF
!*
!-----------------------------------------------------------------------

!        2.             IF QC PRESENT MAP FLAG POSITIONS
!                       --------------------------------

2 CONTINUE
IF(.NOT.LDQC)                                GO TO 3

!*          2.0         PRESET KFLPOS TO MISSING IND.

DO JSET = 1  ,   ILIM
  KFLPOS (JSET,KN) = NMDI
ENDDO

!*          2.1         POSITION AT THE FLAG SECTION

IPOS = 2*IQC + 1
!     IF(CDNAMES(IPOS  ).EQ.'GENERATING CENTRE'     .AND.
!    &   CDNAMES(IPOS+1).EQ.'GENERATING APPLICATION'     ) THEN
IF(CDNAMES(IPOS  ) ==&
   &'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE'&
                  &.AND.&
   &CDNAMES(IPOS+1) == &
   &'GENERATING APPLICATION'     ) THEN
  IPOS = IPOS + 1
  IF(CDNAMES(IPOS+1) ==&
   &'EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR') THEN
    IPOS = IPOS + 1
  ENDIF
ENDIF

!*          2.2         FLAG POSITION MAPPING FROM BIT MAP

DO JLOOP = 1  ,   ILIM
  IF(PVALUES(IQC+IOFF+JLOOP,KN) < _HALF_)              THEN
    IPOS = IPOS + 1
    KFLPOS (JLOOP,KN) = IPOS
  ENDIF
ENDDO
!*
!-----------------------------------------------------------------------

!        3.             BIAS CORRECTION (TEMPS ONLY)
!                       ----------------------------

3 CONTINUE
IF(.NOT.LDBIAS)                              GO TO 4

!*          3.0         PRESET KSBPOS TO MISSING IND.

DO JSET = 1  ,   ILIM
  KSBPOS (JSET,KN) = NMDI
ENDDO

!*          3.1         POSITION AT THE SUBSTITUTION SECTION

IPOS = ISBPOS + IOFFSB + 1 + ILIM
!     IF(CDNAMES(IPOS  ).EQ.'GENERATING CENTRE'     .AND.
!    &   CDNAMES(IPOS+1).EQ.'GENERATING APPLICATION'     ) THEN
IF(CDNAMES(IPOS  ) ==&
   &'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE'&
                  &.AND.&
   &CDNAMES(IPOS+1) == &
   &'GENERATING APPLICATION'     ) THEN
  IPOS = IPOS + 1
  IF(CDNAMES(IPOS+1) ==&
   &'EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR') THEN
    IPOS = IPOS + 1
  ENDIF
ENDIF

!*          3.2         FLAG POSITION MAPPING FROM BIT MAP

DO JLOOP = 1  ,   ILIM
  IF(PVALUES(ISBPOS+IOFFSB+JLOOP,KN) < _HALF_)              THEN
    IPOS = IPOS + 1
    KSBPOS (JLOOP,KN) = IPOS
  ENDIF
ENDDO
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

4 CONTINUE
RETURN
END SUBROUTINE QCCAMAP
