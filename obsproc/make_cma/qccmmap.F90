SUBROUTINE QCCMMAP(LDQC,IQIPOS,ZQITEC,ZQIVAL,KQI,KDATIN,&
                   &KBOT,KBOTSN,KBST,KBSTSN,&
                   &KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!**** SUBROUTINE QCCMMAP - SEE IF QC PRESENT AND STORE QI POSITIONS

!        D. VASILJEVIC     ECMWF     18/12/97
!        M. ROHN

!     PURPOSE
!     -------

!        QC 

!**   INTERFACE
!     ---------

!        CALL QCCMMAP(LDQC,KQIPOS,PQITEC,PQIVAL,KQI,KDATIN,
!                     KBOT,KBOTSN,KBST,KBSTSN,
!                     KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)
!     WHERE:
!            LDQC   = QC SWITCH
!            IQIPOS = QI POSITION ARRAY
!            ZQITEC = QI TECHNIQUE
!            ZQIVAL = QI VALUES
!            KQI    = NUMBER OF QI SECTIONS
!            KDATIN = NUMBER OF QI VALUES PER SECTION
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

!        QCCMMAP IS CALLED BY

!     METHOD
!     ------

!        FIRST, PRESENCE OF THE QC IS FOUND OUT, AND THEN QI POSITION
!     ARE STORED FOR FUTURE USE.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBUFRLN  ,NBUFRQC  ,NBDRFPOS
USE YOMBOCTP , ONLY : NBOTSATO ,NBSOST87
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
INTEGER_M :: KDATIN
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KLIM
INTEGER_M :: KN
INTEGER_M :: KQI

!     DUMMY LOGICAL SCALARS
LOGICAL LDQC

CHARACTER*(*)CDNAMES(KDIM1      )

!-----------------------------------------------------------------------

REAL_B ::&
 &PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

!STN INTEGER_M ::KQIPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILIM, IOFF, IPOS, IQC, JQIPOS, JLOOP, JSET, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER ARRAY
INTEGER_M ::&
  &IQIPOS (NBUFRLN(KBSTSN,KBOTSN))

!     LOCAL REAL ARRAY
INTEGER_M ::&
  &ZQITEC (                       KQI)&
 &,ZQIVAL (NBUFRLN(KBSTSN,KBOTSN),KQI)







!-----------------------------------------------------------------------

#include "stmfun2.h"
!*

!        1.             PRESET
!                       ------


!*          1.0         LOOKUP TABLES POINTERS

ILIM = NBUFRLN (KBSTSN,KBOTSN)
IQC  = NBUFRQC (KBSTSN,KBOTSN)
IOFF = 0
IF(ILIM == NMDI.OR.IQC == NMDI)                 THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCMMAP'')')
  WRITE(NOUT,'('' END OF REPORT/QC POS. NOT DEFINED'')')
  CALL ABOR1('SUBROUTINE QCCMMAP')
ENDIF

!*          1.1         SATOB AMV REPORTS

IF(KBOT /= NBOTSATO.AND.KBST /= NBSOST87    )                        THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCMMAP'')')
  WRITE(NOUT,'('' OBSERVATION NOT DEFINED YET'')')
  WRITE(NOUT,'('' KBOT'',I10)') KBOT
  WRITE(NOUT,'('' KBST'',I10)') KBST
  CALL ABOR1('SUBROUTINE QCCMMAP')
ENDIF

!*          1.2         OTHER REPORTS NOT DEFINED YET

!*          1.5         SET QC SWITCH

150 CONTINUE
LDQC=.FALSE.
IF(KLIM > ILIM )                               THEN

!*          1.5.1        STRAIGHT QC

  IF(CDNAMES(IQC  ) == 'QUALITY INFORMATION FOLLOW') THEN
    LDQC=.TRUE.

  ENDIF
ENDIF

!-----------------------------------------------------------------------

!        2.             IF QC PRESENT MAP QI POSITIONS
!                       --------------------------------

2 CONTINUE
IF(.NOT.LDQC) THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCMMAP'')')
  WRITE(NOUT,'('' START DATA PRESENT INDICATOR NOT FOUND'')')
  GO TO 4
ENDIF

!*          2.0         PRESET KQIPOS TO MISSING IND.

DO JSET = 1  ,   ILIM
  IQIPOS (JSET) = NMDI
ENDDO

!*          2.1         PRESET KDATIN TO MISSING ZERO

KDATIN = 0

!*          2.3         POSITION AT THE QI SECTION

JQIPOS = 2*IQC + 2
IF(CDNAMES(JQIPOS-1) /=&
   &'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE'     .OR.&
   &CDNAMES(JQIPOS  ) /= 'GENERATING APPLICATION'     ) THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCMMAP'')')
  WRITE(NOUT,'('' 1st QI SECTION NOT FOUND'')')
  WRITE(NOUT,'('' JQIPOS:'',I10)') JQIPOS
  LDQC=.FALSE.
  GO TO 4
ENDIF

!*          2.4         QI POSITION MAPPING FROM BIT MAP

DO JLOOP = 1  ,   ILIM
  IF(PVALUES(IQC+1+JLOOP,KN) < _HALF_)              THEN
    KDATIN = KDATIN + 1
    IQIPOS (JLOOP) = KDATIN
  ENDIF
ENDDO
!*
!-----------------------------------------------------------------------

!        3.             MAP QI VALUES
!                       --------------------------------

DO JSET = 1  ,   KQI

  IPOS = JQIPOS + (JSET-1) * (KDATIN+4)
  IF(CDNAMES(IPOS-1  ) /=&
   &'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE'     .OR.&
   &CDNAMES(IPOS    ) /= 'GENERATING APPLICATION'     ) THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE QCCMMAP'')')
    WRITE(NOUT,'('' MISMATCH IN QI SECTION POSITIONS'')')
    WRITE(NOUT,'('' QI SECTION:'',I10)') JSET
    WRITE(NOUT,'('' CDNAMES(IPOS    ):'',I10,A)')IPOS,CDNAMES(IPOS    )
    LDQC=.FALSE.
    GO TO 4
  ENDIF

  ZQITEC(JSET) = PVALUES(IPOS-1 ,KN)
  DO JLOOP = 1  ,   KDATIN
    ZQIVAL(JLOOP,JSET) = PVALUES(IPOS+JLOOP ,KN)
  ENDDO

ENDDO
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

4 CONTINUE
RETURN
END SUBROUTINE QCCMMAP
