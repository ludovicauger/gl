SUBROUTINE GEOSAMAP(LDQC,LDSD,LDBIAS,KFLPOS,KSDPOS,&
                   &KBOT,KBOTSN,KBST,KBSTSN,&
                   &KN,KLIM,PVALUES,CDNAMES,KDIM1,KDIM2)

!**** SUBROUTINE GEOSAMAP - SEE IF QC AND SD PRESENT AND STORE FLAG POSITIONS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        QC 

!**   INTERFACE
!     ---------

!        CALL GEOSAMAP(LDQC,LDSD,LDBIAS,KFLPOS,KSDPOS,
!                      KBOT,KBOTSN,KBST,KBSTSN,KN,KLIM,
!                      PVALUES,CDNAMES,KDIM1,KDIM2)
!     WHERE:
!            LDQC   = QC SWITCH
!            LDSD   = SD SWITCH
!            LDBIAS = BIAS SWITCH
!            KFLPOS = FLAG POSITION ARRAY
!            KSDPOS = FLAG POSITION ARRAY FOR STANDARD DEVIATION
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

!        GEOSAMAP IS CALLED BY

!     METHOD
!     ------

!        FIRST, PRESENCE OF THE QC AND SD IS FOUND OUT, 
!        AND THEN FLAG POSITIONS ARE STORED FOR FUTURE USE.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBUFRLN  ,NBUFRQC
USE YOMBOCTP , ONLY : NBOTSATO
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
           &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
           &RTICE    ,RUPMLIM  ,RDWMLIM  ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBOT
INTEGER(KIND=JPIM) :: KBOTSN
INTEGER(KIND=JPIM) :: KBST
INTEGER(KIND=JPIM) :: KBSTSN
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KLIM
INTEGER(KIND=JPIM) :: KN

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDQC
LOGICAL LDSD

CHARACTER*(*)CDNAMES(KDIM1)

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: KFLPOS(KDIM1,KDIM2), KSDPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS

INTEGER(KIND=JPIM) :: ILIM, IOFFQC, IOFFSD, IQC, ISD, IPOS, JLOOP, JSD, &
            &KBP, KVAL, KVAR, JSET

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG




!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PRESET
!                       ------


!*          1.0         LOOKUP TABLES POINTERS

ILIM   = NMDI
IQC    = NMDI
ISD    = NMDI

ILIM   = NBUFRLN (KBSTSN,KBOTSN)
IQC    = NBUFRQC (KBSTSN,KBOTSN)
ISD    = 0

IOFFQC = 0
IOFFSD = 0

IF(ILIM == NMDI.OR.IQC == NMDI)                 THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GEOSAMAP'')')
  WRITE(NOUT,'('' END OF REPORT/QC/SD POS. NOT DEFINED'')')
  CALL ABOR1('SUBROUTINE GEOSAMAP')
ENDIF

!*          1.1         SET SWITCHES

LDQC   = .FALSE.
LDSD   = .FALSE.
LDBIAS = .FALSE.

IF(KLIM > ILIM )                               THEN

!*          1.2         STRAIGHT QC

  IF(CDNAMES(IQC) == 'QUALITY INFORMATION FOLLOW') THEN
    LDQC=.TRUE.
    IF(CDNAMES(IQC+1) ==&
     &'BACKWARD REFERENCE BIT MAP') IOFFQC = 1
  END IF

!*          1.3        STANDARD DEVIATION

  DO JSD = ILIM,KLIM
    IF(CDNAMES(JSD)(1:29) ==&
     &'FIRST ORDER STATISTICS FOLLOW')                      THEN
      LDSD = .TRUE.
      ISD = JSD
      IF(CDNAMES(JSD+1) == &
        &'USE PREVIOUSLY DEFINED BIT MAP') IOFFSD = 1
      GO TO 2
    ENDIF
  ENDDO

END IF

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

IF  (CDNAMES(IPOS) == &
   &'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE' .AND. &
   & CDNAMES(IPOS+1) == 'GENERATING APPLICATION') &
   & IPOS = IPOS + 1

!*          2.2         FLAG POSITION MAPPING FROM BIT MAP

DO JLOOP = 1  ,   ILIM
  IF(PVALUES(IQC+IOFFQC+JLOOP,KN) < 0.5_JPRB)              THEN
    IPOS = IPOS + 1
    KFLPOS (JLOOP,KN) = IPOS
  ENDIF
ENDDO
!*
!-----------------------------------------------------------------------

!        3.             IF SD PRESENT MAP FLAG POSITIONS
!                       --------------------------------

3 CONTINUE
IF(.NOT.LDSD)                                GO TO 4

!*          3.0         PRESET KSDPOS TO MISSING IND.

DO JSET = 1  ,   ILIM
  KSDPOS (JSET,KN) = NMDI
ENDDO

!*          3.1         POSITION AT THE FLAG SECTION

IPOS = ISD + IOFFSD + 1

IF  (CDNAMES(IPOS) == &
   &'IDENTIFICATION OF ORIGINATING/GENERATING CENTRE' .AND. &
   & CDNAMES(IPOS+1) == 'GENERATING APPLICATION' .AND. &
   & CDNAMES(IPOS+2) == 'FIRST ORDER STATISTICS') &
   & IPOS = IPOS + 2

!*          2.2         FLAG POSITION MAPPING FROM BIT MAP

DO JLOOP = 1  ,   ILIM
  IF(PVALUES(IQC+IOFFQC+JLOOP,KN) < 0.5_JPRB)              THEN
    IPOS = IPOS + 1
    KSDPOS (JLOOP,KN) = IPOS
  ENDIF
ENDDO
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

4 CONTINUE
RETURN
END SUBROUTINE GEOSAMAP
