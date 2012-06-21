SUBROUTINE CCON2FLG(KBOTSN,KBSTSN,KFLPOS,&
                    &KN,&
                    &PVALUES,KDIM1,KDIM2,&
                    &KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)

!**** SUBROUTINE CCON2FLG - CONVERT BUFR CONFIDENCE TO CMA FLAGS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        FLAG CONVERSION

!**   INTERFACE
!     ---------

!        CALL CCON2FLG(KBOTSN,KBSTSN,
!                      KN,
!                      PVALUES,KDIM1,KDIM2,
!                      KDTFLG,KTMFLG,KLTFLG,KLNFLG,KALFLG)
!     WHERE:
!            KBOTSN = BUFR OBS. TYPE SQ. NO.
!            KBSTSN = BUFR SUBTYPE SQ. NO.
!            KN     = BUFR REPORT SQ. NO.
!            PVALUES= EXPANDED VALUES
!            KDIM1  = DIMENSION 1
!            KDIM2  = DIMENSION 2
!            KDTFLG = CMA DATE FLAG
!            KTMFLG = CMA TIME FLAG
!            KLTFLG = CMA LAT. FLAG
!            KLNFLG = CMA LON. FLAG
!            KALFLG = CMA ALT. FLAG

!        CCON2FLG IS CALLED BY SUBROUTINE RDBRFLG

!     METHOD
!     ------

!        REPORT FLAGS (ON LAT/LONG/DATE/TIME/ALT) AFTER THE STANDARD
!     FIELDS IN CDNAMES COMES 'QUALITY INFORMATION'. FOR EACH OF THE
!     STANDARD FIELDS, THERE FOLLOWS 'DATA PRESENT INDICATOR', WITH
!     THE VALUE 0. (PRESENT) OR 1. (ABSENT). NEXT COMES
!     'Q/C APPLICATION', FOLLOWED BY A % CONFIDENCE VALUE FOR EACH Q/C
!     FIELD WHICH IS PRESENT. THE % CONFIDENCE VALUES ARE CONVERTED
!     TO CMA FLAGS USING:
!        FLAG 0 FOR 100 >= CONFIDENCE > 75
!        FLAG 1 FOR  75 >= CONFIDENCE > 50
!        FLAG 2 FOR  50 >= CONFIDENCE > 25
!        FLAG 3 FOR  25 >= CONFIDENCE >= 0

!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NBUFRLN  ,NBUFRQC  ,NBYEAPOS ,NBMONPOS ,&
            &NBDAYPOS ,NBHOUPOS ,NBMINPOS ,NBSECPOS ,NBLATPOS ,&
            &NBLONPOS ,NBALTPOS
USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,EPSMAC   ,RUPMLIM  ,RDWMLIM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KALFLG
INTEGER_M :: KBOTSN
INTEGER_M :: KBSTSN
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KDTFLG
INTEGER_M :: KLNFLG
INTEGER_M :: KLTFLG
INTEGER_M :: KN
INTEGER_M :: KTMFLG

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IALTP, IDAYP, IHOURP, ILATP, ILIM, ILONP,&
             &IMINP, IMONTHP, IPFLAL, IPFLDA, IPFLHO, IPFLLA, &
             &IPFLLO, IPFLMI, IPFLMO, IPFLRSE, IPFLYE, &
             &IQC, ISECP, IYEARP, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZCONFAL, ZCONFDAY,&
          &ZCONFDT, ZCONFHOU, ZCONFLN, ZCONFLT, ZCONFMIN, &
          &ZCONFMON, ZCONFTM, ZCONFYEA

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


!*          1.1         GET POINTERS FROM LOOKUP TABLES

ILIM   = NBUFRLN (KBSTSN,KBOTSN)
IQC    = NBUFRQC (KBSTSN,KBOTSN)

IYEARP = NBYEAPOS(KBSTSN,KBOTSN)
IMONTHP= NBMONPOS(KBSTSN,KBOTSN)
IDAYP  = NBDAYPOS(KBSTSN,KBOTSN)
IHOURP = NBHOUPOS(KBSTSN,KBOTSN)
IMINP  = NBMINPOS(KBSTSN,KBOTSN)
ISECP  = NBSECPOS(KBSTSN,KBOTSN)
ILATP  = NBLATPOS(KBSTSN,KBOTSN)
ILONP  = NBLONPOS(KBSTSN,KBOTSN)
IALTP  = NBALTPOS(KBSTSN,KBOTSN)

!*          1.2         GET FLAG POINTERS

IPFLYE = KFLPOS(IYEARP,KN)
IPFLMO = KFLPOS(IMONTHP,KN)
IPFLDA = KFLPOS(IDAYP,KN)
IPFLHO = KFLPOS(IHOURP,KN)
IPFLMI = KFLPOS(IMINP,KN)
IF(ISECP == NMDI)             THEN
  IPFLRSE = NMDI
ELSE
  IPFLRSE = KFLPOS(ISECP,KN)
ENDIF
IPFLLA = KFLPOS(ILATP,KN)
IPFLLO = KFLPOS(ILONP,KN)
IF(IALTP == NMDI)             THEN
  IPFLAL  = NMDI
ELSE
  IPFLAL  = KFLPOS(IALTP,KN)
ENDIF
!*
!-----------------------------------------------------------------------

!        2.             DATE FLAG
!                       ---------
!                       CONSTRUCT THE DATE FLAG FROM THE YEAR, MONTH
!                       AND DAY CONFIDENCE VALUES; FOR BUFR EDITION 2
!                       DATA, THE DATA PRESENT INDICATORS ARE FOLLOWED
!                       BY 'GENERATING CENTRE' AND
!                       'GENERATING APPLICATION'


!*          2.1         YEAR FLAG

ZCONFYEA    = 100._JPRB
IF(IPFLYE /= NMDI)                 THEN
  IF(.NOT.(PVALUES(IPFLYE,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLYE,KN) <= RUPMLIM     )) THEN
    ZCONFYEA = PVALUES(IPFLYE,KN)
  ENDIF
ENDIF

!*          2.2         MONTH FLAG

ZCONFMON    = 100._JPRB
IF(IPFLMO /= NMDI)                THEN
  IF(.NOT.(PVALUES(IPFLMO,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLMO,KN) <= RUPMLIM     )) THEN
    ZCONFMON = PVALUES(IPFLMO,KN)
  ENDIF
ENDIF

!*          2.3         DAY FLAG

ZCONFDAY    = 100._JPRB
IF(IPFLDA /= NMDI)                  THEN
  IF(.NOT.(PVALUES(IPFLDA,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLDA,KN) <= RUPMLIM     )) THEN
    ZCONFDAY = PVALUES(IPFLDA,KN)
  ENDIF
ENDIF

!*          2.4         COMBINED FLAG

ZCONFDT = MIN(ZCONFYEA,ZCONFMON,ZCONFDAY)

!*          2.5         CMA DATE FLAG

KDTFLG=ICN2FL(ZCONFDT)
!*
!-----------------------------------------------------------------------

!        3.             TIME FLAG
!                       ---------
!                       CONSTRUCT THE TIME FLAG FROM THE HOUR AND
!                       MINUTE CONFIDENCE VALUES


!*          3.1         HOUR FLAG

ZCONFHOU    = 100._JPRB
IF(IPFLHO /= NMDI)                THEN
  IF(.NOT.(PVALUES(IPFLHO,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLHO,KN) <= RUPMLIM     )) THEN
    ZCONFHOU = PVALUES(IPFLHO,KN)
  ENDIF
ENDIF

!*          3.2         MINUTE FLAG

ZCONFMIN    = 100._JPRB
IF(IPFLMI /= NMDI)                THEN
  IF(.NOT.(PVALUES(IPFLMI,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLMI,KN) <= RUPMLIM     )) THEN
    ZCONFMIN = PVALUES(IPFLMI,KN)
  ENDIF
ENDIF

!*          3.3         COMBINED FLAG

ZCONFTM = MIN(ZCONFHOU,ZCONFMIN)

!*          3.4         CMA TIME FLAG

KTMFLG  = ICN2FL(ZCONFTM)
!*
!-----------------------------------------------------------------------

!        4.             LATITUDE FLAG
!                       ------------- 


!*          4.1         LATITUDE FLAG

ZCONFLT    = 100._JPRB
IF(IPFLLA /= NMDI)                THEN
  IF(.NOT.(PVALUES(IPFLLA,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLLA,KN) <= RUPMLIM     )) THEN
    ZCONFLT = PVALUES(IPFLLA,KN)
  ENDIF
ENDIF

!*          4.2         CMA LATITUDE FLAG

KLTFLG = ICN2FL(ZCONFLT)
!*
!-----------------------------------------------------------------------

!        5.             LONGITUDE FLAG
!                       -------------- 


!*          5.1         LONGITUDE FLAG

ZCONFLN    = 100._JPRB
IF(IPFLLO /= NMDI)                THEN
  IF(.NOT.(PVALUES(IPFLLO,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLLO,KN) <= RUPMLIM     )) THEN
    ZCONFLN = PVALUES(IPFLLO,KN)
  ENDIF
ENDIF

!*          5.2         CMA LONGITUDE FLAG

KLNFLG = ICN2FL(ZCONFLN)
!*
!-----------------------------------------------------------------------

!        6.             ALTITUDE FLAG
!                       -------------


!*          6.1         ALTITUDE FLAG

ZCONFAL    = 100._JPRB
IF(IPFLAL /= NMDI)                THEN
  IF(.NOT.(PVALUES(IPFLAL,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLAL,KN) <= RUPMLIM     )) THEN
    ZCONFAL = PVALUES(IPFLAL,KN)
  ENDIF
ENDIF

!*          6.2         CMA ALTITUDE FLAG

KALFLG = ICN2FL(ZCONFAL)
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

RETURN
END SUBROUTINE CCON2FLG
