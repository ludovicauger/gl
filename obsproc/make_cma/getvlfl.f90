SUBROUTINE GETVLFL(KFLPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDBIAS,&
                   &KVALPN,&
                   &PVALUE,KFLAG,LDBIASCVT)

!**** SUBROUTINE GEVLFL - GET WIND DIRECTION/SPEED OR U/V COMP.
!                         AND THEIR FLAGS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET WIND DIRECTION/SPEED OR U/V COMP. AND THEIR FLAGS
!     FROM BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETVLF(KFLPOS,KSBPOS,
!                    KN,PVALUES,KDIM1,KDIM2,
!                    LDQC,LDBIAS,
!                    KVALPN,
!                    PVALUE,KFLAG,LDBIASCVT)
!     WHERE:
!            KFLPOS    = FLAG POSITION ARRAY
!            KSBPOS    = SUB. VALUES POSITION ARRAY
!            KN        = BUFR REPORT SQ. NO.  
!            KBCDSQNO  = BUFR CODE TYPE SQ. NO.
!            PVALUES   = EXPANDED VALUES
!            KDIM1     = DIMENSION 1
!            KDIM2     = DIMENSION 2
!            LDQC      = QC INDICATOR
!            LDBIAS    = BIAS CORRECTION INDICATOR
!            KVALPN    = VALUE/FLAG POINTER
!            PVALUE    = VALUE
!            KFLAG     = FLAG
!            LDBIASCVT = BIAS CORRECTED VALUE TAKEN SWITCH

!        GETVLFL IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE OBSERVED VALUE/FLAG FROM BUFR REPORT.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC
USE YOMMKCMA , ONLY : LBIASCVO


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KFLAG
INTEGER_M :: KN
INTEGER_M :: KVALPN

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIAS
LOGICAL LDBIASCVT
LOGICAL LDQC

!     DUMMY REAL SCALARS
REAL_B :: PVALUE

REAL_B ::PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER_M ::KFLPOS (KDIM1,KDIM2)     ,     KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLAG, IPFLAG, IPSUBV, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZCONF, ZVALUE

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

ZVALUE = RMDI
IFLAG  =   0
ZCONF  = 100._JPRB
!*
!-----------------------------------------------------------------------

!        1.             GET OBSERVED VALUE/FLAG
!                       -----------------------


!*          1.1         VALUE

LDBIASCVT = .FALSE.

!*          1.1         VALUE

IF(.NOT.(PVALUES(KVALPN,KN) >= RDWMLIM.AND.&
         &PVALUES(KVALPN,KN) <= RUPMLIM     )) THEN
  ZVALUE = PVALUES(KVALPN,KN)
ELSE
  GO TO 130
ENDIF

!*          1.2         FLAG


!*          1.2.1       SEE IF QC PRESENT

IF(.NOT.LDQC)                                   GO TO 130

!*          1.2.2       CHECK FOR PRESENCE AND IF SO TAKE IT

IPFLAG = KFLPOS(KVALPN,KN)
IF(IPFLAG /= NMDI)     THEN
  IF(.NOT.(PVALUES(IPFLAG,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLAG,KN) <= RUPMLIM     )) THEN
    ZCONF = PVALUES(IPFLAG,KN)
  ENDIF
ENDIF

!*          1.3         IF BIAS CORRECTED TAKE THAT

130 CONTINUE
IF(LBIASCVO)      THEN
  IF(LDBIAS)        THEN
    IPSUBV = KSBPOS(KVALPN,KN)
    IF(IPSUBV /= NMDI)     THEN
      IF(.NOT.(PVALUES(IPSUBV,KN) >= RDWMLIM.AND.&
       &PVALUES(IPSUBV,KN) <= RUPMLIM     )) THEN
        ZVALUE    = PVALUES(IPSUBV,KN)
        ZCONF     = 100._JPRB
        LDBIASCVT = .TRUE.
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*          1.4         ASSIGN VALUE AND CONVERT CONF. INTO FLAG

PVALUE = ZVALUE
IFLAG  = ICN2FL(ZCONF)
KFLAG  = IFLAG
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE GETVLFL
