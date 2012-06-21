SUBROUTINE GETVLFLSD(KFLPOS,KSDPOS,KSBPOS,&
                    &KN,PVALUES,KDIM1,KDIM2,&
                    &LDQC,LDSD,LDBIAS,&
                    &KVALPN,PVALUE,KCLEAR,PCLEAR,&
                    &KFLAG,PSD,LDBIASCVT)

!**** SUBROUTINE GEVLFLSD - GET RADIANCE AND IT'S FLAG AND SD

!        D. VASILJEVIC     ECMWF     04/07/94
!        R. Munro - based on GETVLFL 06/05/99

!     PURPOSE
!     -------

!     GET RADIANCE AND IT'S FLAG AND SD

!**   INTERFACE
!     ---------

!        CALL GETVLFSD(KFLPOS,KSDPOS,KSBPOS,
!                      KN,PVALUES,KDIM1,KDIM2,
!                      LDQC,LSD,LDBIAS,
!                      KVALPN,PVALUE,KCLEAR,PCLEAR,
!                      KSDVAL,KFLAG,LDBIASCVT)
!     WHERE:
!            KFLPOS    = FLAG POSITION ARRAY
!            KSDPOS    = SD POSITION ARRAY
!            KSBPOS    = SUB. VALUES POSITION ARRAY
!            KN        = BUFR REPORT SQ. NO.  
!            PVALUES   = EXPANDED VALUES
!            KDIM1     = DIMENSION 1
!            KDIM2     = DIMENSION 2
!            LDQC      = QC INDICATOR
!            LDSD      = QC INDICATOR
!            LDBIAS    = BIAS CORRECTION INDICATOR
!            KVALPN    = VALUE/FLAG POINTER
!            PVALUE    = VALUE
!            KCLEAR    = POINTER TO PERCENT CLEAR INFO
!            PCLEAR    = PERCENT CLEAR INFO
!            KFLAG     = FLAG
!            PSD       = SD
!            LDBIASCVT = BIAS CORRECTED VALUE TAKEN SWITCH

!     METHOD
!     ------

!        THE OBSERVED VALUE/FLAG/SD FROM BUFR REPORT.

!     EXTERNALS
!     ---------
!
!     MODIFICATIONS
!     -------------
!     28/8/2001 Christina Koepken : introduction of percent clear info extraction
!    07/11/2001 Christina Koepken : unable use of %confidence information 
!                     for variable data flag (-> rdb-flag), QC of data done
!                     using %clear, stdv information (in blacklisting/thinning)
!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,&
           &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
           &RTICE    ,RMDI     ,RUPMLIM  ,RDWMLIM  ,EPSMAC
USE YOMMKCMA , ONLY : LBIASCVO

USE YOMIOD   , ONLY : NOUT

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KFLAG
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KVALPN
INTEGER(KIND=JPIM) :: KCLEAR

!     DUMMY LOGICAL SCALARS
LOGICAL LDQC
LOGICAL LDSD
LOGICAL LDBIAS
LOGICAL LDBIASCVT

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PVALUE, PSD, PCLEAR
REAL(KIND=JPRB) :: PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: KFLPOS(KDIM1,KDIM2),KSDPOS(KDIM1,KDIM2),KSBPOS(KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IFLAG, IPFLAG, IPSD, IPSUBV,  KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG, ZCONF, ZVALUE, ZSD, ZCLEAR



!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

ZVALUE = RMDI
ZCLEAR = RMDI
IFLAG  =   0
ZSD    = RMDI
ZCONF  = 100._JPRB
!*
!-----------------------------------------------------------------------

!        1.             GET OBSERVED VALUE/FLAG
!                       -----------------------

LDBIASCVT = .FALSE.

!*          1.1         VALUE

IF(.NOT.(PVALUES(KVALPN,KN) >= RDWMLIM.AND.&
         &PVALUES(KVALPN,KN) <= RUPMLIM     )) THEN
  ZVALUE = PVALUES(KVALPN,KN)
ELSE
  GO TO 130
ENDIF

!*          1.1.1       PERCENTAGE OF CLEAR PIXELS IN VALUE
IF(.NOT.(PVALUES(KCLEAR,KN) >= RDWMLIM.AND.&
         &PVALUES(KCLEAR,KN) <= RUPMLIM     )) THEN
    ZCLEAR = PVALUES(KCLEAR,KN)
ENDIF

!*          1.2         FLAG

!*          1.2.1       SEE IF QC PRESENT

IF(.NOT.LDQC)                                   GO TO 120

!*          1.2.2       CHECK FOR PRESENCE AND IF SO TAKE IT

IPFLAG = KFLPOS(KVALPN,KN)
IF(IPFLAG /= NMDI)     THEN
  IF(.NOT.(PVALUES(IPFLAG,KN) >= RDWMLIM.AND.&
   &PVALUES(IPFLAG,KN) <= RUPMLIM     )) THEN
    ZCONF = PVALUES(IPFLAG,KN)
  ENDIF
ENDIF

!*          1.3.1       SEE IF SD PRESENT

120 CONTINUE
IF(.NOT.LDSD)                                   GO TO 130

!*          1.3.2       CHECK FOR PRESENCE AND IF SO TAKE IT

IPSD = KSDPOS(KVALPN,KN)
IF(IPSD /= NMDI)     THEN
  IF(.NOT.(PVALUES(IPSD,KN) >= RDWMLIM.AND.&
   &PVALUES(IPSD,KN) <= RUPMLIM     )) THEN
    ZSD = PVALUES(IPSD,KN)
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
PCLEAR = ZCLEAR
! exclude %confidence information from being used for variable flag (-> rdb flag)
!cck IFLAG  = ICN2FL(ZCONF)
IFLAG  = 0

KFLAG  = IFLAG
PSD    = ZSD
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE GETVLFLSD
