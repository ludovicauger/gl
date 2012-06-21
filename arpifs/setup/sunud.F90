SUBROUTINE SUNUD(KULOUT)

!**** *SUNUD* * - ROUTINE TO INITIALIZE COEFS FOR NUDGING

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMNUD

!**   INTERFACE.
!     ----------
!        *CALL* *SUNUD(KULOUT)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMNUD

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        Michel Deque *CNRM*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-07-01
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULNAM
USE YOMNUD   , ONLY : NFNUDG   ,NTNUDG   ,LNUDG    ,LNUDDI   ,&
 & LNUDLP   ,LNUDRM   ,LNUDSD   ,LNUDSH   ,LNUDSM   ,&
 & LNUDST   ,LNUDSV   ,LNUDTE   ,LNUDVO   ,XNUDDI   ,&
 & XNUDLP   ,XNUDRM   ,XNUDSD   ,XNUDSH   ,XNUDSM   ,&
 & XNUDST   ,XNUDSV   ,XNUDTE   ,XNUDVO  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "namnud.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

IF (LHOOK) CALL DR_HOOK('SUNUD',0,ZHOOK_HANDLE)
LNUDG= .FALSE.
NFNUDG=0
NTNUDG=1
XNUDTE =0._JPRB
XNUDSH =0._JPRB
XNUDDI =0._JPRB
XNUDVO =0._JPRB
XNUDSV =0._JPRB
XNUDLP =0._JPRB
XNUDST =0._JPRB
XNUDSM =0._JPRB
XNUDRM =0._JPRB
XNUDSD =0._JPRB
!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

CALL POSNAM(NULNAM,'NAMNUD')
READ(NULNAM,NAMNUD)
ZEPS=1.E-12_JPRB
LNUDTE=(XNUDTE > ZEPS)
LNUDSH=(XNUDSH > ZEPS)
LNUDDI=(XNUDDI > ZEPS)
LNUDVO=(XNUDVO > ZEPS)
LNUDSV=(XNUDSV > ZEPS)
LNUDLP=(XNUDLP > ZEPS)
LNUDST=(XNUDST > ZEPS)
LNUDSM=(XNUDSM > ZEPS)
LNUDRM=(XNUDRM > ZEPS)
LNUDSD=(XNUDSD > ZEPS)
LNUDG=(LNUDG.AND.(LNUDTE.OR.LNUDSH.OR.LNUDDI &
 & .OR.LNUDVO.OR.LNUDSV.OR.LNUDLP &
 & .OR.LNUDST.OR.LNUDSM.OR.LNUDRM.OR.LNUDSD))   

!      -----------------------------------------------------------

!*       3.    PRINTS FINAL VALUES.
!              --------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMNUD '')')
WRITE(UNIT=KULOUT,FMT='(&
 & '' LNUDG  ='',L2,   '' NFNUDG  ='',I2,  '' NTNUDG  ='',I2/&
 & '' XNUDDI ='',E10.4,'' XNUDLP ='',E10.4,'' XNUDRM ='',E10.4, &
 & '' XNUDSD ='',E10.4,'' XNUDSH ='',E10.4,'' XNUDSM ='',E10.4/&
 & '' XNUDST ='',E10.4,&
 & '' XNUDSV ='',E10.4,'' XNUDTE ='',E10.4,'' XNUDVO ='',E10.4/&
 & '' LNUDDI ='',L2,'' LNUDLP ='',L2,'' LNUDRM ='',L2, &
 & '' LNUDSD ='',L2,'' LNUDSH ='',L2,'' LNUDSM ='',L2/&
 & '' LNUDST ='',L2,&
 & '' LNUDSV ='',L2,'' LNUDTE ='',L2,'' LNUDVO ='',L2 &
 & )')&
 & LNUDG,  NFNUDG, NTNUDG,&
 & XNUDDI, XNUDLP, XNUDRM, XNUDSD, XNUDSH, XNUDSM, XNUDST,&
 & XNUDSV, XNUDTE, XNUDVO,&
 & LNUDDI, LNUDLP, LNUDRM, LNUDSD, LNUDSH, LNUDSM, LNUDST,&
 & LNUDSV, LNUDTE, LNUDVO  

!      -----------------------------------------------------------

!*       4.    VARIOUS CHECKINGS.
!              ------------------

IF(LNUDG.AND.(NFNUDG == 0)) THEN
  WRITE(KULOUT,FMT='('' WHEN NUDGING, NFNUDG MUST BE >0 '')')
  CALL ABOR1('SUNUD: ABOR1 CALLED')
ENDIF

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUNUD',1,ZHOOK_HANDLE)
END SUBROUTINE SUNUD
