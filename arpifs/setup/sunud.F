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
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMNUD   , ONLY : NFNUDG   ,NTNUDG   ,LNUDG    ,LNUDDI   ,
     &            LNUDLP   ,LNUDRM   ,LNUDSD   ,LNUDSH   ,LNUDSM   ,
     &            LNUDST   ,LNUDSV   ,LNUDTE   ,LNUDVO   ,XNUDDI   ,
     &            XNUDLP   ,XNUDRM   ,XNUDSD   ,XNUDSH   ,XNUDSM   ,
     &            XNUDST   ,XNUDSV   ,XNUDTE   ,XNUDVO

      IMPLICIT LOGICAL (L)
#include "namnud.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      LNUDG= .FALSE.
      NFNUDG=0
      NTNUDG=1
      XNUDTE =0.
      XNUDSH =0.
      XNUDDI =0.
      XNUDVO =0.
      XNUDSV =0.
      XNUDLP =0.
      XNUDST =0.
      XNUDSM =0.
      XNUDRM =0.
      XNUDSD =0.
!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMNUD')
      READ(NULNAM,NAMNUD)
      ZEPS=1.E-12
      LNUDTE=(XNUDTE.GT.ZEPS)
      LNUDSH=(XNUDSH.GT.ZEPS)
      LNUDDI=(XNUDDI.GT.ZEPS)
      LNUDVO=(XNUDVO.GT.ZEPS)
      LNUDSV=(XNUDSV.GT.ZEPS)
      LNUDLP=(XNUDLP.GT.ZEPS)
      LNUDST=(XNUDST.GT.ZEPS)
      LNUDSM=(XNUDSM.GT.ZEPS)
      LNUDRM=(XNUDRM.GT.ZEPS)
      LNUDSD=(XNUDSD.GT.ZEPS)
      LNUDG=(LNUDG.AND.(LNUDTE.OR.LNUDSH.OR.LNUDDI
     &   .OR.LNUDVO.OR.LNUDSV.OR.LNUDLP
     &   .OR.LNUDST.OR.LNUDSM.OR.LNUDRM.OR.LNUDSD)) 

!      -----------------------------------------------------------

!*       3.    PRINTS FINAL VALUES.
!              --------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMNUD '')')
      WRITE(UNIT=KULOUT,FMT='(
     & '' LNUDG  ='',L2,   '' NFNUDG  ='',I2,  '' NTNUDG  ='',I2/
     & '' XNUDDI ='',E10.4,'' XNUDLP ='',E10.4,'' XNUDRM ='',E10.4, 
     & '' XNUDSD ='',E10.4,'' XNUDSH ='',E10.4,'' XNUDSM ='',E10.4/
     & '' XNUDST ='',E10.4,
     & '' XNUDSV ='',E10.4,'' XNUDTE ='',E10.4,'' XNUDVO ='',E10.4/
     & '' LNUDDI ='',L2,'' LNUDLP ='',L2,'' LNUDRM ='',L2, 
     & '' LNUDSD ='',L2,'' LNUDSH ='',L2,'' LNUDSM ='',L2/
     & '' LNUDST ='',L2,
     & '' LNUDSV ='',L2,'' LNUDTE ='',L2,'' LNUDVO ='',L2
     &     )')
     & LNUDG,  NFNUDG, NTNUDG,
     & XNUDDI, XNUDLP, XNUDRM, XNUDSD, XNUDSH, XNUDSM, XNUDST,
     & XNUDSV, XNUDTE, XNUDVO,
     & LNUDDI, LNUDLP, LNUDRM, LNUDSD, LNUDSH, LNUDSM, LNUDST,
     & LNUDSV, LNUDTE, LNUDVO

!      -----------------------------------------------------------

!*       4.    VARIOUS CHECKINGS.
!              ------------------

      IF(LNUDG.AND.(NFNUDG.EQ.0)) THEN
        WRITE(KULOUT,FMT='('' WHEN NUDGING, NFNUDG MUST BE >0 '')')
        CALL ABOR1('SUNUD: ABOR1 CALLED')
      ENDIF


!      ----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUNUD
