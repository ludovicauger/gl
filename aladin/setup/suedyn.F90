SUBROUTINE SUEDYN

!**** *SUEDYN*   - Initialize specific constants and control for the dynamics
!                          for ALADIN
!     Purpose.
!     --------
!           Initialize YEMDYN.

!**   Interface.
!     ----------
!        *CALL* *SUEDYN

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YEMDYN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      ALADIN/MICECO
!      Original : 92-04-30

!     Modifications.
!     --------------
!      Modified : 02-03-22 M. Jerczynski : removal of RBELL1 and RBELL2
!      R. El Khatib : 01-08-07 Pruning options
!      Modified : 02-04-11 A. Bogatchev : Adding TCDIS
!      Modified : 03-10-01 C.Moussy : count the number of coupling fields
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!      K. YESSAD (Aug 2005): calls to SUEHDF and SUELDYNB moved in SUDYN.
!      K. YESSAD (Aug 2005): call to SUEHEL has been removed, the SI scheme
!       is now done like in ARPEGE (Helmholtz equation is solved in the
!       normal mode space).
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LRUBC
USE YOMCST   , ONLY : RD       ,RCVD     ,RKAPPA   ,RPI
USE YOMDIM   , ONLY : NSMAX
USE YOMDYN   , ONLY : RTEMRB
USE YEMDYN   , ONLY : XKCOEF   ,TCDIS
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMGEM   , ONLY : YRVAB    ,RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY
USE YEMLAP   , ONLY : NCPLN    ,NPNE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JM, JN

REAL(KIND=JPRB) :: ZDELTA, ZEPS, ZJM, ZJN, ZPRETP, ZXXX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

#include "nemdyn.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values
!        ------------------------

TCDIS=0.5_JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default value and print the final one
!        --------------------------------------------------

CALL POSNAM(NULNAM,'NEMDYN')
READ(NULNAM,NEMDYN)

ZEPS=1.E-12_JPRB

! * TCDIS:
IF(TCDIS>1.0_JPRB.OR.TCDIS<0.0_JPRB) THEN
  TCDIS = 0.5_JPRB
  WRITE(NULOUT,'('' WRONG VALUE FOR TCDIS '',F5.1,'' TCDIS SET TO 0.5'')') TCDIS
ELSE
  WRITE(NULOUT,'('' TCDIS='',F8.2)') TCDIS
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE RADIATIVE UPPER BDY CONDICITON COEFF.
!              ------------------------------------------------

IF (LRUBC) THEN
  IF ((ABS(YRVAB%VBH(0)) > ZEPS).OR.(ABS(YRVAB%VBH(1)) > ZEPS)) THEN
    WRITE(NULOUT,*) 'YRVAB%VBH(0) /= 0..OR.YRVAB%VBH(1) /= 0 IS IN ',&
     & 'CONTRADICTION WITH UPPER BOUNDARY CONDITION (LRUBC)'  
    CALL ABOR1('SUEDYN : ABOR1 CALLED')
  ENDIF
  ZDELTA=2.0_JPRB+RCVD/RD
  ZPRETP=(YRVAB%VAH(1)*(2.0_JPRB+ZDELTA**2)-&
   & SQRT(YRVAB%VAH(1)**2*(2.0_JPRB+ZDELTA**2)**2-4._JPRB*YRVAB%VAH(1)**2))*0.5_JPRB  
  ZXXX=2.0_JPRB*ZPRETP*RPI      *RSTRET/(RKAPPA *RD    *RTEMRB)**0.5_JPRB
  DO JN=0,NSMAX
    ZJN=REAL(JN,JPRB)/ELY
    DO JM=0,NCPLN(JN)-1
      ZJM=REAL(JM,JPRB)/ELX
      XKCOEF(NPNE(JN)+JM)=-ZXXX*(ZJM**2+ZJN**2)**0.5_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUEDYN
