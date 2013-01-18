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
!      A. Mary (Jan 2012) : remove XKCOEF (useless) and add LESIDG and
!       semi-implicit initialization
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LNHDYN
USE YOMDIM   , ONLY : NFLEVG
USE YOMDYN   , ONLY : SITIME
USE YEMDYN   , ONLY : TCDIS    ,RTHRESIDG,LESIDG
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMGEM   , ONLY : RSTRET
USE YEMGEO   , ONLY : LMRT
USE YOMINI   , ONLY : NEINI
USE YOMLDDH  , ONLY : LSDDH
USE YOEWCOU  , ONLY : LWCOU

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posnam.intfb.h"
#include "sunhsi.intfb.h"
#include "susi.intfb.h"

!     ------------------------------------------------------------------

#include "nemdyn.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values
!        ------------------------

TCDIS=0.5_JPRB
! RTHRESIDG remains high until LESIDG option has been entirely coded. 
RTHRESIDG=0.5_JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default value and print the final one
!        --------------------------------------------------

CALL POSNAM(NULNAM,'NEMDYN')
READ(NULNAM,NEMDYN)

! * TCDIS:
IF(TCDIS>1.0_JPRB.OR.TCDIS<0.0_JPRB) THEN
  TCDIS = 0.5_JPRB
  WRITE(NULOUT,'('' WRONG VALUE FOR TCDIS '',F5.1,'' TCDIS SET TO 0.5'')') TCDIS
ELSE
  WRITE(NULOUT,'('' TCDIS='',F8.2)') TCDIS
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

! ky: In the 3D model, when NSTOP=0, the setup of the SI scheme should be
!     called each time we need to call CPG at instant 0 (for example to do
!     diagnostics). This is the case for example if LSDDH=T.
!     The test should be consistent with CNT4 code.

LESIDG = (NCONF<900).AND.LMRT.AND.(ABS(RSTRET-1.0_JPRB)>RTHRESIDG)

IF ( ((NSTOP > 0).OR.(NEINI /= 0).OR.(NSTOP==0.AND.LSDDH).OR. &
 & (NSTOP==0.AND.LWCOU)).AND.(NFLEVG > 1) ) THEN

  ! Setup of the SI scheme for 3D models.
  IF (LNHDYN) THEN
    SITIME=-1.0_JPRB
    CALL SUNHSI(NULOUT,.TRUE.)
  ELSE
    CALL SUSI(NULOUT)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    PRINTINGS
!              ---------

WRITE(NULOUT,*) ''
WRITE(NULOUT,*) '* SUEDYN: Semi-implicit scheme.'
WRITE(NULOUT,FMT='('' LESIDG = '',L2)') LESIDG
WRITE(NULOUT,FMT='('' RTHRESIDG = '',E14.8)') RTHRESIDG

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUEDYN
