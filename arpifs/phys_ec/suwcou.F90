SUBROUTINE SUWCOU

!**** *SETWCOU* - PRESET CONSTANTS *COMWCOU*.

!     PURPOSE.
!     --------

!           PRESET CONSTANTS IN *YOEWCOU*.

!     INTERFACE.
!     ----------

!           *SETWCOU* IS CALLED FROM *INICOM*.

!     EXTERNALS
!     ---------

!           NONE.

!     AUTHOR.
!     -------
!      P. VITERBO      E.C.M.W.F.      07/10/88

!     MODIFICATIONS.
!     --------------
!      Modified 05/01/14 G. Mozdzynski Optimise coupling communications
!      D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!      Modified 06/08/16 J. Bidlot CBEGDAT is now 14 character long 
!      MODIFIED 08/02/01 J. Bidlot introduce WVWAMINIT
! -----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOEWCOU  , ONLY : NLONW, NLATW, NDURAT, CBEGDAT, RMISSW, NGRIB_HANDLE_FOR_WAM
USE YOMDYN   , ONLY : YRDYN
USE YOMCT0   , ONLY : NSTOP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS

! -----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IHH, IMN, ISS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------
#include "fcttim.func.h"
! -----------------------------------------------------------------------
ASSOCIATE(TSTEP=>YRDYN%TSTEP)
IF (LHOOK) CALL DR_HOOK('SUWCOU',0,ZHOOK_HANDLE)
! -----------------------------------------------------------------------

RMISSW = -999._JPRB

NLATW=1
NLONW=1

NGRIB_HANDLE_FOR_WAM=-99

!     DEFINE INITIAL DATE

IHH=NCTH(NSSSSS)
IMN=REAL((NSSSSS-IHH*3600),JPRB)/60._JPRB
ISS=NSSSSS-IHH*3600-IMN*60
WRITE(CBEGDAT(1:8),'(I8)') NINDAT
WRITE(CBEGDAT(9:14),'(I6.6)') IHH*10000+IMN*100+ISS

!     DURATION IN MINUTES 

NDURAT=REAL(NSTOP,JPRB)*TSTEP/60._JPRB+0.01_JPRB

! -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUWCOU',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUWCOU
