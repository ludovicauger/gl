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
!      K. Yessad (July 2014): Move some variables.
! -----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOEWCOU  , ONLY : YREWCOU
USE YOMRIP   , ONLY : YRRIP
USE YOMRIP0  , ONLY : NINDAT, NSSSSS

! -----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IHH, IMN, ISS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------
#include "fcttim.func.h"
! -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUWCOU',0,ZHOOK_HANDLE)
ASSOCIATE(CBEGDAT=>YREWCOU%CBEGDAT, NDURAT=>YREWCOU%NDURAT, &
 & NGRIB_HANDLE_FOR_WAM=>YREWCOU%NGRIB_HANDLE_FOR_WAM, NLATW=>YREWCOU%NLATW, &
 & NLONW=>YREWCOU%NLONW, RMISSW=>YREWCOU%RMISSW, &
 & NSTOP=>YRRIP%NSTOP, TSTEP=>YRRIP%TSTEP)
! -----------------------------------------------------------------------

RMISSW = -999._JPRB

NLATW=1
NLONW=1

NGRIB_HANDLE_FOR_WAM=-99

!     DEFINE INITIAL DATE

IHH=NCTH(NSSSSS)
IMN=REAL((NSSSSS-IHH*3600),JPRB)/60._JPRB
ISS=NSSSSS-IHH*3600-IMN*60
WRITE(YREWCOU%CBEGDAT(1:8),'(I8)') NINDAT
WRITE(YREWCOU%CBEGDAT(9:14),'(I6.6)') IHH*10000+IMN*100+ISS

!     DURATION IN MINUTES 

NDURAT=REAL(NSTOP,JPRB)*TSTEP/60._JPRB+0.01_JPRB

! -----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUWCOU',1,ZHOOK_HANDLE)
END SUBROUTINE SUWCOU
