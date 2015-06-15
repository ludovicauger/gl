SUBROUTINE LCNORTL(YDFIELDS,YDMTRAJ)

!**** *LCNORTL*  - Operator to localize a perturbation in gg space

!     Purpose.
!     --------
!     To localize an input field into a localized area.

!**   Interface.
!     ----------
!        *CALL* *LCNORTL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Roberto Buizza                     *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-02-01
!        G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        F. Vana   5-Dec-2013 arguments update for GET_TRAJ_SPEC
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPRB
USE YOMVAR   , ONLY : LTRREF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT3   , ONLY : NSTEP
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC


IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "stepo.intfb.h"
#include "stepotl.intfb.h"

!     CHARACTER*9 CLCONF
!   1 : configuration of WRTRA      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations
!-----------------------------------------------------------------------

!*    1. Trajectory.
!     --------------


IF (LHOOK) CALL DR_HOOK('LCNORTL',0,ZHOOK_HANDLE)
IF (.NOT.LTRAJGP) THEN
  IF (LTRREF) THEN
    CALL STEPO(YDFIELDS,YDMTRAJ,'BK0000000', SPA3)
  ELSE
    CALL GSTATS(15,0)
    CALL GET_TRAJ_SPEC(YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,SPA5,NSTEP)
    CALL GSTATS(15,1)
    CALL STEPO(YDFIELDS,YDMTRAJ,'0K0000000', SPA3)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2. Define the correct configuration and call STEPOTL.
!     -----------------------------------------------------

!     NB: CLCONF(5)='L' to call the gg localization routine LCNORGG

CALL STEPOTL(YDFIELDS,YDMTRAJ,'0GB0L0AA0', SPA3)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LCNORTL',1,ZHOOK_HANDLE)
END SUBROUTINE LCNORTL

