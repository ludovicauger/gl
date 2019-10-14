SUBROUTINE LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)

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
!        A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!        O. Marsden   August 2016  Removed use of SPA3

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPRB
USE YOMVAR   , ONLY : LTRREF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT3   , ONLY : NSTEP
USE YOMSP5   , ONLY : SPA5
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE YOMTRAJ  , ONLY : TRAJEC

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to STEPOTL
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL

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
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'BK0000000')
  ELSE
    CALL GSTATS(15,0)
    CALL GET_TRAJ_SPEC(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF,TRAJEC(NSTEP),YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,SPA5,NSTEP)
    CALL GSTATS(15,1)
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0K0000000')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2. Define the correct configuration and call STEPOTL.
!     -----------------------------------------------------

!     NB: CLCONF(5)='L' to call the gg localization routine LCNORGG

CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0GB0L0AA0')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LCNORTL',1,ZHOOK_HANDLE)
END SUBROUTINE LCNORTL

