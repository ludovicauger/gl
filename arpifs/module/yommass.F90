MODULE YOMMASS

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!-----------------------------------------------------------------------

!*    Global mass variables required for mass correction,
!     to prevent mass-drift in extended integrations.

!     Global average values are calculated in CPG via a call
!     to the new routine GAVGE for ln(ps) as the prognostic variable.

!     Mike Blackburn, U.G.A.M.P.  17/05/96.  Original version.
!     Ben Edgington, UGAMP        3/2/97     Changes for IFS15r1
!     David Dent,    ECMWF        5/6/97     Added to CY16R2

! GMASSI  : mass at start of integration.
! GMASS0  : mass at current timestep.
! GMASS9  : mass at previous timestep.
! LMASCOR : switch to control whether mass correction is applied.
! LMASPRT : switch to control whether mass diagnostics are printed.
! XMSPT0  : globally averaged surface pressure at current time step.
!           in the case of ln(ps) being the prognostic variable.

REAL(KIND=JPRB) :: XMSPT0
REAL(KIND=JPRB) :: GMASSI
REAL(KIND=JPRB) :: GMASS0
REAL(KIND=JPRB) :: GMASS9
LOGICAL :: LMASCOR
LOGICAL :: LMASPRT

!-----------------------------------------------------------------------
END MODULE YOMMASS
