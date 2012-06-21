SUBROUTINE LAVABOTL(KPROMA &
                 &,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KFPASS &
                 &,KVLAG,KWLAG,KTLAG &
                 &,LDSLPHY,LD2TLFF1,LDADVO3 &
                 &,PUL9,PVL9,PTL9,PQL9,PO3L9,PCL9,PSVL9 &
                 &,PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95 &
                 &,PUL0,PVL0,PTL0 &
                 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
                 &,PUL05,PVL05,PTL05 &
                 &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
                 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
                 &,CDLOCK)

#ifdef DOC
!**** *LAVABOTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                VAlues at the BOundaries: Upper and lower extrapolations.

!     Purpose.
!     --------
!          This subroutine do upper and lower extrapolations of
!          semi-lagrangian quantities for extra-levels JLEV=0
!          and JLEV=KFLEV+1.

!**   Interface.
!     ----------
!        *CALL* *LAVABOTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - last precomputed level.
!          KFLSA   - first level for dimensioning.
!          KFLEN   - last level for dimensioning.
!          KFPASS  - number of passive scalars.
!          KVLAG   - type of discretization of continuity equation.
!          KWLAG   - type of discretization of momentum equations.
!          KTLAG   - type of discretization of temperature equation.
!          LDSLPHY - .T.: split physics tendencies
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDADVO3 - .T. if advection of thermodynamic ozone.

!        INPUT/OUTPUT:
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PQL9    - SL quantity to be interpolated at O for "q" equation.
!          PO3L9   - SL quantity to be interpolated at O for "O3" equation.
!          PCL9    - 3D SL quantity to be interpolated at O for continuity eqn.
!          PSVL9   - SL quantity to be interpolated at O
!                    for the passive scalar equations.
! ------------------------ trajectory variables -----------------------
!          PUL95   - SL quantity to be interpolated at O for U-wind eqn.
!          PVL95   - SL quantity to be interpolated at O for V-wind eqn.
!          PTL95   - SL quantity to be interpolated at O for "T" equation.
!          PQL95   - SL quantity to be interpolated at O for "q" equation.
!          PO3L95  - SL quantity to be interpolated at O for "O3" equation.
!          PCL95   - 3D SL quantity to be interpolated at O for continuity eqn.
! ---------------------------------------------------------------------
!          PUL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!          PWRL0   - "etadot"-component of the wind used for the
!                    research of the medium and origin points.
!          PURL9   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL9   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
! ------------------------ trajectory variables -----------------------
!          PUL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL05   - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PURL05  - U-component of the wind used for the
!                    research of the medium and origin points.
!          PVRL05  - V-component of the wind used for the
!                    research of the medium and origin points.
!          PWRL05  - "etadot"-component of the wind used for the
!                    research of the medium and origin points.
!          PURL95  - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL95  - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
! ---------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           None
!           Called by LACDYNTL.

!     Reference.
!     ----------
!             Arpege documentation Part I  Chapter 3
!                                  Part II Chapter 5 and 6

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/21
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
LOGICAL,INTENT(IN) ::  LDSLPHY
LOGICAL,INTENT(IN) ::  LD2TLFF1
LOGICAL,INTENT(IN) ::  LDADVO3

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PUL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3L9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PUL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3L95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PCL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PURL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVRL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PWRL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PURL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVRL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PURL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVRL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PWRL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PURL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVRL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PULP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3LP9(KPROMA,KFLSA:KFLEN)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAVABOTL') CALL ABOR1('LAVABOTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              NO USE OF TOP AND BOTTOM VALUES COMPUTED IN THE PHYSICS.
!              NORMALLY THESE EXTRAPOLATED VALUES ARE ALWAYS MULTIPLIED
!              BY 0. WE PUT THEM TO 0.
!              --------------------------------------------------------

!        1.1   U,V,T,q,O3,ql,qi,neb and passive scalars.

PURL0(KSTART:KPROF,0)=_ZERO_
PVRL0(KSTART:KPROF,0)=_ZERO_
PWRL0(KSTART:KPROF,0)=_ZERO_
PURL0(KSTART:KPROF,KFLEV+1)=_ZERO_
PVRL0(KSTART:KPROF,KFLEV+1)=_ZERO_
PWRL0(KSTART:KPROF,KFLEV+1)=_ZERO_
PURL05(KSTART:KPROF,0)=_ZERO_
PVRL05(KSTART:KPROF,0)=_ZERO_
PWRL05(KSTART:KPROF,0)=_ZERO_
PURL05(KSTART:KPROF,KFLEV+1)=_ZERO_
PVRL05(KSTART:KPROF,KFLEV+1)=_ZERO_
PWRL05(KSTART:KPROF,KFLEV+1)=_ZERO_
IF (LD2TLFF1) THEN
  PURL9(KSTART:KPROF,0)=_ZERO_
  PVRL9(KSTART:KPROF,0)=_ZERO_
  PURL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVRL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PURL95(KSTART:KPROF,0)=_ZERO_
  PVRL95(KSTART:KPROF,0)=_ZERO_
  PURL95(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVRL95(KSTART:KPROF,KFLEV+1)=_ZERO_
ENDIF
PUL9(KSTART:KPROF,0)=_ZERO_
PVL9(KSTART:KPROF,0)=_ZERO_
PTL9(KSTART:KPROF,0)=_ZERO_
PQL9(KSTART:KPROF,0)=_ZERO_
PUL95(KSTART:KPROF,0)=_ZERO_
PVL95(KSTART:KPROF,0)=_ZERO_
PTL95(KSTART:KPROF,0)=_ZERO_
PQL95(KSTART:KPROF,0)=_ZERO_
IF(LDADVO3) THEN
  PO3L9(KSTART:KPROF,0)=_ZERO_
  PO3L95(KSTART:KPROF,0)=_ZERO_
ENDIF
IF (KWLAG /= 2) THEN
  PUL0(KSTART:KPROF,0)=_ZERO_
  PVL0(KSTART:KPROF,0)=_ZERO_
  PUL05(KSTART:KPROF,0)=_ZERO_
  PVL05(KSTART:KPROF,0)=_ZERO_
ENDIF
IF (KTLAG /= 2) THEN
  PTL0(KSTART:KPROF,0)=_ZERO_
  PTL05(KSTART:KPROF,0)=_ZERO_
ENDIF
PUL9(KSTART:KPROF,KFLEV+1)=_ZERO_
PVL9(KSTART:KPROF,KFLEV+1)=_ZERO_
PTL9(KSTART:KPROF,KFLEV+1)=_ZERO_
PQL9(KSTART:KPROF,KFLEV+1)=_ZERO_
PUL95(KSTART:KPROF,KFLEV+1)=_ZERO_
PVL95(KSTART:KPROF,KFLEV+1)=_ZERO_
PTL95(KSTART:KPROF,KFLEV+1)=_ZERO_
PQL95(KSTART:KPROF,KFLEV+1)=_ZERO_
IF(LDADVO3) THEN
  PO3L9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PO3L95(KSTART:KPROF,KFLEV+1)=_ZERO_
ENDIF
IF (KWLAG /= 2) THEN
  PUL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  PUL05(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVL05(KSTART:KPROF,KFLEV+1)=_ZERO_
ENDIF
IF (KTLAG /= 2) THEN
  PTL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  PTL05(KSTART:KPROF,KFLEV+1)=_ZERO_
ENDIF
PSVL9(KSTART:KPROF,0,1:KFPASS)=_ZERO_
PSVL9(KSTART:KPROF,KFLEV+1,1:KFPASS)=_ZERO_

IF( LDSLPHY ) THEN   !!! T/L NOT YET CODED !!!
  PULP9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVLP9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PTLP9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PQLP9(KSTART:KPROF,KFLEV+1)=_ZERO_

  IF(LDADVO3) PO3LP9(KSTART:KPROF,KFLEV+1)=_ZERO_
ENDIF

!        1.2   Continuity equation terms.

IF (KVLAG == 2.OR.KVLAG == 3) THEN
  PCL9(KSTART:KPROF,0)=_ZERO_
  PCL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PCL95(KSTART:KPROF,0)=_ZERO_
  PCL95(KSTART:KPROF,KFLEV+1)=_ZERO_
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAVABOTL



