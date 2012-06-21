SUBROUTINE LAINORTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF &
          &,KVLAG,KWLAG,KTLAG,LDPLANE &
          &,LDSLPHY,LDADVO3,LD2TLFF1 &
          &,PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
          &,PO3L9,PCL9,PX &
          &,PURL5,PVRL5,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95 &
          &,PO3L95,PCL95,PX5 &
          &,PINDX,PINDY &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
          &,PLOCEN,PMUCEN &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PDP9,PU9,PV9,PT9,PQ9 &
          &,PO39,PC9 &
          &,PZUZ9,PZVZ9 &
          &,PLON5,PLAT5 &
          &,PO5,PQ5 &
          &,PDP95,PU95,PV95,PT95,PQ95 &
          &,PO395,PC95,PZUZ95,PZVZ95 &
          &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
          &,PUP9,PVP9,PTP9,PQP9,PO3P9 &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,PDVER,PVINTW &
          &,PDLO5 &
          &,PDLAT5,PCLA5,PDVER5,PVINTW5 &
          &,CDLOCK)

#ifdef DOC
!**** *LAINORTL- semi-LAgrangian scheme:(Interpolation)
!                                        (tangent-linear version)
!                INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINORTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KBUF    - number of buffers.
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSLPHY - split physics in semi lagrangian mode
!          LDADVO3 - .T. if advection of thermodynamic ozone.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          PURL    - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL    - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PUL9    - Quantity to interpolate at O in U-wind eqn.
!          PVL9    - Quantity to interpolate at O in V-wind eqn.
!          PUL0    - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVL0    - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTL9    - Quantity to interpolate at O in temperature eqn.
!          PTL0    - Second quantity to interpolate at O
!                    in the temperature equation (if NTLAG=3).
!          PQL9    - Quantity to interpolate at O in humidity eqn.
!          PO3L9   - Quantity to interpolate at O in "O3"-eqn.
!          PCL9    - 3D quantity to interpolate at O in continuity eqn.
!          PX      - 2D quantity to interpolate at O in continuity eqn.
! ------------------------- trajectory variables -----------------------
!          PURL5   - cf. PURL.
!          PVRL5   - cf. PVRL.
!          PUL95   - cf. PUL9.
!          PVL95   - cf. PVL9.
!          PUL05   - cf. PUL0.
!          PVL05   - cf. PVL0.
!          PTL95   - cf. PTL9.
!          PTL05   - cf. PTL0.
!          PQL95   - cf. PQL9.
!          PO3L95  - cf. PO3L9.
!          PCL95   - cf. PCL9.
!          PX5     - cf. PX.
! ----------------------------------------------------------------------
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.

!        INPUT/OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
! ------------------------- trajectory variables -----------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
! ----------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PDP9    - Interpolated 2D term at O for continuity equation.
!          PU9     - Interpolated quantity at O in the U-wind eqn.
!          PV9     - Interpolated quantity at O in the V-wind eqn.
!          PT9     - Interpolated quantity at O in the temperature eqn.
!          PQ9     - Interpolated quantity at O in the humidity eqn.
!          PO39    - Interpolated quantity at O in the "O3" eqn.
!          PC9     - Interpolated 3D quantity at O in the cont. eqn.
!          PZUZ9   - Used if L2TLFF=.T. to store U interpolated at O.
!          PZVZ9   - Used if L2TLFF=.T. to store V interpolated at O.
! ------------------------- trajectory variables -----------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PDP95   - cf. PDP9.
!          PU95    - cf. PU9.
!          PV95    - cf. PV9.
!          PT95    - cf. PT9.
!          PQ95    - cf. PQ9.
!          PO395   - cf. PO39.
!          PC95    - cf. PC9.
!          PZUZ95  - cf. PZUZ9.
!          PZVZ95  - cf. PZVZ9.
! ----------------------------------------------------------------------

!        ADDITIONAL INPUT:
!          PULP9   - additional quantity in U-wind eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PVLP9   - additional quantity in V-wind eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PTLP9   - additional quantity in T eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PQLP9   - additional quantity in q eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PO3LP9  - additional quantity in ozone eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).

!        ADDITIONAL OUTPUT:
!          PUP9    - Interpolated quantity at O in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVP9    - Interpolated quantity at O in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTP9    - Interpolated quantity at O in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PQP9    - Interpolated quantity at O in q eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PO3P9   - Interpolated quantity at O in ozone eqn
!                    for split physics (if LDSLPHY=.T. only).

!        ADDITIONAL INPUT/OUTPUT:
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
! ------------------------- trajectory variables -----------------------
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
! ----------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINBTL.
!        Is called by LAPINEBTL (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/07/13 
!      Modified 00-06-12 by C. Temperton: Bugfixes related to vertical
!                                         bounding of departure point.
!      Modified August 2000 by Deborah Salmond to split into _traj and _int
!      Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSLPHY
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LD2TLFF1
REAL_B,INTENT(IN) ::  PURL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3L95(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX5   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PINDX(KPROMA)
REAL_B,INTENT(IN) ::  PINDY(KPROMA)
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI5(KPROMA,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PU9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PV9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PT9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO39(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PC9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZUZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZVZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP95(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PU95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PV95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PT95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO395(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PC95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZUZ95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZVZ95 (KPROMA,KFLEV)

! * ADDITIONAL INPUT:
REAL_B,INTENT(IN) ::  PULP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)

! * ADDITIONAL OUTPUT:
REAL_B,INTENT(OUT) ::  PUP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3P9(KPROMA,KFLEV)

! * ADDITIONAL INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(INOUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLO (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,2:4)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IWISA(3)
INTEGER_M :: IXLAG(6)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IROT

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAINORTL') CALL ABOR1('LAINORTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IWISA(1)=3
IWISA(3)=0

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

IWISA(2)=3

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

CALL LARCINBTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
           &,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KBUF,IWISA,IXLAG,IROT &
           &,LDPLANE &
           &,LDSLPHY,LDADVO3,LD2TLFF1 &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
           &,PLOCEN,PMUCEN &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
           &,PURL,PVRL,PX &
           &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9,PO3L9,PCL9 &
           &,PURL5,PVRL5,PX5 &
           &,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95,PO3L95,PCL95 &
           &,PLON,PLAT,PO,PQ &
           &,PDP9 &
           &,PU9,PV9,PT9,PQ9,PO39,PC9,PZUZ9,PZVZ9 &
           &,PLON5,PLAT5,PO5,PQ5 &
           &,PDP95 &
           &,PU95,PV95,PT95,PQ95,PO395,PC95,PZUZ95,PZVZ95 &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &  ! ldslphy=.T.: TL not yet coded.
           &,PUP9,PVP9,PTP9,PQP9,PO3P9 &       ! ldslphy=.T.: TL not yet coded.
           &,KL0,KLH0 &
           &,PDLO,PDLAT,PCLA,PDVER,PVINTW &
           &,PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5 &
           &,'LARCINBTL')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINORTL



