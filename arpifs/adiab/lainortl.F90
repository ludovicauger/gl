SUBROUTINE LAINORTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
 & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KVLAG,KWLAG,KTLAG,LDPLANE,&
 & LDSLPHY,LD2TLFF1,&
 & PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,&
 & PCL9,PX,&
 & PURL5,PVRL5,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,&
 & PCL95,PX5,&
 & PINDX,PINDY,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
 & PLON,PLAT,&
 & PO,PQ,&
 & PDP9,PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & PZUZ9,PZVZ9,&
 & PLON5,PLAT5,&
 & PO5,PQ5,&
 & PDP95,PU95,PV95,PT95,PGFL95,&
 & PC95,PZUZ95,PZVZ95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,PDVER,PVINTW,&
 & PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & CDLOCK)  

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
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSLPHY - split physics in semi lagrangian mode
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
!          PGFLL9  - Quantity to interpolate at O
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
!          PGFLL95 - cf. PGFLL9.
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
!          PGFL9   - Interpolated quantity at O 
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
!          PGFL95  - cf. PGFL9.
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
!          PGFLLP9 - additional quantity in eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).

!        ADDITIONAL OUTPUT:
!          PUP9    - Interpolated quantity at O in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVP9    - Interpolated quantity at O in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTP9    - Interpolated quantity at O in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PGFLP9  - Interpolated quantity at O 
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOM_YGFL , ONLY : YGFL

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL95(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)                  :: PINDX(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PINDY(KPROMA) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)                  :: PDSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)                  :: PC2P1 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)                  :: PLOCEN ! Argument NOT used
REAL(KIND=JPRB)                  :: PMUCEN ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)                  :: PGECLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGESLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFL9(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PC9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZUZ9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZVZ9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFL95(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PC95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZUZ95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZVZ95(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PULP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVLP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTLP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLLP9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUP9(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVP9(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTP9(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLP9(KPROMA,KFLEV,YGFL%NUMFLDS) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,KFLEV,2:4) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * OUTPUT:
! * ADDITIONAL INPUT:
! * ADDITIONAL OUTPUT:
! * ADDITIONAL INPUT/OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)

INTEGER(KIND=JPIM) :: IROT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "larcinbtl.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LAINORTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LAINORTL') CALL ABOR1('LAINORTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IWISA=3

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

CALL LARCINBTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & IWISA,IXLAG,IROT,&
 & LDPLANE,&
 & LDSLPHY,LD2TLFF1,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
 & PURL,PVRL,PX,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,PCL9,&
 & PURL5,PVRL5,PX5,&
 & PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,PCL95,&
 & PLON,PLAT,PO,PQ,&
 & PDP9,&
 & PU9,PV9,PT9,PGFL9,PC9,PZUZ9,PZVZ9,&
 & PLON5,PLAT5,PO5,PQ5,&
 & PDP95,&
 & PU95,PV95,PT95,PGFL95,PC95,PZUZ95,PZVZ95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,   &! ldslphy=.T.: TL not yet coded.
 & PUP9,PVP9,PTP9,PGFLP9,        &! ldslphy=.T.: TL not yet coded.
 & KL0,KLH0,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & 'LARCINBTL')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAINORTL',1,ZHOOK_HANDLE)
END SUBROUTINE LAINORTL

