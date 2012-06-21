SUBROUTINE LAINORAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KFPASS,KBUF,KSTABUF,KBUFP,KVSEPC,KVSEPL &
          &,KVLAG,KWLAG,KTLAG,LDPLANE &
          &,LDSLPHY,LDADVO3,LD2TLFF1 &
          &,KFLDSLB1,KSLB1,PSLBUF1 &
          &,PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
          &,PO3L9,PSVL9,PCL9,PCL0,PX,PX0 &
          &,PURL5,PVRL5,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95 &
          &,PO3L95,PCL95,PCL05,PX5,PX05 &
          &,PINDX,PINDY,PVETAF,PVETAH,PVETAON,PVETAOX &
          &,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PDP9,PDP0,PU9,PV9,PT9,PQ9 &
          &,PO39,PSV9,PC9 &
          &,PZUZ9,PZVZ9 &
          &,PLON5,PLAT5 &
          &,PO5,PQ5 &
          &,PDP95,PDP05,PU95,PV95,PT95,PQ95 &
          &,PO395,PC95,PZUZ95,PZVZ95 &
          &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
          &,PUP9,PVP9,PTP9,PQP9,PO3P9 &
          &,KLOCK,CDLOCK)

#ifdef DOC
!**** *LAINORAD- semi-LAgrangian scheme:   (adjoint version)
!                INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.

!       Remark: AD code matches with an old version of the direct + TL
!       code where "LAPINE" had not yen been splitted into LAPINEA+LAPINEB.
!       Rewriting (using LAPINEAAD+LAPINEBAD) and cleaning (especially
!       comments and declaration of dummy arguments) has to be done
!       in the future.


!**   Interface.
!     ----------
!        *CALL* *LAINORAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTGLO  - global offset into nproma buffer.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KFPASS  - number of passive scalars.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVSEPC  - vertical separation for use in LARCINAD (cubic interp.)
!          KVSEPL  - vertical separation for use in LARCINAD (linear interp.)
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSLPHY - split physics in semi lagrangian mode
!          LDADVO3 - .T. if advection of thermodynamic ozone.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          KFLDSLB1- second dimension of PSLBUF1
!          KSLB1   - third dimension of PSLBUF1
! ------------------------- trajectory variables -----------------------
!          PURL5   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL5   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PUL05   - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL05   - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PTL95   - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PTL05   - Second quantity to interpolate at the origin point
!                    in the temperature equation (if NTLAG=3).
!          PQL95   - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L95  - Quantity to interpolate at the origin point for
!                    grid-point prognostic ozone.
!          PCL95   - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PCL05   - 3D quantity to interpolate at the origin point
!                    in the continuity equation (expanded copy of PX5).
!          PX5     - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PX05    - 2D quantity to interpolate linearly
!                    at the origin point in the continuity equation
!                    in the case NVLAG=3.
! ----------------------------------------------------------------------
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sinus of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sinus of the grid-point geographical latitude.
!          PGSQM2  - cosinus of the grid-point geographical latitude.
!          PGECLO  - cosinus of the grid-point geographical longitude.
!          PGESLO  - sinus of the grid-point geographical longitude.
!          PDP9    - Interpolated 2D quantity at the origin point
!                    for the continuity equation.
!          PDP0    - Second interpolated 2D quantity at the origin point
!                    for the continuity equation (NVLAG=3).
!          PU9     - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV9     - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PT9     - Interpolated quantity at the origin point for the
!                    temperature equation.
!          PQ9     - Interpolated quantity at the origin point for the
!                    humidity equation.
!          PO39    - Interpolated quantity at the origin point for
!                    grid-point prognostic ozone.
!          PSV9    - Interpolated quantity at the origin point for the
!                    passive scalar equations.
!          PC9     - Interpolated 3D quantity at the origin point
!                    for the continuity equation.
!          PZUZ9   - Interpolated quantity at the origin point for the
!                    U-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]

!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
! ------------------------- trajectory variables -----------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographical latitude.
!          PCOPHI5 - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
! ----------------------------------------------------------------------
!          PSLBUF1 - semi-Lagrangian buffers for interpolation
!          PURL    - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL    - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PUL0    - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL0    - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PTL9    - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PTL0    - Second quantity to interpolate at the origin point
!                    in the temperature equation (if NTLAG=3).
!          PQL9    - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L9   - Quantity to interpolate at the origin point for
!                    grid-point prognostic ozone.
!          PSVL9   - Quantity to interpolate at the origin point in the
!                    passive scalars equations.
!          PCL9    - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PCL0    - 3D quantity to interpolate at the origin point
!                    in the continuity equation (expanded copy of PX).
!          PX      - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PX0     - 2D quantity to interpolate linearly
!                    at the origin point in the continuity equation
!                    in the case NVLAG=3.

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
! ------------------------- trajectory variables -----------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PDP95   - Interpolated 2D quantity at the origin point
!                    for the continuity equation.
!          PDP05   - Second interpolated 2D quantity at the origin point
!                    for the continuity equation (NVLAG=3).
!          PU95    - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV95    - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PT95    - Interpolated quantity at the origin point for the
!                    temperature equation.
!          PQ95    - Interpolated quantity at the origin point for the
!                    humidity equation.
!          PO395   - Interpolated quantity at the origin point for
!                    grid-point prognostic ozone.
!          PC95    - Interpolated 3D quantity at the origin point
!                    for the continuity equation.
!          PZUZ95  - Interpolated quantity at the origin point for the
!                    U-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PZVZ95  - Interpolated quantity at the origin point for the
!                    V-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]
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
!        Calls LARCINAD.
!        Is called by LAPINEAD (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/10/08 
!      Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                         when NVLAG=3.
!      Modified 00-02-09 by C. Temperton: better vectorization in LARCINAD
!      Modified 00-06-12 by C. Temperton: Bugfixes related to vertical
!                                         bounding of departure point.
!      Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDSLPHY



!     INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KVSEPC
INTEGER_M,INTENT(IN) ::  KVSEPL
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LD2TLFF1
INTEGER_M,INTENT(IN) ::  KFLDSLB1
INTEGER_M,INTENT(IN) ::  KSLB1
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
REAL_B,INTENT(IN) ::  PCL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX5   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PINDX(KPROMA)
REAL_B,INTENT(IN) ::  PINDY(KPROMA)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
REAL_B,INTENT(IN) ::  PVETAON
REAL_B,INTENT(IN) ::  PVETAOX
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)
REAL_B,INTENT(IN) ::  PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)

REAL_B,INTENT(IN) ::  PDP9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PDP0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PU9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PV9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PT9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQ9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO39(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSV9(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) ::  PC9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PZUZ9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PZVZ9 (KPROMA,KFLEV)

REAL_B,INTENT(IN) ::  PUP9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVP9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTP9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQP9 (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3P9(KPROMA,KFLEV)

!     INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV5  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSLBUF1(KASLB1,KFLDSLB1,KSLB1)
REAL_B,INTENT(INOUT) ::  PURL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVRL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PQL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PX   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PX0  (KASLB1,KFLDN:KFLDX,KBUF)

REAL_B,INTENT(INOUT) ::  PULP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PQLP9(KASLB1,KFLDN:KFLDX,KBUF)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ(KPROMA,KFLEV)

REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP95(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PU95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PV95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PT95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO395(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PC95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZUZ95 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZVZ95 (KPROMA,KFLEV)
INTEGER_M :: KLOCK(7)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

!     LOCAL:
INTEGER_M :: IWISA(3)
INTEGER_M :: IXLAG(6)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IINC, IROT, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZUF0, ZVETAON, ZVETAOX, ZVF0, ZWF0, ZWRL0, &
          &ZUF05, ZVF05, ZWF05, ZWRL05

!     LOCAL REAL ARRAYS
REAL_B :: ZCOSCO5(KPROMA,KFLEV)
REAL_B :: ZSINCO5(KPROMA,KFLEV)
REAL_B :: ZSINLA5(KPROMA,KFLEV)
REAL_B :: ZCOPHI5(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAINORAD') CALL ABOR1('LAINORAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IWISA(1)=3

IWISA(3)=0    ! => LVENIN=.FALSE.

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

IWISA(2)=3

ZVETAON=(_ONE_-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
ZVETAOX=(_ONE_-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

IF(LDPLANE) THEN    !!! AD not done !!!

! DO JLEV=1,KFLEV
!   DO JROF=KSTART,KPROF

!             computations on horizontal plans.

!     PSINCO(JROF,JLEV)=_TWO_*PSINCO(JROF,JLEV)-PINDY(JROF)
!     PCOSCO(JROF,JLEV)=_TWO_*PCOSCO(JROF,JLEV)-PINDX(JROF)

!             computations on a vertical.

!     PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
!     PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

!   ENDDO
! ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!             computations on horizontal plans.   (TRAJECTORY)

      ZSINLA5(JROF,JLEV)=PSINLA5(JROF,JLEV)
      ZSINCO5(JROF,JLEV)=PSINCO5(JROF,JLEV)
      ZCOSCO5(JROF,JLEV)=PCOSCO5(JROF,JLEV)
      PSINLA5(JROF,JLEV)=_TWO_*PCOPHI5(JROF,JLEV)*PSINLA5(JROF,JLEV)&
       &-PGEMU (JROF)
      PSINCO5(JROF,JLEV)=_TWO_*PCOPHI5(JROF,JLEV)*PSINCO5(JROF,JLEV)
      PCOSCO5(JROF,JLEV)=_TWO_*PCOPHI5(JROF,JLEV)*PCOSCO5(JROF,JLEV)&
       &-PGSQM2(JROF)

!             computations on a vertical.

      PLEV5(JROF,JLEV)=_TWO_*PLEV5(JROF,JLEV)-PVETAF(JLEV)
      IF (PLEV5(JROF,JLEV) <= ZVETAON) THEN
        PLEV5(JROF,JLEV)=ZVETAON
      ELSEIF (PLEV5(JROF,JLEV) >= ZVETAOX) THEN
        PLEV5(JROF,JLEV)=ZVETAOX
      ENDIF

!             Computation of the angle <0,G> before calling LARCIN:

      ZCOPHI5(JROF,JLEV)=PCOPHI5(JROF,JLEV)
      PCOPHI5(JROF,JLEV)=  &
       & _TWO_*PCOPHI5(JROF,JLEV)*PCOPHI5(JROF,JLEV)-_ONE_

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

! Compute number of updates for LARCINAD:
! 3D-cubic interpolations, 32 each (4 basic ones to start with):
IINC=128
IF (LD2TLFF1) IINC=IINC+64
IF (LDADVO3) IINC=IINC+32
IF (KVLAG == 2) IINC=IINC+32
! 3D-linear interpolations, 8 each :
IF (KWLAG == 3) IINC=IINC+16
IF (KTLAG == 3) IINC=IINC+8
IF (KVLAG == 3) IINC=IINC+8
! 2D-cubic interpolations, 12 each (1 basic one to start with):
IINC=IINC+12

!  Warning: ZWRL0,ZUF0,ZVF0,ZWF0,ZWRL05,ZUF05,ZVF05,ZWF05,ZWRL05  are not
!              used in this call to LARCINAD.

CALL LARCINAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX &
           &,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KFPASS,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT &
           &,KVSEPC,KVSEPL,LDPLANE &
           &,LDSLPHY,LDADVO3,LD2TLFF1 &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
           &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
           &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
           &,IINC,KFLDSLB1,KSLB1,PSLBUF1 &
           &,PURL,PVRL,ZWRL0 &
           &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
           &,PO3L9,PSVL9,PCL9,PCL0 &
           &,PURL5,PVRL5,ZWRL05 &
           &,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95 &
           &,PO3L95,PCL95,PCL05 &
           &,PLON,PLAT &
           &,PO,PQ &
           &,ZUF0,ZVF0,ZWF0,PDP9,PDP0 &
           &,PU9,PV9,PT9,PQ9 &
           &,PO39,PSV9,PC9 &
           &,PZUZ9,PZVZ9 &
           &,PLON5,PLAT5 &
           &,PO5,PQ5 &
           &,ZUF05,ZVF05,ZWF05,PDP95,PDP05 &
           &,PU95,PV95,PT95,PQ95 &
           &,PO395,PC95 &
           &,PZUZ95,PZVZ95 &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
           &,PUP9,PVP9,PTP9,PQP9,PO3P9 &
           &,KLOCK,'LARCINAD')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF(LDPLANE) THEN    !!! AD not done !!!

! DO JLEV=1,KFLEV
!   DO JROF=KSTART,KPROF

!             computations on horizontal plans.

!     PSINCO(JROF,JLEV)=_TWO_*PSINCO(JROF,JLEV)-PINDY(JROF)
!     PCOSCO(JROF,JLEV)=_TWO_*PCOSCO(JROF,JLEV)-PINDX(JROF)

!             computations on a vertical.

!     PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
!     PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

!   ENDDO
! ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!             Computation of the angle <0,G> after calling LARCINAD:

      PCOPHI(JROF,JLEV)=4._JPRB*PCOPHI(JROF,JLEV)*ZCOPHI5(JROF,JLEV)

!             computations on a vertical.

! Use of <=, >= is necessary here because PLEV5 has already been
! bounded!
      IF (PLEV5(JROF,JLEV) <= ZVETAON) THEN
        PLEV(JROF,JLEV)=_ZERO_
      ELSEIF (PLEV5(JROF,JLEV) >= ZVETAOX) THEN
        PLEV(JROF,JLEV)=_ZERO_
      ENDIF
      PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)

!             computations on horizontal plans.

      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+&     
       &_TWO_*ZCOSCO5(JROF,JLEV)*PCOSCO(JROF,JLEV)
      PCOSCO(JROF,JLEV)=_TWO_*ZCOPHI5(JROF,JLEV)*PCOSCO(JROF,JLEV)
      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+&     
       &_TWO_*ZSINCO5(JROF,JLEV)*PSINCO(JROF,JLEV)
      PSINCO(JROF,JLEV)=_TWO_*ZCOPHI5(JROF,JLEV)*PSINCO(JROF,JLEV)
      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+&     
       &_TWO_*ZSINLA5(JROF,JLEV)*PSINLA(JROF,JLEV)
      PSINLA(JROF,JLEV)=_TWO_*ZCOPHI5(JROF,JLEV)*PSINLA(JROF,JLEV)

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINORAD



