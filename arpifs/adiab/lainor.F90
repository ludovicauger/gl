SUBROUTINE LAINOR(CDCONF,LDFULLIMP &
          &,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KCUD,KHVI,LDHVSV,LDHVO3,KVSEPC,KVSEPL,LDFINDVSEP,LDADJO &
          &,KFPASS,KBUF,KSTABUF &
          &,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG,LDDAORG,LDVENIN &
          &,LDPLANE,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
          &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD &
          &,LDSLPHY,LDADVO3,LDADVL,LDADVI,LDADVA,LD2TLFF1 &
          &,PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PDATL9,PTL0,PQL9 &
          &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PDACL9,PX,PX0 &
          &,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9 &
          &,PUZ9,PVZ9,PTZ9,PQZ9 &
          &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9,PDUR &
          &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
          &,PINDX,PINDY &
          &,PVETAF,PVETAH,PVETAON,PVETAOX &
          &,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,KDLX &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KPTX &
          &,PLON,PLAT &
          &,PO,PQ &
          &,PDP9,PDP0,PU9,PV9,PT9,PDAT9,PQ9 &
          &,PO39,PL9,PI9,PA9,PSV9,PC9,PDAC9,PSVD9,PSPD9,PY9 &
          &,PZUZ9,PZVZ9,PZTZ9,PZQZ9 &
          &,PZO3Z9,PZLZ9,PZIZ9,PZAZ9,PZSVZ9 &
          &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW)


#ifdef DOC
!**** *LAINOR - semi-LAgrangian scheme:(Interpolation)
!               INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINOR(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF    - configuration of work
!          LDFULLIMP - predictor/corrector activated
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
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
!          KCUD    - switch for CUD interpolation at origin points,1->ON.
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          LDHVSV  - T/F: Hermite cubic/4 points cubic vertical interpolations
!                    for passive scalars.
!          LDHVO3  - T/F: Hermite cubic/4 points cubic vertical interpolations
!                    for thermodynamical ozone.
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          LDADJO  - T: called from LAPINEAD: only U and V to be interpolated.
!                    F: called from LAPINE, normal set of interpolations.
!          KFPASS  - number of passive scalars.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          KQLAG   - switch for discretization of moisture equation.
!          KSVDLAG - switch for discretization of vertical divergence equation.
!          KSPDLAG - switch for discretization of pressure departure equation.
!          LDDAORG - .T.: doubly spatially averaged orography;
!                    .F.: no double sp.averaging of orography.
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQM[X] - use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Press,q,passive var, NH var).
!          LDQMH[X]- use quasi-monotone interpolation in the horizontal
!                    for field X (Wind,Temp,Press,q,passive var, NH var).
!          LDSLPHY - split physics in semi lagrangian mode
!          LDADVO3 - Advect thermodynamical ozone.
!          LDADVL  - Advect cloud liquid water.
!          LDADVI  - Advect cloud ice.
!          LDADVA  - Advect cloud fraction.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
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
!          PDATL9  - Corrective quantity to interpolate at the origin point 
!                    in the T-eqn. with doubly sp.averaged orography.
!          PTL0    - Second quantity to interpolate at the origin point
!                    in the temperature equation (if NTLAG=3).
!          PQL9    - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L9   - Quantity to interpolate at the origin point for
!                    grid-point prognostic ozone.
!          PLL9    - Quantity to interpolate at the origin point for
!                    cloud liquid water.
!          PIL9    - Quantity to interpolate at the origin point for
!                    cloud ice.
!          PAL9    - Quantity to interpolate at the origin point for
!                    cloud fraction.
!          PSVL9   - Quantity to interpolate at the origin point in the
!                    passive scalars equations.
!          PCL9    - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PDACL9  - Corrective 3D quantity to interpolate at the origin point
!                    in the continuity eqn. with doubly sp.averaged orography.
!          PX      - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PX0     - 2D quantity to interpolate linearly
!                    at the origin point in the continuity equation
!                    in the case NVLAG=3.
!          PSVDL9  - 3D quantity to interpolate at the origin point
!                    in the vertical divergence equation.
!          PSVDL0  - Second quantity to interpolate at the origin point
!                    in the vertical divergence equation (if NSVDLAG=3).
!          PSPDL9  - 3D quantity to interpolate at the origin point
!                    in the pressure departure equation.
!          PSPDL0  - Second quantity to interpolate at the origin point
!                    in the pressure departure equation (if NSPDLAG=3).
!          PYL9    - 3D quantity to interpolate at the origin point
!                    in the Y-term.
!          PUZ9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PVZ9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PTZ9    - Quantity to interpolate at the origin point in the
!                    temperature equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PQZ9    - Quantity to interpolate at the origin point in the
!                    specific humidity equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PO3Z9   - Quantity to interpolate at the origin point for
!                    grid-point prognostic ozone: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PLZ9    - Quantity to interpolate at the origin point for
!                    cloud liquid water: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PIZ9    - Quantity to interpolate at the origin point for
!                    cloud ice: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PAZ9    - Quantity to interpolate at the origin point for
!                    cloud fraction: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PSVZ9   - Quantity to interpolate at the origin point in the
!                    passive scalars equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PDUR    - Zonal derivatives of all fields
!                    for CUD interpolation at the origin point.
!          PULP9   - additional quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PVLP9   - additional quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PTLP9   - additional quantity in T eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PQLP9   - additional quantity in q eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PO3LP9  - additional quantity in ozone eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PLLP9   - additional quantity in ql eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PILP9   - additional quantity in qi eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PALP9   - additional quantity in qa eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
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
!          PCUDWM  - weights for CUD-5 meridian derivatives.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sinus of the grid-point geographical latitude.
!          PGSQM2  - cosinus of the grid-point geographical latitude.
!          PGECLO  - cosinus of the grid-point geographical longitude.
!          PGESLO  - sinus of the grid-point geographical longitude.
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.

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
!          KPTX    - index for locating in array PDUR.

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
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
!          PDAT9   - Interpolated corrective quantity at the origin point 
!                    for the T-equation with doubly sp.averaged orography.
!          PQ9     - Interpolated quantity at the origin point for the
!                    humidity equation.
!          PO39    - Interpolated quantity at the origin point for
!                    grid-point prognostic ozone.
!          PL9     - Interpolated quantity at the origin point for
!                    cloud liquid water.
!          PI9     - Interpolated quantity at the origin point for
!                    cloud ice.
!          PA9     - Interpolated quantity at the origin point for
!                    cloud fraction.
!          PSV9    - Interpolated quantity at the origin point for the
!                    passive scalar equations.
!          PC9     - Interpolated 3D quantity at the origin point
!                    for the continuity equation.
!          PDAC9   - Interpolated corrective 3D quantity at the origin point
!                    for the continuity eqn. with doubly sp.averaged orography.
!          PSVD9   - Interpolated 3D quantity at the origin point
!                    for the vertical divergence equation.
!          PSPD9   - Interpolated 3D quantity at the origin point
!                    for the pressure departure equation.
!          PY9     - Interpolated 3D quantity at the origin point
!                    for the Y-term.
!          PZUZ9   - Interpolated quantity at the origin point for the
!                    U-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]
!          PZTZ9   - Interpolated quantity at the origin point for the
!                    temperature equation,
!                    containing the vertical derivative.
!          PZQZ9   - Interpolated quantity at the origin point for the
!                    humidity equation,
!                    containing the vertical derivative.
!          PZO3Z9  - Interpolated quantity at the origin point for
!                    grid-point prognostic ozone,
!                    containing the vertical derivative.
!          PZLZ9   - Interpolated quantity at the origin point for
!                    cloud liquid water,
!                    containing the vertical derivative.
!          PZIZ9   - Interpolated quantity at the origin point for
!                    cloud ice,
!                    containing the vertical derivative.
!          PZAZ9   - Interpolated quantity at the origin point for
!                    cloud fraction,
!                    containing the vertical derivative.
!          PZSVZ9  - Interpolated quantity at the origin point for
!                    passive scalars,
!                    containing the vertical derivative.
!          PUP9    - Interpolated quantity at the origin point in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVP9    - Interpolated quantity at the origin point in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTP9    - Interpolated quantity at the origin point in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PQP9    - Interpolated quantity at the origin point in q eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PO3P9   - Interpolated quantity at the origin point in ozone eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PLP9    - Interpolated quantity at the origin point in ql eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PIP9    - Interpolated quantity at the origin point in qi eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PAP9    - Interpolated quantity at the origin point in qa eqn
!                    for split physics (if LDSLPHY=.T. only).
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
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINB.
!        Is called by LAPINEB (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGRORI written by Maurice IMBARD,
!        Pascal DUHAUT and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP): 21/11/1991.
!        K. YESSAD: February 1992 (optimisation, consistency with IO scheme).
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 93-02-15 by K. YESSAD: replacing switch IWIS by IWISA and
!                                      IXLAG.
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        K. YESSAD (JAN 1995):
!             - Introduction of array PCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Remove of useless quantity KBFLDOP.
!        R. BUBNOVA (18 JAN 1995):
!             - plane geometry after developments of M. Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Add new dummy arguments KANTW, KANTT, KANTV, KANT0, KPTX to
!               enable use of LAINOR also for anterior point.
!             - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF* : Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        R. BUBNOVA and M. JANOUSEK (2 JUN 1996):
!             - non-hydrostatic dynamics.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Less severe vertical bounding for O/A.
!        Modified 98-01-19 by C. Temperton:
!               2D (SWE) options removed and transferred to LAINOR2
!        Modified 98-09-01 by N. Wedi:
!                 split physics in semi-lagrangian mode
!        K. YESSAD 98-05-06: new quantities PURL and PVRL if LD2TLFF1=.T..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!        Modified 98-05-27 by E. Holm:
!             - Order of ozoner changed in call and call to LARCIN.
!        Modified 99-11-16 by C. Temperton: added logical switch LADADJO.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 90-09-21 by D. Salmond : On demand Semi-Lagrangian comms
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified 00-11-16 by C. Temperton: added KVSEP, LDFINDVSEP.
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     INPUT:
CHARACTER*1 CDCONF
LOGICAL,INTENT(IN)   ::  LDFULLIMP
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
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
INTEGER_M,INTENT(IN) ::  KCUD
INTEGER_M,INTENT(IN) ::  KHVI
LOGICAL,INTENT(IN) ::  LDHVSV
LOGICAL,INTENT(IN) ::  LDHVO3
INTEGER_M,INTENT(INOUT) ::  KVSEPC
INTEGER_M,INTENT(INOUT) ::  KVSEPL
LOGICAL,INTENT(IN) ::  LDFINDVSEP
LOGICAL,INTENT(IN) ::  LDADJO
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
INTEGER_M,INTENT(IN) ::  KQLAG
INTEGER_M,INTENT(IN) ::  KSVDLAG
INTEGER_M,INTENT(IN) ::  KSPDLAG
LOGICAL,INTENT(IN) ::  LDDAORG
LOGICAL,INTENT(IN) ::  LDVENIN
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDNHDYN
LOGICAL,INTENT(IN) ::  LDQMW
LOGICAL,INTENT(IN) ::  LDQMHW
LOGICAL,INTENT(IN) ::  LDQMT
LOGICAL,INTENT(IN) ::  LDQMHT
LOGICAL,INTENT(IN) ::  LDQMP
LOGICAL,INTENT(IN) ::  LDQMHP
LOGICAL,INTENT(IN) ::  LDQMQ
LOGICAL,INTENT(IN) ::  LDQMHQ
LOGICAL,INTENT(IN) ::  LDQMV
LOGICAL,INTENT(IN) ::  LDQMHV
LOGICAL,INTENT(IN) ::  LDQMVD
LOGICAL,INTENT(IN) ::  LDQMHVD
LOGICAL,INTENT(IN) ::  LDQMPD
LOGICAL,INTENT(IN) ::  LDQMHPD
LOGICAL,INTENT(IN) ::  LDSLPHY
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LDADVL
LOGICAL,INTENT(IN) ::  LDADVI
LOGICAL,INTENT(IN) ::  LDADVA
LOGICAL,INTENT(IN) ::  LD2TLFF1
REAL_B,INTENT(IN) ::  PURL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDATL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PIL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PAL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDACL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PYL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3Z9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PIZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PAZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVZ9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDUR (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PULP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLLP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PILP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PALP9(KASLB1,KFLDN:KFLDX,KBUF)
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
REAL_B,INTENT(IN) ::  PCUDWM(-3:6,2)
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)
INTEGER_M,INTENT(IN) ::  KDLX(KFLEV)
REAL_B,INTENT(IN) :: PDLO (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(IN) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(IN) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(IN) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(IN) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PVINTW(KPROMA,KFLEV,2:4)


!     INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV  (KPROMA,KFLEV)
INTEGER_M,INTENT(INOUT) ::  KPTX

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP9(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PU9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PV9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PT9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDAT9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO39(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PL9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PI9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PA9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSV9(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(OUT) ::  PC9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDAC9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSVD9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSPD9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PY9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZUZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZVZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZTZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZQZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZO3Z9(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZLZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZIZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZAZ9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZSVZ9(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(OUT) ::  PUP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3P9(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PIP9 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PAP9 (KPROMA,KFLEV)

!     LOCAL:
INTEGER_M :: IWISA(3)
INTEGER_M :: IXLAG(6)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IROT, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZUF0, ZVETAON, ZVETAOX, ZVF0, ZWF0, ZWRL0


!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (LDADJO) THEN
  IWISA(1)=4
ELSE
  IWISA(1)=3
ENDIF

IF (LDVENIN) THEN
  IWISA(3)=1
ELSE
  IWISA(3)=0
ENDIF

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(3)=KQLAG
IXLAG(4)=KWLAG
IXLAG(5)=KSVDLAG
IXLAG(6)=KSPDLAG

IWISA(2)=3

ZVETAON=(_ONE_-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
ZVETAOX=(_ONE_-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)


!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

!  Warning: ZWRL0,ZUF0,ZVF0,ZWF0 are not
!              used in this call to LARCIN.

CALL LARCINB(CDCONF,LDFULLIMP &
           &,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX &
           &,KDLUN,KDLUX,KDGUN,KDGUX &
           &,KCUD,KHVI,LDHVSV,LDHVO3 &
           &,KFPASS,KBUF,KSTABUF,KVSEPC,KVSEPL,LDFINDVSEP &
           &,IWISA,IXLAG,IROT,LDDAORG &
           &,LDPLANE,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
           &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD &
           &,LDQMHPD,LDSLPHY,LDADVO3,LDADVL,LDADVI,LDADVA,LD2TLFF1 &
           &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
           &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
           &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
           &,PURL,PVRL,ZWRL0,PX,PX0 &
           &,PUL9,PVL9,PUL0,PVL0,PTL9,PDATL9,PTL0,PQL9 &
           &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PDACL9 &
           &,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9 &
           &,PUZ9,PVZ9,PTZ9,PQZ9 &
           &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9,PDUR &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
           &,KPTX &
           &,PLON,PLAT &
           &,PO,PQ &
           &,ZUF0,ZVF0,ZWF0,PDP9,PDP0 &
           &,PU9,PV9,PT9,PDAT9,PQ9 &
           &,PO39,PL9,PI9,PA9,PSV9,PC9,PDAC9,PSVD9,PSPD9,PY9 &
           &,PZUZ9,PZVZ9,PZTZ9,PZQZ9 &
           &,PZO3Z9,PZLZ9,PZIZ9,PZAZ9,PZSVZ9 &
           &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINOR
