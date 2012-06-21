SUBROUTINE LARMES(CDCONF,LDFULLIMP &
 &,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN &
 &,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
 &,KCUD,KHVI,LDHVSV,LDHVO3,KVSEPC,KVSEPL,LDFINDVSEP &
 &,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP &
 &,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG &
 &,KITER,PVMAX1,PVMAX2,LDVENIN,LDPLANE,LDDAORG,LDSETTLS,LDCUTRA &
 &,LDELTRA &
 &,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
 &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD &
 &,LDADVO3,LDADVL,LDADVI,LDADVA &
 &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
 &,PUL0,PVL0,PTL0,PQL0,PSVL0,PCL0,PX,PSVDL0,PSPDL0 &
 &,PUZ0,PVZ0,PTZ0,PQZ0,PO3Z0,PLZ0,PIZ0,PAZ0 &
 &,PDUR &
 &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
 &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
 &,PDTSA,PDTS62,PDTS22,PDT &
 &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PNORDL,PNORDM,PLON,PLAT &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
 &,PR,PS,PDP0,PU0,PV0,PT0,PQ0,PSV0 &
 &,PC0,PSVD0,PSPD0,PUF,PVF,PWF &
 &,PZUZ0,PZVZ0,PZTZ0,PZQZ0,PZO3Z0 &
 &,PZLZ0,PZIZ0,PZAZ0,PB1)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *LARMES - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!**   Interface.
!     ----------
!        *CALL* *LARMES(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF    - configuration of work
!          LDFULLIMP - predictor/corrector activated
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          KCUD    - switch for CUD interpolation at departure points,1->ON.
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          LDHVSV  - T/F: Hermite cubic/4 points cubic vertical interpolations
!                    for passive scalars.
!          LDHVO3  - T/F: Hermite cubic/4 points cubic vertical interpolations
!                    for thermodynamical ozone.
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          KFPASS  - number of passive scalars.
!          KULOUT  - output logical unit.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - Switch for discretization of continuity equation.
!          KWLAG   - Switch for discretization of momentum equation.
!          KTLAG   - Switch for discretization of temperature equation.
!          KQLAG   - Switch for discretization of moisture equation.
!          KSVDLAG - Switch for discretization of vertical divergence equation.
!          KSPDLAG - Switch for discretization of pressure departure equation.
!          KITER   - Number of iterations for computing the medium point.
!          PVMAX1  - For a wind above this value, print of a warning.
!          PVMAX2  - For a wind above this value, CALL ABOR1.
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDDAORG - .T./.F.: Doubly spatially averaged orography/no double
!                    spatial averaging of orography.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDCUTRA - .T./.F.: Cobic/Trilinear interpolation for wind used in
!                    the algorithm of trajectory research.
!                    (currently only LDCUTRA=.F. is coded in the 3D model).
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQM[X] - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Pressure,q,passive var., NH var.).
!          LDQMH[X]- Use quasi-monotone interpolation in the horizontal
!                    for field X (Wind,Temp,Pressure,q,passive var., NH var.).
!          LDADVO3 - Advect thermodynamical ozone.
!          LDADVL  - Advect cloud liquid water.
!          LDADVI  - Advect cloud ice.
!          LDADVA  - Advect cloud fraction.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - W-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PWRL    - W-component of the wind.
!          PUL0    - Quantity to interpolate at the medium point in the
!                    U-component of the wind equation.
!          PVL0    - Quantity to interpolate at the medium point in the
!                    V-component of the wind equation.
!          PTL0    - Quantity to interpolate at the medium point in the
!                    temperature equation.
!          PQL0    - Quantity to interpolate at the medium point in the
!                    humidity equation.
!          PSVL0   - Quantity to interpolate at the medium point in the
!                    passive scalars equations.
!          PCL0    - 3D quantity to interpolate at the medium point in the
!                    continuity equation.
!          PX      - 2D quantity to interpolate at the medium point
!                    in the continuity equation.
!          PSVDL0  - 3D quantity to interpolate at the medium point in the
!                    vertical divergence equation.
!          PSPDL0  - 3D quantity to interpolate at the medium point in the
!                    pressure departure equation.
!          PUZ0    - Quantity to interpolate at the medium point in the
!                    U-wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PVZ0    - Quantity to interpolate at the medium point in the
!                    V-wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PTZ0    - Quantity to interpolate at the medium point in the
!                    temperature equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PQZ0    - Quantity to interpolate at the medium point in the
!                    moisture equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PO3Z0   - Quantity to interpolate at the medium point for
!                    grid-point prognostic ozone: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PLZ0    - Quantity to interpolate at the medium point for
!                    cloud liquid water: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PIZ0    - Quantity to interpolate at the medium point for
!                    cloud ice: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PAZ0    - Quantity to interpolate at the medium point for
!                    cloud fraction: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation (not used here).
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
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
!          PDTSA   - (0.5 PDT /a)
!          PDTS62  - (0.5 PDT /a)*(0.5 PDT /a)/6 
!          PDTS22  - (0.5 PDT /a)*(0.5 PDT /a)/2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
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
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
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
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          PDP0    - Interpolated 2D quantity at the medium point
!                    in the continuity equation.
!          PU0     - Interpolated quantity at the medium point for the
!                    U-component of the wind equation.
!          PV0     - Interpolated quantity at the medium point for the
!                    V-component of the wind equation.
!          PT0     - Interpolated quantity at the medium point for the
!                    temperature equation.
!          PQ0     - Interpolated quantity at the medium point for the
!                    humidity equation.
!          PSV0    - Interpolated quantity at the medium point for the
!                    passive scalars equations.
!          PC0     - Interpolated 3D quantity at the medium point for the
!                    continuity equation.
!          PSVD0   - Interpolated 3D quantity at the medium point for the
!                    vertical divergence equation.
!          PSPD0   - Interpolated 3D quantity at the medium point for the
!                    pressure departure equation.
!          PUF     - U-wind at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF     - V-wind velocity at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PWF     - Vertical velocity at the medium point necessary to
!                    find the positions of the medium and origin points.
!          PZUZ0   - Interpolated quantity at the medium point for the
!                    U-wind equation,
!                    containing the vertical derivative.
!          PZVZ0   - Interpolated quantity at the medium point for the
!                    V-wind equation,
!                    containing the vertical derivative.
!          PZTZ0   - Interpolated quantity at the medium point for the
!                    temperature equation,
!                    containing the vertical derivative.
!          PZQZ0   - Interpolated quantity at the medium point for the
!                    moisture equation,
!                    containing the vertical derivative.
!          PZO3Z0  - Interpolated quantity at the medium point for
!                    grid-point prognostic ozone,
!                    containing the vertical derivative.
!          PZLZ0   - Interpolated quantity at the medium point for the
!                    cloud liquid water,
!                    containing the vertical derivative.
!          PZIZ0   - Interpolated quantity at the medium point for the
!                    cloud ice,
!                    containing the vertical derivative.
!          PZAZ0   - Interpolated quantity at the medium point for the
!                    cloud fraction,
!                    containing the vertical derivative.
!          PB1     - Semi-Lagrangian Buffer


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCIN.
!        Is called by LAPINE (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD after LAGRMIL and a part of CPLGDY2 written by
!        Maurice IMBARD     METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP): 21/11/1991.
!        K. YESSAD: February 1992 (optimisation, consistency with IO scheme).
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        M. HORTAL and K. YESSAD: March 1993 (in the research of the
!           trajectory, origin points are put on a layer at each iteration
!           in case of non interpolating vertical scheme).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        K. YESSAD: NOVEMBER 1993. Optimisation of loop 215.
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!                                      + optimisation of loop 215.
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
!             - Simplification of treatment of NVLAG=2 formulation of
!               2D shallow-water continuity equation.
!             - Remove of useless quantity KBFLDOP.
!        R. Bubnova (25 JAN 1995):
!             - plane geometry after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995): 
!             - update number of dummy arguments in CALL LARCIN for
!               accurate version and second-order decentering in the
!               two-time level semi-lagrangian scheme.
!             - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF*:  Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        M. Janousek and R. Bubnova (3 JUN 1996):
!             - non-hydrostatic dynamics.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified by K. YESSAD (AUGUST 1996):
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-01-19 by C. Temperton:
!                 2D (SWE) options removed and transferred to LARMES2
!        Modified 98-03-04 by C. Temperton: remove redundant ILOC function
!        Modified 98-09-01 by N. Wedi:add new dummy variables to larcin
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call and
!               in call to LARCIN.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-09-21 by D. SALMOND : On demand Semi-Lagrangian comms
!        Modified 00-02-11 by C. Temperton: added KVSEP, LDFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified 99-11-16 by K. YESSAD:
!             - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!               'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified April 2000 by Malgorzata Szczech:
!             - bug corrections for thermodynamical ozon.
!             - add option "lhvo3" for thermodynamical ozon.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! INPUT:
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
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
INTEGER_M,INTENT(IN) ::  KQLAG
INTEGER_M,INTENT(IN) ::  KSVDLAG
INTEGER_M,INTENT(IN) ::  KSPDLAG
INTEGER_M,INTENT(IN) ::  KITER
REAL_B,INTENT(IN) ::  PVMAX1
REAL_B,INTENT(IN) ::  PVMAX2
LOGICAL,INTENT(IN) ::  LDVENIN
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDDAORG
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDCUTRA
LOGICAL,INTENT(IN) ::  LDELTRA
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
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LDADVL
LOGICAL,INTENT(IN) ::  LDADVI
LOGICAL,INTENT(IN) ::  LDADVA
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWRL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3Z0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PIZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PAZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDUR (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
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
REAL_B,INTENT(IN) ::  PDTSA
REAL_B,INTENT(IN) ::  PDTS62
REAL_B,INTENT(IN) ::  PDTS22
REAL_B,INTENT(IN) ::  PDT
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
REAL_B,INTENT(IN) ::  PNORDL(KPROMA)
REAL_B,INTENT(IN) ::  PNORDM(KPROMA)

! OUTPUT:
! (apparent "INOUT" but actually "output" for PR and PS).
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLEV  (KPROMA,KFLEV)
INTEGER_M,INTENT(OUT) ::  KDLX(KFLEV)
REAL_B,INTENT(INOUT) ::  PR (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PS (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PU0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PV0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PT0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSV0(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(OUT) ::  PC0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSVD0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSPD0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PWF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZUZ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZVZ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZTZ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZQZ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZO3Z0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZLZ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZIZ0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PZAZ0 (KPROMA,KFLEV)
REAL_B             ::  PB1   (KASLB1)

! LOCAL INTEGER:
INTEGER_M :: ILEV
INTEGER_M :: ILEVEXP
INTEGER_M :: ILEVM1
INTEGER_M :: ILEVP1
INTEGER_M :: IPTX
INTEGER_M :: IROFEXP
INTEGER_M :: IROT
INTEGER_M :: ISTESB
INTEGER_M :: ISTEST
INTEGER_M :: IWISA(4)
INTEGER_M :: IWIS0
INTEGER_M :: IXLAG(6)
INTEGER_M :: JITER
INTEGER_M :: JLEV
INTEGER_M :: JROF

! LOCAL LOGICAL:
LOGICAL :: LL2TLFFM

! LOCAL REAL:
REAL_B :: ZA0, ZAL0, ZALP9, ZAP9, ZAZ0
REAL_B :: ZC0, ZCL0
REAL_B :: ZDP, ZDP0, ZDTS22, ZDTS62, ZDTSA, ZDUM(KPROMA,KFLEV)
REAL_B :: ZEW, ZEWX
REAL_B :: ZFAC
REAL_B :: ZI0, ZIL0, ZILP9, ZINT, ZIP9, ZIZ0
REAL_B :: ZL0, ZLEVB, ZLEVO, ZLEVT, ZLL0, ZLLP9, ZLP9, ZLZ0
REAL_B :: ZMILI, ZMILS
REAL_B :: ZNOR, ZNOR2, ZNORX
REAL_B :: ZO30, ZO3L0, ZO3LP9, ZO3P9, ZO3Z0
REAL_B :: ZPU, ZPV
REAL_B :: ZQ0, ZQL0, ZQLP9, ZQP9, ZQZ0
REAL_B :: ZRAP, ZRAPI, ZRAPS
REAL_B :: ZSPD0, ZSPDL0, ZSPHSV, ZSV0, ZSVD0, ZSVDL0, ZSVL0, ZSVZ0
REAL_B :: ZT0, ZTL0, ZTLP9, ZTP9, ZTZ0
REAL_B :: ZU0, ZUF0, ZUL0, ZULP9, ZUP9, ZURL0, ZUSDLI, ZUSDLS, ZUZ0
REAL_B :: ZV0, ZVF0, ZVL0, ZVLP9, ZVMAX1, ZVMAX2, ZVP9, ZVRL0, ZVZ0
REAL_B :: ZWF0, ZWRL0
REAL_B :: ZX, ZX0
REAL_B :: ZY0, ZYL0
REAL_B :: ZZAZ0, ZZIZ0, ZZLZ0, ZZO3Z0, ZZQZ0, ZZSVZ0, ZZTZ0, ZZUZ0, ZZVZ0

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

ZNOR=_ZERO_
ZEW=_ZERO_
ZVMAX1=PVMAX1*PVMAX1
ZVMAX2=PVMAX2*PVMAX2

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
    ZEW =MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
  ENDDO
ENDDO

IF (ZNOR > ZVMAX1) THEN
  WRITE(KULOUT,*) ' MAX V WIND=',SQRT(ZNOR)
ENDIF
IF (LMESSP.AND.ZEW > ZVMAX1) THEN
  WRITE(KULOUT,*) ' MAX U WIND=',SQRT(ZEW)
ENDIF
IF (ZNOR > ZVMAX2) THEN
  ZNOR=_ZERO_
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZNORX=PVRL(JROF,JLEV)*PVRL(JROF,JLEV)
      ZNOR=MAX(ZNORX,ZNOR)
      IF(ZNOR == ZNORX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  WRITE(KULOUT,*) ' V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
  CALL ABOR1(' !!!V WIND TOO STRONG, EXPLOSION!!!')
ENDIF
IF (LMESSP.AND.ZEW > ZVMAX2) THEN
  ZEW=_ZERO_
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZEWX=PURL(JROF,JLEV)*PURL(JROF,JLEV)
      ZEW=MAX(ZEWX,ZEW)
      IF(ZEW == ZEWX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  WRITE(KULOUT,*) ' U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
  CALL ABOR1(' !!!U WIND TOO STRONG, EXPLOSION!!!')
ENDIF

IF (LDVENIN) THEN
  IWISA(3)=1
ELSE
  IWISA(3)=0
ENDIF

IF (LDCUTRA) THEN
  IWISA(4)=1
ELSE
  IWISA(4)=0
ENDIF

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(3)=KQLAG
IXLAG(4)=KWLAG
IXLAG(5)=KSVDLAG
IXLAG(6)=KSPDLAG

IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
  ZDTS22=PDTS22*4
  ZDTSA=PDTSA*2
  ZDTS62=PDTS62*4
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

LL2TLFFM=.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

! Computation of the norm of the real wind vector.
! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
! then computation of the coordinates of the medium point "M".
! If (LDSETTLS=T or LDELTRA=T)
! and JITER < KITER the origin point "O" is computed
! instead of the medium point "M", and "M" is computed only at
! the last iteration (JITER = KITER).

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZFAC=REAL(KRLEVX,JPRB)/(PVETAF(KFLEV+1)-PVETAF(0))
  ISTEST=0
  ISTESB=0

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * computations on horizontal plans.

        PUF(JROF,JLEV)=PURL(JROF,JLEV)
        PVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZNOR2=( PURL(JROF,JLEV)*PURL(JROF,JLEV)&
         &+PVRL(JROF,JLEV)*PVRL(JROF,JLEV) )
        PCOPHI(JROF,JLEV)=_ONE_-ZDTS22*ZNOR2
        ZSPHSV=ZDTSA*(_ONE_-ZDTS62*ZNOR2)
        ZINT=( PURL(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL(JROF,JLEV)*PNORDM(JROF))*ZSPHSV
        PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV)=-( PURL(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV

!       * computations on a vertical.

        PWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ZLEVO=PVETAF(JLEV)-PDT*PWRL(JROF,JLEV)
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-_HALF_)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-_HALF_)))
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=_HALF_*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * ZPU,ZPV are the coordinates of VM in the local repere
!         related to G.

        IF(LDSETTLS) THEN
          ZPU= _HALF_*(PR(JROF,JLEV)*PUF(JROF,JLEV)&
           &+PS(JROF,JLEV)*PVF(JROF,JLEV)&
           &+PURL(JROF,JLEV)*PNORDM(JROF)&
           &-PVRL(JROF,JLEV)*PNORDL(JROF))
          ZPV=_HALF_*(-PS(JROF,JLEV)*PUF(JROF,JLEV)&
           &+PR(JROF,JLEV)*PVF(JROF,JLEV)&
           &+PURL(JROF,JLEV)*PNORDL(JROF)&
           &+PVRL(JROF,JLEV)*PNORDM(JROF))
          PWF(JROF,JLEV)=_HALF_*(PWF(JROF,JLEV)+PWRL(JROF,JLEV))
        ELSE
          ZPU= PR(JROF,JLEV)*PUF(JROF,JLEV)+PS(JROF,JLEV)*PVF(JROF,JLEV)
          ZPV=-PS(JROF,JLEV)*PUF(JROF,JLEV)+PR(JROF,JLEV)*PVF(JROF,JLEV)
        ENDIF
        ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
        IF(JITER == KITER) THEN
          PCOPHI(JROF,JLEV) =_ONE_-PDTS22*ZNOR2
          ZSPHSV            =PDTSA*(_ONE_-PDTS62*ZNOR2)
!         * save (zpu,zpv) in (puf,pvf) with a rotation.
          PUF(JROF,JLEV)= ZPU*PNORDM(JROF)+ZPV*PNORDL(JROF)
          PVF(JROF,JLEV)=-ZPU*PNORDL(JROF)+ZPV*PNORDM(JROF)
        ELSE
          PCOPHI(JROF,JLEV) =_ONE_-ZDTS22*ZNOR2
          ZSPHSV            =ZDTSA*(_ONE_-ZDTS62*ZNOR2)
        ENDIF
        ZINT              =ZPV*ZSPHSV
        PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV) =-ZPU*ZSPHSV

!       * computations on a vertical.

        ZLEVO=PVETAF(JLEV)-PDT*PWF(JROF,JLEV)
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-_HALF_)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-_HALF_)))
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=_HALF_*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  IF(ISTEST /= 0) THEN
    WRITE(KULOUT,'(A,I6,A)') ' SMILAG TRAJECTORY OUT OF ATM ',&
     &ISTEST,' TIMES.'
  ENDIF
  IF(ISTESB /= 0) THEN
    WRITE(KULOUT,'(A,I6,A)') ' SMILAG TRAJECTORY UNDERGROUND ',&
     &ISTESB,' TIMES.'
  ENDIF

  IF (LDVENIN) THEN

    DO JLEV=1,KFLEV
      ZMILS=_HALF_*(PVETAF(JLEV-1)+PVETAF(JLEV))
      ZMILS=REAL(INT(ZFAC*ZMILS)+1,JPRB)/ZFAC
      ZMILI=_HALF_*(PVETAF(JLEV+1)+PVETAF(JLEV))
      ZMILI=REAL(INT(ZFAC*ZMILI),JPRB)/ZFAC
      ZUSDLS=_ONE_/(ZMILS-PVETAF(JLEV))
      ZUSDLI=_ONE_/(ZMILI-PVETAF(JLEV))
      KDLX(JLEV)=0
      DO JROF=KSTART,KPROF
        ZLEVO=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        ZRAPS=(ZLEVO-PVETAF(JLEV))*ZUSDLS
        ZRAPI=(ZLEVO-PVETAF(JLEV))*ZUSDLI
        ZRAP=MAX(ZRAPS,ZRAPI)
        KDLX(JLEV)=MAX(KDLX(JLEV),INT(ZRAP))
      ENDDO
      IF (KDLX(JLEV) /= 0) THEN
        DO JROF=KSTART,KPROF
          ZLEVO=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
          ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
          ILEV=KVAUTN(NINT(ZLEVO*ZFAC))
!         * Adjustement of ILEV by +/-1 if necessary:
          IF(ZLEVO < PVETAF(ILEV)) THEN
            ILEVM1=MAX(ILEV-1,1)
            IF(ABS(ZLEVO-PVETAF(ILEVM1)) < PVETAF(ILEV)-ZLEVO) ILEV=ILEVM1
          ELSE
            ILEVP1=MIN(ILEV+1,KFLEV)
            IF(ABS(PVETAF(ILEVP1)-ZLEVO) < ZLEVO-PVETAF(ILEV)) ILEV=ILEVP1
          ENDIF
          PLEV(JROF,JLEV)=_HALF_*(PVETAF(ILEV)+PVETAF(JLEV))
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PLEV(JROF,JLEV)=PVETAF(JLEV)
        ENDDO
      ENDIF
    ENDDO

  ENDIF


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!   If (LDSETTLS=T or LDELTRA=T)
!   and JITER < KITER the wind is interpolated at
!   the origin point "O" instead of at the medium point "M".
!   In the other cases the wind is interpolated at "M".

    IWIS0=0
    IWISA(1)=1
    IWISA(2)=3
    IROT=1

!   Warning: ZX,ZX0,ZUL0,ZVL0,ZTL0,ZDUM,ZQL0,
!            ZO3L0,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,
!            ZSVDL0,ZSPDL0,ZYL0,
!            ZUZ0,ZVZ0,ZTZ0,ZQZ0,
!            ZO3Z0,ZLZ0,ZIZ0,ZAZ0,ZSVZ0,PDUR,
!            ZULP9,ZVLP9,ZTLP9,ZQLP9,ZO3LP9,ZLLP9,ZILP9,ZALP9,
!            ZDP,ZDP0,
!            ZU0,ZV0,ZT0,ZQ0,
!            ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,ZSVD0,ZSPD0,ZY0,
!            ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0,
!            ZZO3Z0,ZZLZ0,ZZIZ0,ZZAZ0,ZZSVZ0,
!            ZUP9,ZVP9,ZTP9,ZQP9,ZO3P9,ZLP9,ZIP9,ZAP9
!            are not used in this call of LARCIN.


    CALL LARCIN(CDCONF,LDFULLIMP &
     &,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KCUD,KHVI,LDHVSV,LDHVO3,KFPASS,KBUF,KSTABUF,KBUFP &
     &,KVSEPC,KVSEPL,LDFINDVSEP &
     &,IWISA,IXLAG,IROT,LDDAORG,LDPLANE,LDNHDYN &
     &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
     &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD &
     &,LDQMPD,LDQMHPD,.FALSE.,LDADVO3,LDADVL,LDADVI,LDADVA,LL2TLFFM &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,PURL0,PVRL0,PWRL0,ZX,ZX0 &
     &,ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZDUM,ZTL0,ZQL0 &
     &,ZO3L0,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,ZDUM &
     &,ZSVDL0,ZSVDL0,ZSPDL0,ZSPDL0,ZYL0 &
     &,ZUZ0,ZVZ0,ZTZ0,ZQZ0 &
     &,ZO3Z0,ZLZ0,ZIZ0,ZAZ0,ZSVZ0,PDUR &
     &,ZULP9,ZVLP9,ZTLP9,ZQLP9,ZO3LP9,ZLLP9,ZILP9,ZALP9 &
     &,IPTX &
     &,PLON,PLAT &
     &,PR,PS &
     &,PUF,PVF,PWF,ZDP,ZDP0 &
     &,ZU0,ZV0,ZT0,ZDUM,ZQ0 &
     &,ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,ZDUM,ZSVD0,ZSPD0,ZY0 &
     &,ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0 &
     &,ZZO3Z0,ZZLZ0,ZZIZ0,ZZAZ0,ZZSVZ0 &
     &,ZUP9,ZVP9,ZTP9,ZQP9,ZO3P9,ZLP9,ZIP9,ZAP9,PB1)


  ELSE

    IF(KVLAG == 1.OR.KTLAG == 1.OR.KWLAG == 1.OR.&
     &((KSVDLAG == 1.OR.KSPDLAG == 1).AND.LDNHDYN).OR.&
     &(KQLAG == 1.AND.LDVENIN)) THEN
      IWIS0=0
      IWISA(1)=2
      IWISA(2)=3
      IF(KWLAG == 1) THEN
        IROT=1
      ELSE
        IROT=0
      ENDIF
    ELSE
      IWIS0=-999
    ENDIF

!   Warning: ZURL0,ZVRL0,ZWRL0,ZX0,ZUL0,ZVL0,ZDUM,ZTL0,
!            ZO3L0,ZLL0,ZIL0,ZAL0,PSVL0,
!            PO3Z0,PLZ0,PIZ0,PAZ0,ZSVZ0,PDUR,
!            ZULP9,ZVLP9,ZTLP9,ZQLP9,ZO3LP9,ZLLP9,ZILP9,ZALP9,
!            ZUF0,ZVF0,ZWF0,ZDP0,
!            ZO30,ZL0,ZI0,ZA0,PSV0,
!            PZO3Z0,PZLZ0,PZIZ0,PZAZ0,ZZSVZ0,
!            ZUP9,ZVP9,ZTP9,ZQP9,ZO3P9,ZLP9,ZIP9,ZAP9
!            are not used in this call of LARCIN.

    IF (IWIS0 /= -999) CALL LARCIN(CDCONF,LDFULLIMP &
     &,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
     &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KCUD,KHVI,LDHVSV,LDHVO3,KFPASS,KBUF,KSTABUF,KBUFP &
     &,KVSEPC,KVSEPL,LDFINDVSEP &
     &,IWISA,IXLAG,IROT,LDDAORG,LDPLANE,LDNHDYN &
     &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
     &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD &
     &,LDQMPD,LDQMHPD,.FALSE.,LDADVO3,LDADVL,LDADVI,LDADVA,LL2TLFFM &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,ZURL0,ZVRL0,ZWRL0,PX,ZX0 &
     &,PUL0,PVL0,ZUL0,ZVL0,PTL0,ZDUM,ZTL0,PQL0 &
     &,ZO3L0,ZLL0,ZIL0,ZAL0,PSVL0,PCL0,ZDUM &
     &,PSVDL0,ZSVDL0,PSPDL0,ZSPDL0,ZYL0 &
     &,PUZ0,PVZ0,PTZ0,PQZ0 &
     &,PO3Z0,PLZ0,PIZ0,PAZ0,ZSVZ0,PDUR &
     &,ZULP9,ZVLP9,ZTLP9,ZQLP9,ZO3LP9,ZLLP9,ZILP9,ZALP9 &
     &,IPTX &
     &,PLON,PLAT &
     &,PR,PS &
     &,ZUF0,ZVF0,ZWF0,PDP0,ZDP0 &
     &,PU0,PV0,PT0,ZDUM,PQ0 &
     &,ZO30,ZL0,ZI0,ZA0,PSV0,PC0,ZDUM,PSVD0,PSPD0,ZY0 &
     &,PZUZ0,PZVZ0,PZTZ0,PZQZ0 &
     &,PZO3Z0,PZLZ0,PZIZ0,PZAZ0,ZZSVZ0 &
     &,ZUP9,ZVP9,ZTP9,ZQP9,ZO3P9,ZLP9,ZIP9,ZAP9,PB1)

  ENDIF

ENDDO

RETURN
END SUBROUTINE LARMES
