      SUBROUTINE LARMES(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN
     &          ,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KCUD,KHVI,LDHVSV
     &          ,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG
     &          ,KITER,PVMAX1,PVMAX2,LDVENIN,LDPLANE,LDSETTLS,LDCUTRA
     &          ,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &          ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD
     &          ,LDADVL,LDADVI,LDADVA,LDGPO3
     &          ,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL
     &          ,PUL0,PVL0,PTL0,PQL0,PSVL0,PCL0,PX,PSVDL0,PSPDL0
     &          ,PUZ0,PVZ0,PTZ0,PQZ0,PLZ0,PIZ0,PAZ0,PO3Z0
     &          ,PDUR
     &          ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PDTSA,PDTS62,PDTS22,PDT
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PNORDL,PNORDM
     &          ,PLON,PLAT
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX
     &          ,PR,PS,PDP0,PU0,PV0,PT0,PQ0,PSV0
     &          ,PC0,PSVD0,PSPD0,PWF,PZUZ0,PZVZ0,PZTZ0,PZQZ0,PZLZ0
     &          ,PZIZ0,PZAZ0,PZO3Z0)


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
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDCUTRA - .T./.F.: Cobic/Trilinear interpolation for wind used in
!                    the algorithm of trajectory research.
!                    (currently only LDCUTRA=.F. is coded in the 3D model).
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQM[X] - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Pressure,q,passive var., NH var.).
!          LDQMH[X]- Use quasi-monotone interpolation in the horizontal
!                    for field X (Wind,Temp,Pressure,q,passive var., NH var.).
!          LDADVL  - Advect cloud liquid water.
!          LDADVI  - Advect cloud ice.
!          LDADVA  - Advect cloud fraction.
!          LDGPO3  - Grid-point prognostic ozone.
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
!          PO3Z0   - Quantity to interpolate at the medium point for
!                    grid-point prognostic ozone: part containing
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
!          PVRLEVX - FLOAT(KRLEVX).
!          KINDLAT - Help table for horizontal box search: gives the number
!                    of the latitude immediately north of the interpolation
!                    point.
!          PDLLAT  - Help table to find the normalised distance (linear weight)
!                    between the interpolation point and the latitude
!                    immediately north.
!          KRLATX  - Dimension of KINDLAT and PDLLAT.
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
!          PMUCEN  - sinus of the geographical latitude of the stratching pole.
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
!          PZLZ0   - Interpolated quantity at the medium point for the
!                    cloud liquid water,
!                    containing the vertical derivative.
!          PZIZ0   - Interpolated quantity at the medium point for the
!                    cloud ice,
!                    containing the vertical derivative.
!          PZAZ0   - Interpolated quantity at the medium point for the
!                    cloud fraction,
!                    containing the vertical derivative.
!          PZO3Z0  - Interpolated quantity at the medium point for
!                    grid-point prognostic ozone,
!                    containing the vertical derivative.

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
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KASLB1
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KFLEV
      INTEGER,INTENT(IN) ::  KGLN
      INTEGER,INTENT(IN) ::  KGLX
      INTEGER,INTENT(IN) ::  KFLDN
      INTEGER,INTENT(IN) ::  KFLDX
      INTEGER,INTENT(IN) ::  KDLUN
      INTEGER,INTENT(IN) ::  KDLUX
      INTEGER,INTENT(IN) ::  KDGUN
      INTEGER,INTENT(IN) ::  KDGUX
      INTEGER,INTENT(IN) ::  KCUD
      INTEGER,INTENT(IN) ::  KHVI
      LOGICAL,INTENT(IN) ::  LDHVSV
      INTEGER,INTENT(IN) ::  KFPASS
      INTEGER,INTENT(IN) ::  KULOUT
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KVLAG
      INTEGER,INTENT(IN) ::  KWLAG
      INTEGER,INTENT(IN) ::  KTLAG
      INTEGER,INTENT(IN) ::  KQLAG
      INTEGER,INTENT(IN) ::  KSVDLAG
      INTEGER,INTENT(IN) ::  KSPDLAG
      INTEGER,INTENT(IN) ::  KITER
      REAL,INTENT(IN) ::  PVMAX1
      REAL,INTENT(IN) ::  PVMAX2
      LOGICAL,INTENT(IN) ::  LDVENIN
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDSETTLS
      LOGICAL,INTENT(IN) ::  LDCUTRA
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
      LOGICAL,INTENT(IN) ::  LDADVL
      LOGICAL,INTENT(IN) ::  LDADVI
      LOGICAL,INTENT(IN) ::  LDADVA
      LOGICAL,INTENT(IN) ::  LDGPO3
      REAL,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PURL(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVRL(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PWRL(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PX   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVDL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSPDL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PLZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PIZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PAZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PO3Z0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PDUR (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVETAF(0:KFLEV+1)
      REAL,INTENT(IN) ::  PVETAH(0:KFLEV)
      INTEGER,INTENT(IN) ::  KVAUTF(0:KRLEVX)
      INTEGER,INTENT(IN) ::  KVAUTN(0:KRLEVX)
      REAL,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
      INTEGER,INTENT(IN) ::  KRLEVX
      REAL,INTENT(IN) ::  PVRLEVX
      INTEGER,INTENT(IN) ::  KINDLAT(KRLATX)
      REAL,INTENT(IN) ::  PDLLAT(KRLATX)
      INTEGER,INTENT(IN) ::  KRLATX
      INTEGER,INTENT(IN) ::  KSTTYP
      REAL,INTENT(IN) ::  PDSTRET
      REAL,INTENT(IN) ::  PC2M1
      REAL,INTENT(IN) ::  PC2P1
      REAL,INTENT(IN) ::  P4JP
      REAL,INTENT(IN) ::  PI
      REAL,INTENT(IN) ::  PDEPI
      REAL,INTENT(IN) ::  PIS2
      REAL,INTENT(IN) ::  PDTSA
      REAL,INTENT(IN) ::  PDTS62
      REAL,INTENT(IN) ::  PDTS22
      REAL,INTENT(IN) ::  PDT
      REAL,INTENT(IN) ::  PLOCEN
      REAL,INTENT(IN) ::  PMUCEN
      REAL,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
      REAL,INTENT(IN) ::  PLATI(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI0(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI1(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI2(KGLN:KGLX)
      REAL,INTENT(IN) ::  PCUDWM(-3:6,2)
      REAL,INTENT(IN) ::  PCOLON(KPROMA)
      REAL,INTENT(IN) ::  PSILON(KPROMA)
      REAL,INTENT(IN) ::  PGEMU (KPROMA)
      REAL,INTENT(IN) ::  PGSQM2(KPROMA)
      REAL,INTENT(IN) ::  PGECLO(KPROMA)
      REAL,INTENT(IN) ::  PGESLO(KPROMA)
      REAL,INTENT(IN) ::  PNORDL(KPROMA)
      REAL,INTENT(IN) ::  PNORDM(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PCOSCO(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSINCO(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSINLA(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PCOPHI(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PLEV  (KPROMA,KFLEV)
      INTEGER,INTENT(OUT) ::  KDLX(KFLEV)
      REAL,INTENT(OUT) ::  PR (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PS (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PDP0(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PU0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PV0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PT0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PQ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSV0(KPROMA,KFLEV,KFPASS)
      REAL,INTENT(OUT) ::  PC0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSVD0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSPD0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PWF(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZUZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZVZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZTZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZQZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZLZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZIZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZAZ0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZO3Z0(KPROMA,KFLEV)

!     LOCAL:
      REAL ZUF(KPROMA,KFLEV)
      REAL ZVF(KPROMA,KFLEV)
      INTEGER IWISA(4)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

      ZNOR=0.
      ZEW=0.
      ZVMAX1=PVMAX1*PVMAX1
      ZVMAX2=PVMAX2*PVMAX2

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
          ZEW =MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
        ENDDO
      ENDDO

      IF (ZNOR.GT.ZVMAX1) THEN
        WRITE(KULOUT,*) ' MAX V WIND=',SQRT(ZNOR)
      ENDIF
      IF (LMESSP.AND.ZEW.GT.ZVMAX1) THEN
        WRITE(KULOUT,*) ' MAX U WIND=',SQRT(ZEW)
      ENDIF
      IF (ZNOR.GT.ZVMAX2) THEN
        ZNOR=0.0
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZNORX=PVRL(JROF,JLEV)*PVRL(JROF,JLEV)
            ZNOR=MAX(ZNORX,ZNOR)
            IF(ZNOR.EQ.ZNORX) THEN
              ILEVEXP=JLEV
              IROFEXP=JROF
            ENDIF
          ENDDO
        ENDDO
        WRITE(KULOUT,*) ' V WIND TOO STRONG, EXPLOSION.'
        WRITE(KULOUT,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
        WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
        WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
        CALL ABOR1(' !!!V WIND TOO STRONG, EXPLOSION!!!')
      ENDIF
      IF (LMESSP.AND.ZEW.GT.ZVMAX2) THEN
        ZEW=0.0
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZEWX=PVRL(JROF,JLEV)*PVRL(JROF,JLEV)
            ZEW=MAX(ZEWX,ZEW)
            IF(ZEW.EQ.ZEWX) THEN
              ILEVEXP=JLEV
              IROFEXP=JROF
            ENDIF
          ENDDO
        ENDDO
        WRITE(KULOUT,*) ' U WIND TOO STRONG, EXPLOSION.'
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

      IF(LDSETTLS.AND.(KITER.GT.1)) THEN
        ZDTS22=PDTS22*4
        ZDTSA=PDTSA*2
        ZDTS62=PDTS62*4
        ZDT=PDT*2
      ELSE
        ZDTS22=PDTS22
        ZDTSA=PDTSA
        ZDTS62=PDTS62
        ZDT=PDT
      ENDIF

      LL2TLFFM=.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

      DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

!       Computation of the norm of the real wind vector.
!       Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
!       then computation of the coordinates of the medium point "M".
!       If LDSETTLS=T and JITER < KITER the origin point "O" is computed
!       instead of the medium point "M", and "M" is computed only at
!       the last iteration (JITER = KITER).

        ZLEVT=PVETAF(0)
        ZLEVB=PVETAF(KFLEV+1)
        ZFAC=REAL(KRLEVX)/(PVETAF(KFLEV+1)-PVETAF(0))
        ISTEST=0
        ISTESB=0

        IF (JITER.EQ.1) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF

!               computations on horizontal plans.

              ZNOR2=( PURL(JROF,JLEV)*PURL(JROF,JLEV)
     &           +PVRL(JROF,JLEV)*PVRL(JROF,JLEV) )
              PCOPHI(JROF,JLEV)=1.-ZDTS22*ZNOR2
              ZSPHSV=ZDTSA*(1.-ZDTS62*ZNOR2)
              ZINT=( PURL(JROF,JLEV)*PNORDL(JROF)
     &           +PVRL(JROF,JLEV)*PNORDM(JROF))*ZSPHSV
              PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)
     &           -ZINT*PGSQM2(JROF)
              PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)
     &           +ZINT* PGEMU(JROF)
              PSINCO(JROF,JLEV)=-( PURL(JROF,JLEV)*PNORDM(JROF)
     &           -PVRL(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV

!               computations on a vertical.

              PWF(JROF,JLEV)=PWRL(JROF,JLEV)
              PLEV(JROF,JLEV)=PVETAF(JLEV)-ZDT*0.5*PWRL(JROF,JLEV)
              IF(LDSETTLS.AND.(KITER.GT.1)) THEN
                ZLEVO=PLEV(JROF,JLEV)
              ELSE
                ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
              ENDIF
              ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5)))
              ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5)))
              ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
              IF(LDSETTLS.AND.(KITER.GT.1)) THEN
                PLEV(JROF,JLEV)=ZLEVO
              ELSE
                PLEV(JROF,JLEV)=0.5*(ZLEVO+PVETAF(JLEV))
              ENDIF

            ENDDO
          ENDDO

        ELSE

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF

!               ZPU,ZPV are the coordinates of VM in the local repere
!               related to G.

              IF(LDSETTLS) THEN
                ZPU= 0.5*(PR(JROF,JLEV)*ZUF(JROF,JLEV)
     &             +PS(JROF,JLEV)*ZVF(JROF,JLEV)
     &             +PURL(JROF,JLEV)*PNORDM(JROF)
     &             -PVRL(JROF,JLEV)*PNORDL(JROF))
                ZPV=0.5*(-PS(JROF,JLEV)*ZUF(JROF,JLEV)
     &             +PR(JROF,JLEV)*ZVF(JROF,JLEV)
     &             +PURL(JROF,JLEV)*PNORDL(JROF)
     &             +PVRL(JROF,JLEV)*PNORDM(JROF))
                PWF(JROF,JLEV)=0.5*(PWF(JROF,JLEV)+PWRL(JROF,JLEV))
              ELSE
                ZPU= PR(JROF,JLEV)*ZUF(JROF,JLEV)
     &             +PS(JROF,JLEV)*ZVF(JROF,JLEV)
                ZPV=-PS(JROF,JLEV)*ZUF(JROF,JLEV)
     &             +PR(JROF,JLEV)*ZVF(JROF,JLEV)
              ENDIF
              ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
              IF(JITER.EQ.KITER) THEN
                PCOPHI(JROF,JLEV) =1.-PDTS22*ZNOR2
                ZSPHSV            =PDTSA*(1.-PDTS62*ZNOR2)
              ELSE
                PCOPHI(JROF,JLEV) =1.-ZDTS22*ZNOR2
                ZSPHSV            =ZDTSA*(1.-ZDTS62*ZNOR2)
              ENDIF
              ZINT              =ZPV*ZSPHSV
              PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)
     &           -ZINT*PGSQM2(JROF)
              PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)
     &           +ZINT* PGEMU(JROF)
              PSINCO(JROF,JLEV) =-ZPU*ZSPHSV

!               computations on a vertical.

              IF(JITER.EQ.KITER) THEN
                PLEV(JROF,JLEV)=PVETAF(JLEV)-PDT*0.5*PWF(JROF,JLEV)
                ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
                ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5)))
                ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5)))
                ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
                PLEV(JROF,JLEV)=0.5*(ZLEVO+PVETAF(JLEV))
              ELSE
                PLEV(JROF,JLEV)=PVETAF(JLEV)-ZDT*0.5*PWF(JROF,JLEV)
                IF(LDSETTLS) THEN
                  ZLEVO=PLEV(JROF,JLEV)
                ELSE
                  ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
                ENDIF
                ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5)))
                ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5)))
                ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
                IF(LDSETTLS) THEN
                  PLEV(JROF,JLEV)=ZLEVO
                ELSE
                  PLEV(JROF,JLEV)=0.5*(ZLEVO+PVETAF(JLEV))
                ENDIF
              ENDIF

            ENDDO
          ENDDO

        ENDIF

        IF(ISTEST.NE.0) THEN
          WRITE(KULOUT,'(A,I6,A)') ' SMILAG TRAJECTORY OUT OF ATM ',
     &       ISTEST,' TIMES.'
          ENDIF
        IF(ISTESB.NE.0) THEN
          WRITE(KULOUT,'(A,I6,A)') ' SMILAG TRAJECTORY UNDERGROUND ',
     &       ISTESB,' TIMES.'
        ENDIF

        IF (LDVENIN) THEN

          DO JLEV=1,KFLEV
            ZMILS=0.5*(PVETAF(JLEV-1)+PVETAF(JLEV))
            ZMILS=REAL(INT(ZFAC*ZMILS)+1)/ZFAC
            ZMILI=0.5*(PVETAF(JLEV+1)+PVETAF(JLEV))
            ZMILI=REAL(INT(ZFAC*ZMILI))/ZFAC
            ZUSDLS=1./(ZMILS-PVETAF(JLEV))
            ZUSDLI=1./(ZMILI-PVETAF(JLEV))
            KDLX(JLEV)=0
            DO JROF=KSTART,KPROF
              ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
              ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
              ZRAPS=(ZLEVO-PVETAF(JLEV))*ZUSDLS
              ZRAPI=(ZLEVO-PVETAF(JLEV))*ZUSDLI
              ZRAP=MAX(ZRAPS,ZRAPI)
              KDLX(JLEV)=MAX(KDLX(JLEV),INT(ZRAP))
            ENDDO
            IF (KDLX(JLEV).NE.0) THEN
              DO JROF=KSTART,KPROF
                ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
                ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
                ILEV=KVAUTN(NINT(ZLEVO*ZFAC))
!               * Adjustement of ILEV by +/-1 if necessary:
                IF(ZLEVO.LT.PVETAF(ILEV)) THEN
                  ILEVM1=MAX(ILEV-1,1)
                  IF(ABS(ZLEVO-PVETAF(ILEVM1)).LT.
     &             PVETAF(ILEV)-ZLEVO) ILEV=ILEVM1
                ELSE
                  ILEVP1=MIN(ILEV+1,KFLEV)
                  IF(ABS(PVETAF(ILEVP1)-ZLEVO).LT.
     &             ZLEVO-PVETAF(ILEV)) ILEV=ILEVP1
                ENDIF
                PLEV(JROF,JLEV)=0.5*(PVETAF(ILEV)+PVETAF(JLEV))
              ENDDO
            ELSE
              DO JROF=KSTART,KPROF
                PLEV(JROF,JLEV)=PVETAF(JLEV)
              ENDDO
            ENDIF
          ENDDO

        ENDIF


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

        IF(JITER.NE.KITER) THEN

!         If LDSETTLS=T and JITER < KITER the wind is interpolated at
!         the origin point "O" instead of at the medium point "M".
!         In the other cases the wind is interpolated at "M".

          IWIS0=0
          IWISA(1)=1
          IWISA(2)=3
          IROT=1

!          Warning: ZX,ZX0,ZUL0,ZVL0,ZTL0,ZQL0,
!                   ZLL0,ZIL0,ZAL0,ZO3L0,ZSVL0,ZCL0,
!                   ZSVDL0,ZSPDL0,ZYL0,
!                   ZUZ0,ZVZ0,ZTZ0,ZQZ0,
!                   ZLZ0,ZIZ0,ZAZ0,ZO3Z0,ZSVZ0,PDUR,
!                   ZDP,ZDP0,
!                   ZU0,ZV0,ZT0,ZQ0,
!                   ZL0,ZI0,ZA0,ZO30,ZSV0,ZC0,ZSVD0,ZSPD0,ZY0,
!                   ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0,
!                   ZZLZ0,ZZIZ0,ZZAZ0,ZZO3Z0,ZZSVZ0
!                   are not used in this call of LARCIN.

          CALL LARCIN(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN
     &     ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KCUD,KHVI,LDHVSV,KFPASS,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,LDPLANE,LDNHDYN
     &     ,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &     ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD
     &     ,LDQMPD,LDQMHPD,LDADVL,LDADVI,LDADVA,LL2TLFFM,LDGPO3
     &     ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &     ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &     ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX
     &     ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &     ,KINDLAT,PDLLAT,KRLATX
     &     ,PURL0,PVRL0,PWRL0,ZX,ZX0
     &     ,ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZTL0,ZQL0
     &     ,ZLL0,ZIL0,ZAL0,ZO3L0,ZSVL0,ZCL0
     &     ,ZSVDL0,ZSVDL0,ZSPDL0,ZSPDL0,ZYL0
     &     ,ZUZ0,ZVZ0,ZTZ0,ZQZ0
     &     ,ZLZ0,ZIZ0,ZAZ0,ZO3Z0,ZSVZ0,PDUR,IPTX
     &     ,PLON,PLAT
     &     ,PR,PS
     &     ,ZUF,ZVF,PWF,ZDP,ZDP0
     &     ,ZU0,ZV0,ZT0,ZQ0
     &     ,ZL0,ZI0,ZA0,ZO30,ZSV0,ZC0,ZSVD0,ZSPD0,ZY0
     &     ,ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0
     &     ,ZZLZ0,ZZIZ0,ZZAZ0,ZZO3Z0,ZZSVZ0)

        ELSE

          IF(KVLAG.EQ.1.OR.KTLAG.EQ.1.OR.KWLAG.EQ.1.OR.
     &     ((KSVDLAG.EQ.1.OR.KSPDLAG.EQ.1).AND.LDNHDYN).OR.
     &     (KQLAG.EQ.1.AND.LDVENIN)) THEN
            IWIS0=0
            IWISA(1)=2
            IWISA(2)=3
            IF(KWLAG.EQ.1) THEN
              IROT=1
            ELSE
              IROT=0
            ENDIF
          ELSE
            IWIS0=-999
          ENDIF

!          Warning: ZURL0,ZVRL0,ZWRL0,ZX0,ZUL0,ZVL0,ZTL0,
!                   ZLL0,ZIL0,ZAL0,ZO3L0,PSVL0,
!                   PLZ0,PIZ0,PAZ0,PO3Z0,ZSVZ0,PDUR,
!                   ZUF0,ZVF0,ZWF0,ZDP0,
!                   ZL0,ZI0,ZA0,ZO30,PSV0,
!                   PZLZ0,PZIZ0,PZAZ0,PZO3Z0,ZZSVZ0
!                   are not used in this call of LARCIN.

          IF (IWIS0.NE.-999) CALL LARCIN(
     &     KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN
     &     ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KCUD,KHVI,LDHVSV,KFPASS,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,LDPLANE,LDNHDYN
     &     ,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &     ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD
     &     ,LDQMPD,LDQMHPD,LDADVL,LDADVI,LDADVA,LL2TLFFM,LDGPO3
     &     ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &     ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &     ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX
     &     ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &     ,KINDLAT,PDLLAT,KRLATX
     &     ,ZURL0,ZVRL0,ZWRL0,PX,ZX0
     &     ,PUL0,PVL0,ZUL0,ZVL0,PTL0,ZTL0,PQL0
     &     ,ZLL0,ZIL0,ZAL0,ZO3L0,PSVL0,PCL0
     &     ,PSVDL0,ZSVDL0,PSPDL0,ZSPDL0,ZYL0
     &     ,PUZ0,PVZ0,PTZ0,PQZ0
     &     ,PLZ0,PIZ0,PAZ0,PO3Z0,ZSVZ0,PDUR,IPTX
     &     ,PLON,PLAT
     &     ,PR,PS
     &     ,ZUF0,ZVF0,ZWF0,PDP0,ZDP0
     &     ,PU0,PV0,PT0,PQ0
     &     ,ZL0,ZI0,ZA0,ZO30,PSV0,PC0,PSVD0,PSPD0,ZY0
     &     ,PZUZ0,PZVZ0,PZTZ0,PZQZ0
     &     ,PZLZ0,PZIZ0,PZAZ0,PZO3Z0,ZZSVZ0)

        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE LARMES
