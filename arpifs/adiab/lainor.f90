      SUBROUTINE LAINOR(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN
     &          ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KCUD,KHVI,LDHVSV
     &          ,KFPASS,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG,LDVENIN,LDPLANE
     &          ,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &          ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD
     &          ,LDGPO3,LDADVL,LDADVI,LDADVA,LD2TLFF1
     &          ,PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9
     &          ,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PX,PX0
     &          ,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9
     &          ,PUZ9,PVZ9,PTZ9,PQZ9
     &          ,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9,PDUR,PINDX,PINDY
     &          ,PVETAF,PVETAH,PVETAON,PVETAOX
     &          ,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,KDLX
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KPTX
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PDP9,PDP0,PU9,PV9,PT9,PQ9
     &          ,PO39,PL9,PI9,PA9,PSV9,PC9,PSVD9,PSPD9,PY9
     &          ,PZUZ9,PZVZ9,PZTZ9,PZQZ9
     &          ,PZO3Z9,PZLZ9,PZIZ9,PZAZ9,PZSVZ9)

#ifdef DOC
!**** *LAINOR- semi-LAgrangian scheme:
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
!          KFPASS  - number of passive scalars.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          KQLAG   - switch for discretization of moisture equation.
!          KSVDLAG - switch for discretization of vertical divergence equation.
!          KSPDLAG - switch for discretization of pressure departure equation.
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQM[X] - use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Press,q,passive var, NH var).
!          LDQMH[X]- use quasi-monotone interpolation in the horizontal
!                    for field X (Wind,Temp,Press,q,passive var, NH var).
!          LDGPO3  - Grid-point prognostic ozone (EC).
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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCIN.
!        Is called by LAPINE (3D model) 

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
!        K. YESSAD 98-05-06: new quantities PURL and PVRL if LD2TLFF1=.T..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!        Modified 98-05-27 by E. Holm:
!             - Order of ozoner changed in call and call to LARCIN.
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
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KVLAG
      INTEGER,INTENT(IN) ::  KWLAG
      INTEGER,INTENT(IN) ::  KTLAG
      INTEGER,INTENT(IN) ::  KQLAG
      INTEGER,INTENT(IN) ::  KSVDLAG
      INTEGER,INTENT(IN) ::  KSPDLAG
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
      LOGICAL,INTENT(IN) ::  LDGPO3
      LOGICAL,INTENT(IN) ::  LDADVL
      LOGICAL,INTENT(IN) ::  LDADVI
      LOGICAL,INTENT(IN) ::  LDADVA
      LOGICAL,INTENT(IN) ::  LD2TLFF1
      REAL,INTENT(IN) ::  PURL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PLL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PIL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PAL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PX   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PX0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PYL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PO3Z9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PLZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PIZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PAZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVZ9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PDUR (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PINDX(KPROMA)
      REAL,INTENT(IN) ::  PINDY(KPROMA)
      REAL,INTENT(IN) ::  PVETAF(0:KFLEV+1)
      REAL,INTENT(IN) ::  PVETAH(0:KFLEV)
      REAL,INTENT(IN) ::  PVETAON
      REAL,INTENT(IN) ::  PVETAOX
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
      INTEGER,INTENT(IN) ::  KDLX(KFLEV)

!     INPUT AND OUTPUT:
      REAL,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PLEV  (KPROMA,KFLEV)
      INTEGER,INTENT(INOUT) ::  KPTX

!     OUTPUT:
      REAL,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PO(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PQ(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PDP9(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PDP0(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PU9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PV9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PT9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PQ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PO39(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PL9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PI9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PA9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSV9(KPROMA,KFLEV,KFPASS)
      REAL,INTENT(OUT) ::  PC9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSVD9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSPD9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PY9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZUZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZVZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZTZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZQZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZO3Z9(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZLZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZIZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZAZ9 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PZSVZ9(KPROMA,KFLEV,KFPASS)

!     LOCAL:
      INTEGER IWISA(3)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

      IWISA(1)=3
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

      ZVETAON=(1.-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
      ZVETAOX=(1.-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

      IF(LDPLANE) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

!             computations on horizontal plans.

            PSINCO(JROF,JLEV)=2.*PSINCO(JROF,JLEV)-PINDY(JROF)
            PCOSCO(JROF,JLEV)=2.*PCOSCO(JROF,JLEV)-PINDX(JROF)

!             computations on a vertical.

            PLEV(JROF,JLEV)=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
            PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,
     &         PLEV(JROF,JLEV)))

          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

!             computations on horizontal plans.

            PSINLA(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PSINLA(JROF,JLEV)
     &         -PGEMU (JROF)
            PSINCO(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PSINCO(JROF,JLEV)
            PCOSCO(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PCOSCO(JROF,JLEV)
     &         -PGSQM2(JROF)

!             computations on a vertical.

            PLEV(JROF,JLEV)=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
            PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,
     &         PLEV(JROF,JLEV)))

!             Computation of the angle <0,G> before calling LARCIN:

            PCOPHI(JROF,JLEV)
     &         =2.*PCOPHI(JROF,JLEV)*PCOPHI(JROF,JLEV)-1.

          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

      IROT=1

!  Warning: ZWRL0,ZUF0,ZVF0,ZWF0 are not
!              used in this call to LARCIN.

      CALL LARCIN(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX
     &           ,KDLUN,KDLUX,KDGUN,KDGUX
     &           ,KCUD,KHVI,LDHVSV
     &           ,KFPASS,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT
     &           ,LDPLANE,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &           ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD
     &           ,LDQMHPD,LDGPO3,LDADVL,LDADVI,LDADVA,LD2TLFF1
     &           ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &           ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX
     &           ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &           ,KINDLAT,PDLLAT,KRLATX
     &           ,PURL,PVRL,ZWRL0,PX,PX0
     &           ,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9
     &           ,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9
     &           ,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9
     &           ,PUZ9,PVZ9,PTZ9,PQZ9
     &           ,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9,PDUR,KPTX
     &           ,PLON,PLAT
     &           ,PO,PQ
     &           ,ZUF0,ZVF0,ZWF0,PDP9,PDP0
     &           ,PU9,PV9,PT9,PQ9
     &           ,PO39,PL9,PI9,PA9,PSV9,PC9,PSVD9,PSPD9,PY9
     &           ,PZUZ9,PZVZ9,PZTZ9,PZQZ9
     &           ,PZO3Z9,PZLZ9,PZIZ9,PZAZ9,PZSVZ9)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAINOR


