      SUBROUTINE LAINOR(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN
     &          ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KCUD,KHVI,LDHVSV
     &          ,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP,KCONF,KLOSP
     &          ,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG,LDVENIN,LDPLANE
     &          ,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &          ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD
     &          ,LDADVL,LDADVI,LDADVA,LDGPO3
     &          ,KANTW,KANTT,KANTV,KANT0
     &          ,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9
     &          ,PLL9,PIL9,PAL9,PO3L9,PSVL9,PCL9,PX,PX0
     &          ,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9
     &          ,PUZ9,PVZ9,PTZ9,PQZ9
     &          ,PLZ9,PIZ9,PAZ9,PO3Z9,PSVZ9,PDUR,PINDX,PINDY
     &          ,PVETAF,PVETAH,PVETAON,PVETAOX
     &          ,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KPTX,KDLX
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PDP9,PDP0,PU9,PV9,PT9,PQ9
     &          ,PL9,PI9,PA9,PO39,PSV9,PC9,PSVD9,PSPD9,PY9
     &          ,PZUZ9,PZVZ9,PZTZ9,PZQZ9
     &          ,PZLZ9,PZIZ9,PZAZ9,PZO3Z9,PZSVZ9)

#ifdef DOC
!**** *LAINOR- semi-LAgrangian scheme:
!               INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!     If KANT0=0:
!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.
!     If KANT0=1:
!      Once the origin point O is known, this subroutine determines
!      the anterior point A in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the anterior point
!      of the SL trajectory. This case only occurs in the two-time level
!      semi-Lagrangian scheme.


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
!          KULOUT  - Output logical unity.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KCONF   - Configuration.
!          KLOSP   - In 3D model, ln(ps) is prognostic variable if
!                    KLOSP=0, ps is prognostic variable if KLOSP=1.
!          KVLAG   - Switch for different discretizations of continuity
!                    equation.
!          KWLAG  -  Switch for different discretizations of momentum
!                    equations.
!          KTLAG  -  Switch for different discretizations of temperature
!                    equation.
!          KQLAG  -  Switch for different discretizations of moisture
!                    equation.
!          KSVDLAG-  Switch for different discretizations of vertical divergence
!                    equation.
!          KSPDLAG-  Switch for different discretizations of pressure departure
!                    equation.
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQMX   - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Press,Q or pass. Var).
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
!          LDADVL  - Advect cloud liquid water.
!          LDADVI  - Advect cloud ice.
!          LDADVA  - Advect cloud fraction.
!          LDGPO3  - Grid-point prognostic ozone (EC).
!          KANTW   - 1/0: interpolation/no interpolation required at the
!                    anterior point for momentum equation.
!          KANTT   - 1/0: interpolation/no interpolation required at the
!                    anterior point for temperature equation.
!          KANTV   - 1/0: interpolation/no interpolation required at the
!                    anterior point for continuity equation.
!          KANT0   - 1/0: anterior/origin point.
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
!          PLL9    - Quantity to interpolate at the origin point for
!                    cloud liquid water.
!          PIL9    - Quantity to interpolate at the origin point for
!                    cloud ice.
!          PAL9    - Quantity to interpolate at the origin point for
!                    cloud fraction.
!          PO3L9   - Quantity to interpolate at the origin point for
!                    grid-point prognostic ozone.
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
!                    in the vertical divergence equation (if NTLAG=3).
!          PSPDL9  - 3D quantity to interpolate at the origin point
!                    in the pressure departure equation.
!          PSPDL0  - Second quantity to interpolate at the origin point
!                    in the pressure departure equation (if NTLAG=3).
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
!          PO3Z9   - Quantity to interpolate at the origin point for
!                    grid-point prognostic ozone: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PSVZ9   - Quantity to interpolate at the origin point in the
!                    passive scalars equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point in
!                    the 3D model.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point
!                    in the 3D model.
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
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the
!                    pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCUDWM  - weights for CUD-5 meridian derivatives.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          KPTX    - index for locating in array PDUR.
!        INPUT:
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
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
!          PL9     - Interpolated quantity at the origin point for
!                    cloud liquid water.
!          PI9     - Interpolated quantity at the origin point for
!                    cloud ice.
!          PA9     - Interpolated quantity at the origin point for
!                    cloud fraction.
!          PO39    - Interpolated quantity at the origin point for
!                    grid-point prognostic ozone.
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
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation,
!                    containing the vertical derivative.
!          PZTZ9   - Interpolated quantity at the origin point for the
!                    temperature equation,
!                    containing the vertical derivative.
!          PZQZ9   - Interpolated quantity at the origin point for the
!                    humidity equation,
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
!          PZO3Z9  - Interpolated quantity at the origin point for
!                    grid-point prognostic ozone,
!                    containing the vertical derivative.
!          PZSVZ9  - Interpolated quantity at the origin point for
!                    passive scalars,
!                    containing the vertical derivative.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls LARCIN.
!        Is called by LAPINE (3D model) or LADINE (2D shallow water model).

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
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!               - Less severe vertical bounding for O/A.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      REAL PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PQL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PLL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PIL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PAL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PO3L9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PX   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PX0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PYL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PQZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PLZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PIZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PAZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PO3Z9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVZ9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PINDX(KPROMA)
      REAL PINDY(KPROMA)
      REAL PVETAF(0:KFLEV+1)
      REAL PVETAH(0:KFLEV)
      INTEGER KVAUTF(0:KRLEVX)
      INTEGER KVAUTN(0:KRLEVX)
      REAL PVCUICO(4,0:KFLEV-1)
      INTEGER KINDLAT(KRLATX)
      REAL PDLLAT(KRLATX)
      REAL PLSDEPI(KGLN:KGLX)
      REAL PLATI(KGLN:KGLX)
      REAL PIPI0(KGLN:KGLX)
      REAL PIPI1(KGLN:KGLX)
      REAL PIPI2(KGLN:KGLX)
      REAL PCUDWM(-3:6,2)
      REAL PCOLON(KPROMA)
      REAL PSILON(KPROMA)
      REAL PGEMU (KPROMA)
      REAL PGSQM2(KPROMA)
      REAL PGECLO(KPROMA)
      REAL PGESLO(KPROMA)
!     INPUT AND OUTPUT:
      REAL PCOSCO(KPROMA,KFLEV)
      REAL PSINCO(KPROMA,KFLEV)
      REAL PSINLA(KPROMA,KFLEV)
      REAL PCOPHI(KPROMA,KFLEV)
      REAL PLEV  (KPROMA,KFLEV)
!     INPUT:
      INTEGER KDLX(KFLEV)
!     OUTPUT:
      REAL PLON(KPROMA,KFLEV)
      REAL PLAT(KPROMA,KFLEV)
      REAL PO(KPROMA,KFLEV)
      REAL PQ(KPROMA,KFLEV)
      REAL PDP9(KPROMA,KFLEV)
      REAL PDP0(KPROMA,KFLEV)
      REAL PU9 (KPROMA,KFLEV)
      REAL PV9 (KPROMA,KFLEV)
      REAL PT9 (KPROMA,KFLEV)
      REAL PQ9 (KPROMA,KFLEV)
      REAL PL9 (KPROMA,KFLEV)
      REAL PI9 (KPROMA,KFLEV)
      REAL PA9 (KPROMA,KFLEV)
      REAL PO39(KPROMA,KFLEV)
      REAL PSV9(KPROMA,KFLEV,KFPASS)
      REAL PC9 (KPROMA,KFLEV)
      REAL PSVD9 (KPROMA,KFLEV)
      REAL PSPD9 (KPROMA,KFLEV)
      REAL PY9 (KPROMA,KFLEV)
      REAL PZUZ9 (KPROMA,KFLEV)
      REAL PZVZ9 (KPROMA,KFLEV)
      REAL PZTZ9 (KPROMA,KFLEV)
      REAL PZQZ9 (KPROMA,KFLEV)
      REAL PZLZ9 (KPROMA,KFLEV)
      REAL PZIZ9 (KPROMA,KFLEV)
      REAL PZAZ9 (KPROMA,KFLEV)
      REAL PZO3Z9(KPROMA,KFLEV)
      REAL PZSVZ9(KPROMA,KFLEV,KFPASS)
!     LOCAL:
      INTEGER IWISA(3)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

      IWISA(1)=3+KANT0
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

      IF(KCONF/100.NE.2) THEN

        IWISA(2)=3

        ZVETAON=(1.-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
        ZVETAOX=(1.-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

        IF(LDPLANE) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF

!               computations on horizontal plans.

              PSINCO(JROF,JLEV)=2.*PSINCO(JROF,JLEV)-PINDY(JROF)
              PCOSCO(JROF,JLEV)=2.*PCOSCO(JROF,JLEV)-PINDX(JROF)

!               computations on a vertical.

              PLEV(JROF,JLEV)=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
              PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,
     &         PLEV(JROF,JLEV)))

            ENDDO
          ENDDO

        ELSE

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF

!               computations on horizontal plans.

              PSINLA(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PSINLA(JROF,JLEV)
     &         -PGEMU (JROF)
              PSINCO(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PSINCO(JROF,JLEV)
              PCOSCO(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PCOSCO(JROF,JLEV)
     &         -PGSQM2(JROF)

!               computations on a vertical.

              PLEV(JROF,JLEV)=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
              PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,
     &         PLEV(JROF,JLEV)))

!               Computation of the angle <0,G> before calling LARCIN:

              PCOPHI(JROF,JLEV)
     &         =2.*PCOPHI(JROF,JLEV)*PCOPHI(JROF,JLEV)-1.

            ENDDO
          ENDDO

        ENDIF

      ELSE

        IWISA(2)=2

        IF(LDPLANE) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF

!               computations on horizontal plans.

              PSINCO(JROF,JLEV)=2.*PSINCO(JROF,JLEV)-PINDY(JROF)
              PCOSCO(JROF,JLEV)=2.*PCOSCO(JROF,JLEV)-PINDX(JROF)
            ENDDO
          ENDDO

        ELSE

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF

!               computations on horizontal plans.

              PSINLA(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PSINLA(JROF,JLEV)
     &         -PGEMU (JROF)
              PSINCO(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PSINCO(JROF,JLEV)
              PCOSCO(JROF,JLEV)=2.*PCOPHI(JROF,JLEV)*PCOSCO(JROF,JLEV)
     &         -PGSQM2(JROF)

!               Computation of the angle <0,G> before calling LARCIN:

              PCOPHI(JROF,JLEV)
     &         =2.*PCOPHI(JROF,JLEV)*PCOPHI(JROF,JLEV)-1.

            ENDDO
          ENDDO

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

      IROT=1

!  Warning: ZURL0,ZVRL0,ZWRL0,ZUF0,ZVF0,ZWF0 are not
!              used in this call to LARCIN.

      CALL LARCIN(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX
     &           ,KDLUN,KDLUX,KDGUN,KDGUX
     &           ,KCUD,KHVI,LDHVSV
     &           ,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT
     &           ,KANTW,KANTT,KANTV
     &           ,LDPLANE,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &           ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD
     &           ,LDQMHPD,LDADVL,LDADVI,LDADVA,LDGPO3
     &           ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &           ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX
     &           ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &           ,KINDLAT,PDLLAT,KRLATX
     &           ,ZURL0,ZVRL0,ZWRL0,PX,PX0
     &           ,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9
     &           ,PLL9,PIL9,PAL9,PO3L9,PSVL9,PCL9
     &           ,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9
     &           ,PUZ9,PVZ9,PTZ9,PQZ9
     &           ,PLZ9,PIZ9,PAZ9,PO3Z9,PSVZ9,PDUR,KPTX
     &           ,PLON,PLAT
     &           ,PO,PQ
     &           ,ZUF0,ZVF0,ZWF0,PDP9,PDP0
     &           ,PU9,PV9,PT9,PQ9
     &           ,PL9,PI9,PA9,PO39,PSV9,PC9,PSVD9,PSPD9,PY9
     &           ,PZUZ9,PZVZ9,PZTZ9,PZQZ9
     &           ,PZLZ9,PZIZ9,PZAZ9,PZO3Z9,PZSVZ9)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAINOR


