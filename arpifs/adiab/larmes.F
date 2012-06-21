      SUBROUTINE LARMES(KASLB1,KPROMA,KSTART,KPROF,KSTGLO,KFLEV,KGLN
     &          ,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KCUD,KHVI,LDHVSV
     &          ,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP,KCONF,KLOSP
     &          ,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG
     &          ,KITER,PVMAX1,PVMAX2,LDVENIN,LDPLANE,LDAVTRA,LDCUTRA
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

!      The computation of the location of the medium point I of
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
!          KSTGLO  - global offset into nproma buffer.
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
!          KWLAG   - Switch for different discretizations of momentum
!                    equations.
!          KTLAG   - Switch for different discretizations of temperature
!                    equation.
!          KQLAG   - Switch for different discretizations of moisture
!                    equation.
!          KSVDLAG - Switch for different discretizations of vertical divergence
!                    equation.
!          KSPDLAG - Switch for different discretizations of pressure departure
!                    equation.
!          KITER   - Number of iterations for computing the medium
!                    point.
!          PVMAX1  - For a wind above this value, print of a warning.
!          PVMAX2  - For a wind above this value, CALL ABOR1.
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDAVTRA - switch: .T. = average along traj. to find origin point
!          LDCUTRA - switch: .T. = cubic interpolation to find origin point
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQMX   - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Pressure,Q, or passive Variables).
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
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
!          PVETAF  - Values of full-level vertical coordinate
!          PVETAH  - Values of ETA at half levels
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
!          PDTSA   - (Delta t/a)
!          PDTS62  - (Delta t/a)*(Delta t/a)/6
!          PDTS22  - (Delta t/a)*(Delta t/a)/2
!          PDT     - For leap-frog scheme (three-time level scheme):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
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
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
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
!        See documentation

!     Externals.
!     ----------
!        Calls  LARCIN.
!        Is called by LAPINE (3D model) or LADINE (2D shallow water model).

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      REAL PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PURL(KASLB1,KFLEV)
      REAL PVRL(KASLB1,KFLEV)
      REAL PWRL(KASLB1,KFLEV)
      REAL PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PQL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVDL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSPDL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PX   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PQZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PLZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PIZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PAZ0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PO3Z0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR (KASLB1,KFLDN:KFLDX,KBUF)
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
      REAL PNORDL(KPROMA)
      REAL PNORDM(KPROMA)
!     OUTPUT:
      REAL PLON(KPROMA,KFLEV)
      REAL PLAT(KPROMA,KFLEV)
      REAL PCOSCO(KPROMA,KFLEV)
      REAL PSINCO(KPROMA,KFLEV)
      REAL PSINLA(KPROMA,KFLEV)
      REAL PCOPHI(KPROMA,KFLEV)
      REAL PLEV  (KPROMA,KFLEV)
      INTEGER KDLX(KFLEV)
      REAL PR (KPROMA,KFLEV)
      REAL PS (KPROMA,KFLEV)
      REAL PDP0(KPROMA,KFLEV)
      REAL PU0 (KPROMA,KFLEV)
      REAL PV0 (KPROMA,KFLEV)
      REAL PT0 (KPROMA,KFLEV)
      REAL PQ0 (KPROMA,KFLEV)
      REAL PSV0(KPROMA,KFLEV,KFPASS)
      REAL PC0 (KPROMA,KFLEV)
      REAL PSVD0 (KPROMA,KFLEV)
      REAL PSPD0 (KPROMA,KFLEV)
      REAL PWF(KPROMA,KFLEV)
      REAL PZUZ0 (KPROMA,KFLEV)
      REAL PZVZ0 (KPROMA,KFLEV)
      REAL PZTZ0 (KPROMA,KFLEV)
      REAL PZQZ0 (KPROMA,KFLEV)
      REAL PZLZ0 (KPROMA,KFLEV)
      REAL PZIZ0 (KPROMA,KFLEV)
      REAL PZAZ0 (KPROMA,KFLEV)
      REAL PZO3Z0(KPROMA,KFLEV)
!     LOCAL:
      REAL ZUF(KPROMA,KFLEV)
      REAL ZVF(KPROMA,KFLEV)
      INTEGER IWISA(4)
      INTEGER IXLAG(6)
      INTEGER ILOCV(KPROMA)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

      ZNOR=0.
      ZEW=0.
      ZVMAX1=PVMAX1*PVMAX1
      ZVMAX2=PVMAX2*PVMAX2
      DO JROF=KSTART,KPROF
        IF (LMESSP) THEN
          ILOCV(JROF) = NSLCORE(JROF+KSTGLO-1)
        ELSE
          ILOCV(JROF) = JROF
        ENDIF
      ENDDO

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ILOC = ILOCV(JROF)
          ZNOR=MAX(PVRL(ILOC,JLEV)*PVRL(ILOC,JLEV),ZNOR)
          ZEW =MAX(PURL(ILOC,JLEV)*PURL(ILOC,JLEV),ZEW )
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
            ILOC = ILOCV(JROF)
            ZNORX=PVRL(ILOC,JLEV)*PVRL(ILOC,JLEV)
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
            ILOC = ILOCV(JROF)
            ZEWX=PVRL(ILOC,JLEV)*PVRL(ILOC,JLEV)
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

      IF(LDAVTRA.AND.(KITER.GT.1)) THEN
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

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

      DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "I".

!       computation of the norm of the real wind vector.
!       computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
!       then computation of the coordinates of the medium point "I".

        IF(KCONF/100.NE.2) THEN

          ZLEVT=PVETAF(0)
          ZLEVB=PVETAF(KFLEV+1)
          ZFAC=REAL(KRLEVX)/(PVETAF(KFLEV+1)-PVETAF(0))
          ISTEST=0
          ISTESB=0

          IF (JITER.EQ.1) THEN

            DO JLEV=1,KFLEV
              DO JROF=KSTART,KPROF

!                 computations on horizontal plans.

                ILOC = ILOCV(JROF)
                ZNOR2=( PURL(ILOC,JLEV)*PURL(ILOC,JLEV)
     &           +PVRL(ILOC,JLEV)*PVRL(ILOC,JLEV) )
                PCOPHI(JROF,JLEV)=1.-ZDTS22*ZNOR2
                ZSPHSV=ZDTSA*(1.-ZDTS62*ZNOR2)
                ZINT=( PURL(ILOC,JLEV)*PNORDL(JROF)
     &           +PVRL(ILOC,JLEV)*PNORDM(JROF))*ZSPHSV
                PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)
     &           -ZINT*PGSQM2(JROF)
                PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)
     &           +ZINT* PGEMU(JROF)
                PSINCO(JROF,JLEV)=-( PURL(ILOC,JLEV)*PNORDM(JROF)
     &           -PVRL(ILOC,JLEV)*PNORDL(JROF) )*ZSPHSV

!                 computations on a vertical.

                PWF(JROF,JLEV)=PWRL(ILOC,JLEV)
                PLEV(JROF,JLEV)=PVETAF(JLEV)-ZDT*0.5*PWRL(ILOC,JLEV)
                IF(LDAVTRA.AND.(KITER.GT.1)) THEN
                  ZLEVO=PLEV(JROF,JLEV)
                ELSE
                  ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
                ENDIF
                ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5)))
                ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5)))
                ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
                IF(LDAVTRA.AND.(KITER.GT.1)) THEN
                  PLEV(JROF,JLEV)=ZLEVO
                ELSE
                  PLEV(JROF,JLEV)=0.5*(ZLEVO+PVETAF(JLEV))
                ENDIF

              ENDDO
            ENDDO

          ELSE

            DO JLEV=1,KFLEV
              DO JROF=KSTART,KPROF

!                 ZPU,ZPV are the coordinates of VM in the local repere
!                 related to G.

                IF(LDAVTRA) THEN
                  ILOC = ILOCV(JROF)
                  ZPU= 0.5*(PR(JROF,JLEV)*ZUF(JROF,JLEV)
     &             +PS(JROF,JLEV)*ZVF(JROF,JLEV)
     &             +PURL(ILOC,JLEV)*PNORDM(JROF)
     &             -PVRL(ILOC,JLEV)*PNORDL(JROF))
                  ZPV=0.5*(-PS(JROF,JLEV)*ZUF(JROF,JLEV)
     &             +PR(JROF,JLEV)*ZVF(JROF,JLEV)
     &             +PURL(ILOC,JLEV)*PNORDL(JROF)
     &             +PVRL(ILOC,JLEV)*PNORDM(JROF))
                  PWF(JROF,JLEV)=0.5*(PWF(JROF,JLEV)+PWRL(ILOC,JLEV))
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

!                 computations on a vertical.

                IF(JITER.EQ.KITER) THEN
                  PLEV(JROF,JLEV)=PVETAF(JLEV)-PDT*0.5*PWF(JROF,JLEV)
                  ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
                  ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5)))
                  ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5)))
                  ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
                  PLEV(JROF,JLEV)=0.5*(ZLEVO+PVETAF(JLEV))
                ELSE
                  PLEV(JROF,JLEV)=PVETAF(JLEV)-ZDT*0.5*PWF(JROF,JLEV)
                  IF(LDAVTRA) THEN
                    ZLEVO=PLEV(JROF,JLEV)
                  ELSE
                    ZLEVO=2.*PLEV(JROF,JLEV)-PVETAF(JLEV)
                  ENDIF
                  ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5)))
                  ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5)))
                  ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
                  IF(LDAVTRA) THEN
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
!                   Adjustement of ILEV by +/-1 if necessary:
                  IF(ZLEVO.LT.PVETAF(ILEV)) THEN
                    ILEVM1=MAX(ILEV-1,1)
                    IF(ABS(ZLEVO-PVETAF(ILEVM1)).LT.
     &               PVETAF(ILEV)-ZLEVO) ILEV=ILEVM1
                  ELSE
                    ILEVP1=MIN(ILEV+1,KFLEV)
                    IF(ABS(PVETAF(ILEVP1)-ZLEVO).LT.
     &               ZLEVO-PVETAF(ILEV)) ILEV=ILEVP1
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

        ELSE

          IF (JITER.EQ.1) THEN

            DO JLEV=1,KFLEV
              DO JROF=KSTART,KPROF

!                 computations on horizontal plans.

                ILOC = ILOCV(JROF)
                ZNOR2= ( PURL(ILOC,JLEV)*PURL(ILOC,JLEV)
     &           +PVRL(ILOC,JLEV)*PVRL(ILOC,JLEV) )
                PCOPHI(JROF,JLEV)=1.-PDTS22*ZNOR2
                ZSPHSV           =PDTSA*(1.-PDTS62*ZNOR2)
                ZINT= ( PURL(ILOC,JLEV)*PNORDL(JROF)
     &           +PVRL(ILOC,JLEV)*PNORDM(JROF) )*ZSPHSV
                PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)
     &           -ZINT*PGSQM2(JROF)
                PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)
     &           +ZINT* PGEMU(JROF)
                PSINCO(JROF,JLEV)=-( PURL(ILOC,JLEV)*PNORDM(JROF)
     &           -PVRL(ILOC,JLEV)*PNORDL(JROF) )*ZSPHSV

              ENDDO
            ENDDO

          ELSE

            DO JLEV=1,KFLEV
              DO JROF=KSTART,KPROF

!                 ZPU,ZPV are the coordinates of VM in the local repere
!                 related to G.

                ZPU= PR(JROF,JLEV)*ZUF(JROF,JLEV)
     &           +PS(JROF,JLEV)*ZVF(JROF,JLEV)
                ZPV=-PS(JROF,JLEV)*ZUF(JROF,JLEV)
     &           +PR(JROF,JLEV)*ZVF(JROF,JLEV)
                ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
                PCOPHI(JROF,JLEV) =1.-PDTS22*ZNOR2
                ZSPHSV            =PDTSA*(1.-PDTS62*ZNOR2)
                ZINT              =ZPV*ZSPHSV
                PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)
     &           -ZINT*PGSQM2(JROF)
                PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)
     &           +ZINT* PGEMU(JROF)
                PSINCO(JROF,JLEV) =-ZPU*ZSPHSV

              ENDDO
            ENDDO

          ENDIF

        ENDIF

!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "I".

        IF(JITER.NE.KITER) THEN

          IF(KCONF/100.NE.2) THEN
            IWIS0=0
            IWISA(1)=1
            IWISA(2)=3
          ELSE
            IWIS0=0
            IWISA(1)=1
            IWISA(2)=2
          ENDIF
          IROT=1

!          Warning: ZX,ZX0,ZUL0,ZVL0,ZTL0,ZQL0,
!                   ZLL0,ZIL0,ZAL0,ZO3L0,ZSVL0,ZCL0,
!                   ZUZ0,ZVZ0,ZTZ0,ZQZ0
!                   ZLZ0,ZIZ0,ZAZ0,ZO3Z0,ZSVZ0,PDUR,
!                   ZDP,ZDP0,
!                   ZU0,ZV0,ZT0,ZQ0,
!                   ZL0,ZI0,ZA0,ZO30,ZSV0,ZC0,
!                   ZSVDL0,ZSVDL0,ZSPDL0,ZSPDL0,ZYL0,ZSVD0,ZSPD0,ZY0
!                   ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0,
!                   ZZLZ0,ZZIZ0,ZZAZ0,ZZO3Z0,ZZSVZ0
!                   are not used in this call of LARCIN.

          CALL LARCIN(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN
     &     ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KCUD,KHVI,LDHVSV,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,0,0,0,LDPLANE,LDNHDYN
     &     ,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &     ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD
     &     ,LDQMPD,LDQMHPD,LDADVL,LDADVI,LDADVA,LDGPO3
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

          IF(KCONF/100.NE.2) THEN
            IF(KVLAG.EQ.1.OR.KTLAG.EQ.1.OR.KWLAG.EQ.1.OR.
     &       ((KSVDLAG.EQ.1.OR.KSPDLAG.EQ.1).AND.LDNHDYN).OR.
     &       (KQLAG.EQ.1.AND.LDVENIN)) THEN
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
          ELSEIF(KCONF/100.EQ.2) THEN
            IWIS0=0
            IWISA(1)=2
            IWISA(2)=2
            IROT=0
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
     &     ,KCUD,KHVI,LDHVSV,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,0,0,0,LDPLANE,LDNHDYN
     &     ,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &     ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD
     &     ,LDQMPD,LDQMHPD,LDADVL,LDADVI,LDADVA,LDGPO3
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
