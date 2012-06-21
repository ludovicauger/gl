      SUBROUTINE LARCIN(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN
     &          ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KCUD,KHVI,LDHVSV,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KWISA,KXLAG,KROT,KANTW,KANTT,KANTV,LDPLANE,LDNHDYN
     &          ,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP
     &          ,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD
     &          ,LDADVL,LDADVI,LDADVA,LDGPO3
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX
     &          ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,PURL0,PVRL0,PWRL0,PX,PX0
     &          ,PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,PQSL
     &          ,PLSL,PISL,PASL,PO3SL,PSVSL,PCSL
     &          ,PSVDSL,PSVDSL2,PSPDSL,PSPDSL2,PYSL
     &          ,PUSLZ,PVSLZ,PTSLZ,PQSLZ
     &          ,PLSLZ,PISLZ,PASLZ,PO3SLZ,PSVSLZ,PDUR,KPTX
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PUF0,PVF0,PWF0,PDP,PDP0
     &          ,PUF,PVF,PTF,PQF
     &          ,PLF,PIF,PAF,PO3F,PSVF,PCF,PSVDF,PSPDF,PYF
     &          ,PUFZ,PVFZ,PTFZ,PQFZ
     &          ,PLFZ,PIFZ,PAFZ,PO3FZ,PSVFZ)

#ifdef DOC
!**** *LARCIN  -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.
!       At last determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square (more points if CUD-5 interpolation),
!         and of the interpolation point.
!       - interpolations.

!**   Interface.
!     ----------
!        *CALL* *LARCIN(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1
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
!          KCUD    - switch for CUD interpolation at origin pointS, 1->ON.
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
!          KWISA   - array containing switches.
!                    KWISA(1)=1: medium point interpolations for wind
!                                to find trajectory.
!                    KWISA(1)=2 (resp. 3, 4): medium (resp. origin, anterior)
!                                point interp.
!                    KWISA(2)=2 (resp. 3): 2D (resp. 3D) model.
!                    KWISA(3)=0 (resp. 1): semi-lag scheme with (resp. without)
!                                          vertical interpolations.
!                    KWISA(4)=0 (resp. 1): linear (resp. cubic) interpolations
!                                          to find trajectory [N.B. KWISA(4)=1
!                                          only valid for 2D model]
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NQLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          KANTW   - 1/0: interpolation/no interpolation required at the
!                    anterior point for momentum equation.
!          KANTT   - 1/0: interpolation/no interpolation required at the
!                    anterior point for temperature equation.
!          KANTV   - 1/0: interpolation/no interpolation required at the
!                    anterior point for continuity equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn.
!          LDQMX   - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Pressure,Q, or passive Variables).
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
!          LDADVL  - Advect cloud liquid water.
!          LDADVI  - Advect cloud ice.
!          LDADVA  - Advect cloud fraction.
!          LDGPO3  - grid-point prognostic ozone (EC)
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the stretching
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
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
!          PVETAF  - Values of ETA at full levels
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
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - W-component of the wind.
!          PX      - 2D quantity to interpolate at the origin or medium point
!                    point in the continuity equation (in the 3D model).
!          PX0     - second 2D quantity to interpolate linearly
!                    in the continuity equation
!                    at the origin point if NVLAG=3.
!          PUSL    - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL    - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PUSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PVSL    - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PTSL    - Quantity to interpolate at the origin or medium point
!                    in the temperature equation.
!          PTSL2   - Second quantity to interpolate at the origin point
!                    (if NTLAG=3) in the temperature equation.
!          PQSL    - Quantity to interpolate at the origin or medium point
!                    in the humidity equation.
!          PLSL    - Quantity to interpolate at the origin or medium point
!                    for cloud liquid water.
!          PISL    - Quantity to interpolate at the origin or medium point
!                    for cloud ice.
!          PASL    - Quantity to interpolate at the origin or medium point
!                    for cloud fraction.
!          PO3SL   - Quantity to interpolate at the origin or medium point
!                    for grid-point prognostic ozone.
!          PSVSL   - Quantity to interpolate at the origin or medium point
!                    in the passive scalars equations.
!          PCSL    - 3D quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PSVDSL  - 3D quantity to interpolate at the origin or medium point
!                    in the vertical divergence equation.
!          PSVDSL2 - Second quantity to interpolate at the origin point
!                    (if NSVDLAG=3) in the vertical divergence equation.
!          PSPDSL  - 3D quantity to interpolate at the origin or medium point
!                    in the pressure departure equation.
!          PSPDSL2 - Second quantity to interpolate at the origin point
!                    (if NSPDLAG=3) in the pressure departure equation.
!          PYSL    - 3D quantity to interpolate at the origin or medium point
!                    in the Y-term.
!          PUSLZ   - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation,
!                    containing the vertical derivative.
!          PVSLZ   - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation,
!                    containing the vertical derivative.
!          PTSLZ   - Quantity to interpolate at the origin or medium point
!                    in the temperature equation,
!                    containing the vertical derivative.
!          PQSLZ   - Quantity to interpolate at the origin or medium point
!                    in the humidity equation,
!                    containing the vertical derivative.
!          PLSLZ   - Quantity to interpolate at the origin or medium point
!                    for cloud liquid water,
!                    containing the vertical derivative.
!          PISLZ   - Quantity to interpolate at the origin or medium point
!                    for cloud ice,
!                    containing the vertical derivative.
!          PASLZ   - Quantity to interpolate at the origin or medium point
!                    for cloud fraction,
!                    containing the vertical derivative.
!          PO3SLZ  - Quantity to interpolate at the origin or medium point
!                    for grid-point prognostic ozone,
!                    containing the vertical derivative.
!          PSVSLZ  - Quantity to interpolate at the origin or medium point
!                    in the passive scalars equations,
!                    containing the vertical derivative.
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.

!        INPUT/OUTPUT:
!          KPTX    - index for locating in array PDUR.

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PWF0    - Interpolated W-wind at the medium point.
!          PDP     - Interpolated 2D term for continuity equation
!                    (origin point).
!          PDP0    - 2D term interpolated liearly for continuity equation
!                    at middle point if NVLAG=1
!                    at origin if NVLAG=3.
!          PUF     - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF     - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PTF     - Interpolated quantity at the origin or medium point
!                    in the temperature equation.
!          PQF     - Interpolated quantity at the origin or medium point
!                    in the humidity equation.
!          PLF     - Interpolated quantity at the origin or medium point
!                    for cloud liquid water.
!          PIF     - Interpolated quantity at the origin or medium point
!                    for cloud ice.
!          PAF     - Interpolated quantity at the origin or medium point
!                    for cloud fraction.
!          PO3F    - Interpolated quantity at the origin or medium point
!                    for grid-point prognostic ozone.
!          PSVF    - Interpolated quantity at the origin or medium point
!                    for passive scalars.
!          PCF     - Interpolated 3D quantity at the origin or medium point
!                    in the continuity equation.
!          PSVDF   - Interpolated 3D quantity at the origin or medium point
!                    in the vertical divergence equation.
!          PSPDF   - Interpolated 3D quantity at the origin or medium point
!                    in the pressure departure equation.
!          PYF     - Interpolated 3D quantity at the origin or medium point
!                    in the Y-term.
!          PUFZ    - Interpolated quantity at the origin or medium point
!                    in the U component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if LDREFF=.T. in 2TL scheme]
!          PVFZ    - Interpolated quantity at the origin or medium point
!                    in the V component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if LDREFF=.T. in 2TL scheme]
!          PTFZ    - Interpolated quantity at the origin or medium point
!                    in the temperature equation,
!                    containing the vertical derivative.
!          PQFZ    - Interpolated quantity at the origin or medium point
!                    in the humidity equation,
!                    containing the vertical derivative.
!          PLFZ    - Interpolated quantity at the origin or medium point
!                    for cloud liquid water,
!                    containing the vertical derivative.
!          PIFZ    - Interpolated quantity at the origin or medium point
!                    for cloud ice,
!                    containing the vertical derivative.
!          PAFZ    - Interpolated quantity at the origin or medium point
!                    for cloud fraction,
!                    containing the vertical derivative.
!          PO3FZ   - Interpolated quantity at the origin or medium point
!                    for grid-point prognostic ozone,
!                    containing the vertical derivative.
!          PSVFZ   - Interpolated quantity at the origin or medium point
!                    for passive scalars,
!                    containing the vertical derivative.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMES, ELARMES and LAINOR.
!        Calls LARCHE, LAITRI, LAITQMH, LAITQM, LAITLI, LASCAW, ELASCAW
!              LAIDDI, LACUDW, ELACUDW, LAICDD, LAICDT, ELARCHE,
!              LAIHVT, LAIHVTQM, LAIHVTQMH.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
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
!        Modified 93-02-15 by K. YESSAD: replacing switch KWIS by KWISA and
!                                      KXLAG.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations
!        Modified 94-09-30 by M. Hortal: Quasi-monotone interpolations
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        Modified JAN 1995 by M. Tolstykh and K. YESSAD:
!               - CUD-5 interpolation for vertical interpolating scheme.
!               - CUD-5 interpolation for liquid water, ice and cloudiness.
!               - CUD-5 interpolation for options NVLAG=3, NWLAG=3, NTLAG=3.
!               - Merge of routines LAICDN and LAICDSW into LAICDD for
!                 horizontal CUD-5 interpolations.
!               - Harmonisation of conventions (notations, numbering of
!                 latitudes) in CUD-5 interpolations with 12 or 32 points
!                 interpolations routines.
!               - Introduction of array PCUDWM for optimisations of CUD-5
!                 meridian derivatives.
!               - Simplification of treatment of NVLAG=2 formulation of
!                 2D shallow-water continuity equation.
!               - Remove of useless quantity KBFLDOP.
!        Modified 95-01-17 by R. Bubnova:
!               - Plane geometry after developments of M. Janousek.
!        Modified by K. YESSAD (AUGUST 1995):
!               - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!               - Second-order decentering in two-time level SL scheme.
!               - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF* Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        Modified 96-06-03 by M. Janousek and R. Bubnova:
!               - non-hydrostatic dynamics and LCORAN option in plane geom.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone
!        Modified 96-04-17 by C. Temperton:
!               - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!        Modified 97-05-14 by C. Temperton:
!               - Options NVLAG=3 and NWLAG=3 added to SWE model
!        Modified 97-05-19 by C. Temperton:
!               - Strange quasi-monotone options removed from SWE model
!               - and add switch for linear/cubic interp. to find trajectory.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      INTEGER KWISA(4)
      INTEGER KXLAG(6)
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
      REAL PCOSCO(KPROMA,KFLEV)
      REAL PSINCO(KPROMA,KFLEV)
      REAL PSINLA(KPROMA,KFLEV)
      REAL PCOPHI(KPROMA,KFLEV)
      REAL PLEV(KPROMA,KFLEV)
      INTEGER KDLX(KFLEV)
      REAL PVETAF(0:KFLEV+1)
      REAL PVETAH(0:KFLEV)
      INTEGER KVAUTF(0:KRLEVX)
      INTEGER KVAUTN(0:KRLEVX)
      REAL PVCUICO(4,0:KFLEV-1)
      INTEGER KINDLAT(KRLATX)
      REAL PDLLAT(KRLATX)
      REAL PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PX(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PX0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PQSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PLSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PISL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PASL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PO3SL(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVSL(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVDSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVDSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSPDSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSPDSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PYSL   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUSLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVSLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PTSLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PQSLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PLSLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PISLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PASLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PO3SLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PSVSLZ(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR  (KASLB1,KFLDN:KFLDX,KBUF)
!     OUTPUT:
      REAL PLON(KPROMA,KFLEV)
      REAL PLAT(KPROMA,KFLEV)
      REAL PO  (KPROMA,KFLEV)
      REAL PQ  (KPROMA,KFLEV)
      REAL PUF0(KPROMA,KFLEV)
      REAL PVF0(KPROMA,KFLEV)
      REAL PWF0(KPROMA,KFLEV)
      REAL PDP (KPROMA,KFLEV)
      REAL PDP0(KPROMA,KFLEV)
      REAL PUF (KPROMA,KFLEV)
      REAL PVF (KPROMA,KFLEV)
      REAL PTF (KPROMA,KFLEV)
      REAL PQF (KPROMA,KFLEV)
      REAL PLF (KPROMA,KFLEV)
      REAL PIF (KPROMA,KFLEV)
      REAL PAF (KPROMA,KFLEV)
      REAL PO3F(KPROMA,KFLEV)
      REAL PSVF(KPROMA,KFLEV,KFPASS)
      REAL PCF (KPROMA,KFLEV)
      REAL PSVDF (KPROMA,KFLEV)
      REAL PSPDF (KPROMA,KFLEV)
      REAL PYF (KPROMA,KFLEV)
      REAL PUFZ(KPROMA,KFLEV)
      REAL PVFZ(KPROMA,KFLEV)
      REAL PTFZ(KPROMA,KFLEV)
      REAL PQFZ(KPROMA,KFLEV)
      REAL PLFZ(KPROMA,KFLEV)
      REAL PIFZ(KPROMA,KFLEV)
      REAL PAFZ(KPROMA,KFLEV)
      REAL PO3FZ(KPROMA,KFLEV)
      REAL PSVFZ(KPROMA,KFLEV,KFPASS)
!     LOCAL:
      REAL ZDLAT(KPROMA,KFLEV)
      REAL ZCLA (KPROMA,KFLEV,2-KCUD:4)
      REAL ZDLO (KPROMA,KFLEV,-3*KCUD:3+3*KCUD)
      REAL ZDX1 (KCUD*KPROMA,KFLEV,-1:3)
      REAL ZDX2 (KCUD*KPROMA,KFLEV,-1:3)
      REAL ZDX3 (KCUD*KPROMA,KFLEV,-1:3)
      REAL ZDX4 (KCUD*KPROMA,KFLEV,-1:3)
      INTEGER IL0  (KPROMA,KFLEV,-3*KCUD:3+3*KCUD)
      INTEGER ILH0 (KPROMA,KFLEV,-3*KCUD:3+3*KCUD)
      INTEGER ILEV (KPROMA,KFLEV)
      REAL ZDVER   (KPROMA,KFLEV)
      REAL ZVINTW  (KPROMA,KFLEV,2:4)
      REAL ZVDERW  (KPROMA,KFLEV,2*KHVI,2*KHVI)
      REAL ZHVW    (KPROMA,KFLEV,4*KHVI)
      REAL ZIL     (KPROMA,KFLEV,4)
      REAL ZUF     (KPROMA,KFLEV)
      REAL ZVF     (KPROMA,KFLEV)
      REAL ZTF     (KPROMA,KFLEV)
      REAL ZSVDF   (KPROMA,KFLEV)
      REAL ZSPDF   (KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IF (KWISA(2).EQ.3) IHOR=1
      IF (KWISA(2).EQ.2) IHOR=0

      IVLAG=KXLAG(1)
      ITLAG=KXLAG(2)
      IF (KWISA(3).EQ.1.AND.KXLAG(3).EQ.1) THEN
        IQLAG=1
      ELSEIF (KWISA(3).EQ.1.AND.KXLAG(3).EQ.2) THEN
        IQLAG=2
      ELSE
        IQLAG=0
      ENDIF
      IWLAG=KXLAG(4)
      IF(LDNHDYN) THEN
        ISVDLAG=KXLAG(5)
        ISPDLAG=KXLAG(6)
      ELSE                 
        ISVDLAG=0
        ISPDLAG=0
      ENDIF                

      IF (KCUD.EQ.1.AND.KWISA(1).EQ.3) THEN
        INCUD=1
      ELSEIF (KCUD.EQ.1.AND.KWISA(1).EQ.4) THEN
        IF (IWLAG.EQ.3.AND.ITLAG.EQ.3.AND.IVLAG.EQ.3) THEN
          INCUD=0
        ELSE
          INCUD=1
        ENDIF
      ELSE
        INCUD=0
      ENDIF

      IF (KWISA(1).EQ.1.AND.KWISA(2).EQ.3) THEN
        IWIS=101
      ELSEIF (KWISA(1).EQ.2.AND.KWISA(2).EQ.3.AND.IVLAG.NE.1.AND.
     &    (ITLAG.EQ.1.OR.IQLAG.EQ.1.OR.IWLAG.EQ.1.OR.
     &     ISVDLAG.EQ.1.OR.ISPDLAG.EQ.1)) THEN
        IWIS=101
      ELSEIF (KWISA(1).EQ.4.AND.KWISA(2).EQ.3.AND.KWISA(3).EQ.0.AND.
     &    (IWLAG.EQ.3.AND.ITLAG.EQ.3.AND.IVLAG.EQ.3)) THEN
        IWIS=101
      ELSEIF (KWISA(1).EQ.2.AND.KWISA(2).EQ.3.AND.IVLAG.EQ.1) THEN
        IWIS=102
      ELSEIF (KWISA(1).EQ.3.AND.KWISA(2).EQ.3.AND.KWISA(3).EQ.0) THEN
        IWIS=103+KHVI
      ELSEIF (KWISA(1).EQ.4.AND.KWISA(2).EQ.3.AND.KWISA(3).EQ.0.AND.
     &    .NOT.(IWLAG.EQ.3.AND.ITLAG.EQ.3.AND.IVLAG.EQ.3)) THEN
        IWIS=103+KHVI
      ELSEIF (KWISA(1).EQ.0) THEN
        IWIS=201
      ELSEIF (KWISA(1).EQ.-1) THEN
        IWIS=202
      ELSEIF ((KWISA(1).EQ.1.OR.KWISA(1).EQ.2.OR.KWISA(1).EQ.3).AND.
     &         KWISA(2).EQ.2) THEN
        IWIS=203
      ELSEIF (KWISA(1).EQ.3.AND.KWISA(2).EQ.3.AND.KWISA(3).EQ.1.AND.
     &         IVLAG.EQ.2) THEN
        IWIS=204
      ELSEIF (KWISA(1).EQ.3.AND.KWISA(2).EQ.3.AND.KWISA(3).EQ.1.AND.
     &         IVLAG.NE.2) THEN
        IWIS=205
      ELSE
        IWIS=-999
        WRITE (KULOUT,*) 'LARCIN: WRONG VALUE FOR IWIS.'
        CALL ABOR1('LARCIN: ABOR1 CALLED')
      ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

      IF (LDPLANE) THEN

        IF (KROT.EQ.1) THEN
          CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,
     &     PGEMU,PGSQM2,PGECLO,PGESLO,
     &     PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
        ENDIF

        IF (INCUD.EQ.0) THEN
          CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX
     &     ,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,KHVI
     &     ,PCOSCO,PSINCO,PLEV
     &     ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &     ,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW,ZIL
     &     )
        ELSE
          CALL ELACUDW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX
     &     ,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR
     &     ,PCOSCO,PSINCO,PLEV
     &     ,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &     ,ZDLAT,ZCLA
     &     ,ZDLO,ZDX1,ZDX2,ZDX3,ZDX4
     &     ,IL0,ILH0,ILEV,ZDVER,ZVINTW)
        ENDIF

      ELSE

        CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV
     &   ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
     &   ,PLOCEN,PMUCEN,PCOLON,PSILON
     &   ,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &   ,KROT,PLON,PLAT,PO,PQ)

        IF (INCUD.EQ.0) THEN
          CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,KHVI
     &     ,P4JP,PIS2,PLSDEPI,PLATI
     &     ,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV
     &     ,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &     ,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW,ZIL)
        ELSE
          CALL LACUDW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR
     &     ,P4JP,PI,PIS2,PLSDEPI,PLATI
     &     ,PLON,PLAT,PLEV
     &     ,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
     &     ,KINDLAT,PDLLAT,KRLATX
     &     ,ZDLAT,ZCLA
     &     ,ZDLO,ZDX1,ZDX2,ZDX3,ZDX4
     &     ,IL0,ILH0,ILEV,ZDVER,ZVINTW)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       3.    MEDIUM POINT INTERPOLATIONS OF WIND
!              FOR COMPUTATION OF MEDIUM POINT.
!              -----------------------------------

      IF (KWISA(1).EQ.1) THEN

!*        3.1  3D MODEL.

        IF (KWISA(2).EQ.3) THEN

!*        3.11 Trilinear interpolations.

          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PURL0,PUF0)
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PVRL0,PVF0)
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PWRL0,PWF0)

        ENDIF

!*        3.2  2D SHALLOW WATER MODEL.

        IF (KWISA(2).EQ.2) THEN

          LLTDLX=.FALSE.
          IF (KWISA(4).EQ.1) THEN

!*          3.21 12 points interpolations.
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PURL0,PUF0)
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PVRL0,PVF0)
          ELSE

!*          3.22 Linear interpolations.
            CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &       ,PURL0,PUF0)
            CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &       ,PVRL0,PVF0)
          ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       4.    MEDIUM POINT INTERPOLATIONS. 3D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.2.AND.KWISA(2).EQ.3) THEN

!*       4.01  Trilinear interpolation for 3D term.
!              4 points interpolation for 2D term.

!        Continuity equation.
        IF (IVLAG.EQ.1) THEN

          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),ILH0(1,1,1)
     &     ,PX,PDP)
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PCSL,PCF)

        ENDIF
!        Temperature equation.
        IF(ITLAG.EQ.1) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PTSL,PTF)
          IF(KWISA(3).EQ.1) THEN
            CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &       ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &       ,PTSLZ,PTFZ)
          ENDIF
        ENDIF
!        Momentum equation.
        IF(IWLAG.EQ.1) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PUSL,PUF)
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PVSL,PVF)
          IF(KWISA(3).EQ.1) THEN
            CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &       ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &       ,PUSLZ,PUFZ)
            CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &       ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &       ,PVSLZ,PVFZ)
          ENDIF
        ENDIF
!        Humidity equation.
        IF(IQLAG.EQ.1) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PQSL,PQF)
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &     ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &     ,PQSLZ,PQFZ)
        ENDIF
        IF (LDNHDYN) THEN
!        Vertical divergence equation.
          IF(ISVDLAG.EQ.1) THEN
            CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &              ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &              ,PSVDSL,PSVDF)
            IF(KWISA(3).EQ.1) THEN
!             CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
!    S              ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
!    1              ,PSVDSLZ,PSVDFZ)
            ENDIF
          ENDIF
!        Pressure departure equation.
          IF(ISPDLAG.EQ.1) THEN
            CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &              ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &              ,PSPDSL,PSPDF)
            IF(KWISA(3).EQ.1) THEN
!             CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
!    S              ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
!    1              ,PSPDSLZ,PSPDFZ)
            ENDIF
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       5.    MEDIUM POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.2.AND.KWISA(2).EQ.2.AND.IVLAG.EQ.1) THEN

        LLTDLX=.FALSE.

!*       5.01  12 points interpolations for semi lagrangian terms
!              in continuity equation (NVLAG=1).
!              (2D shallow water model).

        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &   ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &   ,PCSL,PCF)

      ENDIF

!     ------------------------------------------------------------------

!*       6.    ORIGIN POINT INTERPOLATIONS. 3D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.3.AND.KWISA(2).EQ.3) THEN

        IF (KCUD.EQ.1) THEN

!           Initialisation of indices for array PDUR.

          ILVP2=KFLEV+2
          IPTX=KFLDN
          IDU=IPTX
          IPTX=IPTX+ILVP2
          IDV=IPTX
          IPTX=IPTX+ILVP2
          IDT=IPTX
          IPTX=IPTX+ILVP2
          IDQ=IPTX
          IPTX=IPTX+ILVP2
          IF(LDADVL) THEN
            IDL=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          IF(LDADVI) THEN
            IDI=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          IF(LDADVA) THEN
            IDA=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          IDSP=IPTX
          IPTX=IPTX+1
          IF (IVLAG.EQ.2) THEN
            IDC=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          IF (KFPASS.NE.0) THEN
            IDSV=IPTX
            IPTX=IPTX+ILVP2*KFPASS
          ENDIF
          IF (KWISA(3).EQ.1) THEN
            IF (IWLAG.EQ.2) THEN
              IDUZ=IPTX
              IPTX=IPTX+ILVP2
              IDVZ=IPTX
              IPTX=IPTX+ILVP2
            ENDIF
            IF (ITLAG.EQ.2) THEN
              IDTZ=IPTX
              IPTX=IPTX+ILVP2
            ENDIF
            IF (IQLAG.EQ.2) THEN
              IDQZ=IPTX
              IPTX=IPTX+ILVP2
            ENDIF
            IF(LDADVL) THEN
              IDLZ=IPTX
              IPTX=IPTX+ILVP2
            ENDIF
            IF(LDADVI) THEN
              IDIZ=IPTX
              IPTX=IPTX+ILVP2
            ENDIF
            IF(LDADVA) THEN
              IDAZ=IPTX
              IPTX=IPTX+ILVP2
            ENDIF
            IF (KFPASS.NE.0) THEN
              IDSVZ=IPTX
              IPTX=IPTX+ILVP2*KFPASS
            ENDIF
          ENDIF
          KPTX=IPTX

        ENDIF

!*       6.1   Tridimensional interpolations:
!                 - for the U-wind equation quantity.
!                 - for the V-wind equation quantity.
!                 - for the temperature equation quantity.
!                 - for the humidity equation quantity.
!                 - for the liquid water equation quantity.
!                 - for the ice equation quantity.
!                 - for the cloudiness equation quantity.
!                 - for the prognostic ozone equation quantity.
!                 - for the passive scalar equation quantity
!                 - for the vertical divergence equation quantity
!                 - for the pressure departure equation quantity
!                 - for the Y-term (s.-i. n.-h. iterations) quantity
!              if vertical interpolating scheme.

        IF (KWISA(3).EQ.0) THEN

          IF (KCUD.EQ.1) THEN

!              Momentum equation.
            CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &       ,PUSL,PDUR(1,IDU,1),PUF)
            CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &       ,PVSL,PDUR(1,IDV,1),PVF)
            IF(IWLAG.EQ.3) THEN
!                 Save PUF,PVF in case of refined treatment of
!                 Coriolis term in 2TL scheme:
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PUFZ(JROF,JLEV)=PUF(JROF,JLEV)
                  PVFZ(JROF,JLEV)=PVF(JROF,JLEV)
                ENDDO
              ENDDO
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PUSL2,ZUF)
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PVSL2,ZVF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
                  PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Temperature equation.
            CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &       ,PTSL,PDUR(1,IDT,1),PTF)
            IF(ITLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PTSL2,ZTF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Humidity equation.
            CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &       ,PQSL,PDUR(1,IDQ,1),PQF)
!              Liquid water equation.
            IF(LDADVL) THEN
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PLSL,PDUR(1,IDL,1),PLF)
            ENDIF
!              Ice equation.
            IF(LDADVI) THEN
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PISL,PDUR(1,IDI,1),PIF)
            ENDIF
!              Cloudiness equation.
            IF(LDADVA) THEN
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PASL,PDUR(1,IDA,1),PAF)
            ENDIF
!              Ozone equation.
!                (not yet coded for CUD5).
!              Passive scalar equation.
            DO JVAR=1,KFPASS
              IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
              IFLD=IDSV+(JVAR-1)*(KFLEV+2)
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PSVSL(1,IFLDN,1),PDUR(1,IFLD,1),PSVF(1,1,JVAR))
            ENDDO

          ELSE

!              Momentum equation.
            IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
              CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PUSL,PUF)
              CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PVSL,PVF)
            ELSEIF(LDQMW) THEN
              CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PUSL,PUF)
              CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PVSL,PVF)
            ELSE
              CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PUSL,PUF)
              CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PVSL,PVF)
            ENDIF
            IF(IWLAG.EQ.3) THEN
!                 Save PUF,PVF in case of refined treatment of
!                 Coriolis term in 2TL scheme:
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PUFZ(JROF,JLEV)=PUF(JROF,JLEV)
                  PVFZ(JROF,JLEV)=PVF(JROF,JLEV)
                ENDDO
              ENDDO
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PUSL2,ZUF)
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PVSL2,ZVF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
                  PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Temperature equation.
            IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
              CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PTSL,PTF)
            ELSEIF(LDQMT) THEN
              CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PTSL,PTF)
            ELSE
              CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PTSL,PTF)
            ENDIF
            IF(ITLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PTSL2,ZTF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Humidity equation.
            IF(.NOT.LDQMHQ.AND..NOT.LDQMQ) THEN
              CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PQSL,PQF)
            ELSEIF(LDQMQ) THEN
              CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PQSL,PQF)
            ELSE
              CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &         ,PQSL,PQF)
            ENDIF
!              Liquid water equation.
            IF(LDADVL) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PLSL,PLF)
              ELSEIF(LDQMV) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PLSL,PLF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PLSL,PLF)
              ENDIF
            ENDIF
!              Ice equation.
            IF(LDADVI) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PISL,PIF)
              ELSEIF(LDQMV) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PISL,PIF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PISL,PIF)
              ENDIF
            ENDIF
!              Cloudiness equation.
            IF(LDADVA) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PASL,PAF)
              ELSEIF(LDQMV) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PASL,PAF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PASL,PAF)
              ENDIF
            ENDIF
!              Prognostic ozone equation.
            IF(LDGPO3) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PO3SL,PO3F)
              ELSEIF(LDQMV) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PO3SL,PO3F)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PO3SL,PO3F)
              ENDIF
            ENDIF
!              Passive scalar equation.
            DO JVAR=1,KFPASS
              IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
              IF (LDHVSV) THEN
                IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                  CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &             ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW
     &             ,ZHVW,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
                ELSEIF(LDQMV) THEN
                  CALL LAIHVTQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &             ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW
     &             ,ZHVW,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
                ELSE
                  CALL LAIHVTQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &             ,KFLDN
     &             ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW
     &             ,ZHVW,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
                ENDIF
              ELSE
                IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &             ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &             ,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
                ELSEIF(LDQMV) THEN
                  CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &             ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &             ,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
                ELSE
                  CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &             ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &             ,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
                ENDIF
              ENDIF
            ENDDO
            IF (LDNHDYN) THEN
!              Vertical divergence equation.
              IF(.NOT.LDQMHVD.AND..NOT.LDQMVD) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PSVDSL,PSVDF)
              ELSEIF(LDQMVD) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PSVDSL,PSVDF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PSVDSL,PSVDF)
              ENDIF
              IF(ISVDLAG.EQ.3) THEN
                CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &           ,PSVDSL2,ZSVDF)
                DO JLEV=1,KFLEV
                  DO JROF=KSTART,KPROF
                    PSVDF(JROF,JLEV)=PSVDF(JROF,JLEV)+ZSVDF(JROF,JLEV)
                  ENDDO
                ENDDO
              ENDIF
!              Pressure departure equation.
              IF(.NOT.LDQMHPD.AND..NOT.LDQMPD) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PSPDSL,PSPDF)
              ELSEIF(LDQMPD) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PSPDSL,PSPDF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PSPDSL,PSPDF)
              ENDIF
              IF(ISPDLAG.EQ.3) THEN
                CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &           ,PSPDSL2,ZSPDF)
                DO JLEV=1,KFLEV
                  DO JROF=KSTART,KPROF
                    PSPDF(JROF,JLEV)=PSPDF(JROF,JLEV)+ZSPDF(JROF,JLEV)
                  ENDDO
                ENDDO
              ENDIF
!              Semi-implicit Y-term
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PYSL,PYF)
            ENDIF

          ENDIF

!*       6.2   Tridimensional interpolation
!              for the 3D continuity equation quantity
!              if vertical interpolating scheme.

          IF(IVLAG.EQ.2) THEN

            IF (KCUD.EQ.1) THEN

              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PCSL,PDUR(1,IDC,1),PCF)

            ELSE

              IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PCSL,PCF)
              ELSEIF(LDQMP) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PCSL,PCF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PCSL,PCF)
              ENDIF

            ENDIF

          ENDIF

          IF(IVLAG.EQ.3) THEN

            CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX
     &       ,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &       ,PCSL,PCF)

          ENDIF

!*       6.3   Interpolation for 2D terms of continuity equation
!              if vertical interpolating scheme.

          LLTDLX=.FALSE.
          IF (KCUD.EQ.1) THEN
            CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,ILH0,LLTDLX,KDLX,PCUDWM
     &       ,PX,PDUR(1,IDSP,1),PDP)
            IF(IVLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ILH0(1,1,1)
     &         ,PX0,PDP0)
            ENDIF
          ELSE
            IF(.NOT.LDQMP.AND..NOT.LDQMHP) THEN
              CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX
     &         ,PX,PDP)
            ELSE
              CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX
     &         ,PX,PDP)
            ENDIF
            IF(IVLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ILH0(1,1,1)
     &         ,PX0,PDP0)
            ENDIF
          ENDIF

        ENDIF

        IF (KWISA(3).EQ.1) THEN

!*       6.4   Interpolations if non interpolating vertical scheme:
!                 - for the U-wind equation quantities.
!                 - for the V-wind equation quantities.
!                 - for the temperature equation quantities.
!                 - for the humidity equation quantities.
!                 - for the liquid water equation quantity.
!                 - for the ice equation quantity.
!                 - for the cloudiness equation quantity.
!                 - for the ozone equation quantity.
!                 - for the passive scalar equation quantities.

          IF (KCUD.EQ.1) THEN

!*          CUD interpolations.

            LLTDLX=.FALSE.
!              Momentum equation.
            CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &       ,PUSL,PDUR(1,IDU,1),PUF)
            CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &       ,PVSL,PDUR(1,IDV,1),PVF)
            IF(IWLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PUSL2,ZUF)
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PVSL2,ZVF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
                  PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Temperature equation.
            CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &       ,PTSL,PDUR(1,IDT,1),PTF)
            IF(ITLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PTSL2,ZTF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PTF(JROF,JLEV)=PTF(JROF,JLEV) +ZTF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Humidity equation.
            CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &       ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &       ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &       ,PQSL,PDUR(1,IDQ,1),PQF)
!              Liquid water equation.
            IF(LDADVL) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PLSL,PDUR(1,IDL,1),PLF)
            ENDIF
!              Ice equation.
            IF(LDADVI) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PISL,PDUR(1,IDI,1),PIF)
            ENDIF
!              Cloudiness equation.
            IF(LDADVA) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PASL,PDUR(1,IDA,1),PAF)
            ENDIF
!              Ozone equation.
!                (not yet coded for CUD5).
!              Passive scalars.
            DO JVAR=1,KFPASS
              IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
              IFLD =IDSV +(JVAR-1)*(KFLEV+2)
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PSVSL(1,IFLDN,1),PDUR(1,IFLD,1),PSVF(1,1,JVAR))
            ENDDO

            LLTDLX=.TRUE.
!              Vertical residual advections for momentum equation.
            IF(IWLAG.EQ.2) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PUSLZ,PDUR(1,IDUZ,1),PUFZ)
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PVSLZ,PDUR(1,IDVZ,1),PVFZ)
            ENDIF
            IF(IWLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PUSLZ,PUFZ)
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PVSLZ,PVFZ)
            ENDIF
!              Vertical residual advections for temperature equation.
            IF(ITLAG.EQ.2) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PTSLZ,PDUR(1,IDTZ,1),PTFZ)
            ENDIF
            IF(ITLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PTSLZ,PTFZ)
            ENDIF
!              Vertical residual advections for humidity equation.
            IF(IQLAG.EQ.2) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PQSLZ,PDUR(1,IDQZ,1),PQFZ)
            ENDIF
!              Vertical residual advections for liquid water equation.
            IF(LDADVL) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PLSLZ,PDUR(1,IDLZ,1),PLFZ)
            ENDIF
!              Vertical residual advections for ice equation.
            IF(LDADVI) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PISLZ,PDUR(1,IDIZ,1),PIFZ)
            ENDIF
!              Vertical residual advections for cloudiness equation.
            IF(LDADVA) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PASLZ,PDUR(1,IDAZ,1),PAFZ)
            ENDIF
!              Vertical residual advections for passive scalars equations.
            DO JVAR=1,KFPASS
              IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
              IFLDZ=IDSVZ+(JVAR-1)*(KFLEV+2)
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PSVSLZ(1,IFLDN,1),PDUR(1,IFLDZ,1),PSVFZ(1,1,JVAR))
            ENDDO

          ELSE

!*          12 points interpolations.

            LLTDLX=.FALSE.
!              Momentum equation.
            IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
              CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PUSL,PUF)
              CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PVSL,PVF)
            ELSE
              CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PUSL,PUF)
              CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PVSL,PVF)
            ENDIF
            IF(IWLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PUSL2,ZUF)
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PVSL2,ZVF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
                  PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Temperature equation.
            IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
              CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PTSL,PTF)
            ELSE
              CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PTSL,PTF)
            ENDIF
            IF(ITLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PTSL2,ZTF)
              DO JLEV=1,KFLEV
                DO JROF=KSTART,KPROF
                  PTF(JROF,JLEV)=PTF(JROF,JLEV) +ZTF(JROF,JLEV)
                ENDDO
              ENDDO
            ENDIF
!              Humidity equation.
            IF(.NOT.LDQMHQ.AND..NOT.LDQMQ) THEN
              CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PQSL,PQF)
            ELSE
              CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &         ,PQSL,PQF)
            ENDIF
!              Liquid water equation.
            IF(LDADVL) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PLSL,PLF)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PLSL,PLF)
              ENDIF
            ENDIF
!              Ice equation.
            IF(LDADVI) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PISL,PIF)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PISL,PIF)
              ENDIF
            ENDIF
!              Prognostic ozone equation.
            IF(LDGPO3) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PO3SL,PO3F)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PO3SL,PO3F)
              ENDIF
            ENDIF
!              Cloudiness equation.
            IF(LDADVA) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PASL,PAF)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PASL,PAF)
              ENDIF
            ENDIF
!              Passive scalars.
            DO JVAR=1,KFPASS
              IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
              ENDIF
            ENDDO

            LLTDLX=.TRUE.
!              Vertical residual advections for momentum equation.
            IF(IWLAG.EQ.2) THEN
              IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PUSLZ,PUFZ)
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PVSLZ,PVFZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PUSLZ,PUFZ)
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PVSLZ,PVFZ)
              ENDIF
            ENDIF
            IF(IWLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PUSLZ,PUFZ)
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PVSLZ,PVFZ)
            ENDIF
!              Vertical residual advections for temperature equation.
            IF(ITLAG.EQ.2) THEN
              IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX
     &           ,KDLX,PTSLZ,PTFZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX
     &           ,KDLX,PTSLZ,PTFZ)
              ENDIF
            ENDIF
            IF(ITLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PTSLZ,PTFZ)
            ENDIF
!              Vertical residual advections for humidity equation.
            IF(IQLAG.EQ.2) THEN
              IF(.NOT.LDQMHQ.AND..NOT.LDQMQ) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX
     &           ,KDLX,PQSLZ,PQFZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX
     &           ,KDLX,PQSLZ,PQFZ)
              ENDIF
            ENDIF
!              Vertical residual advections for liquid water equation.
            IF(LDADVL) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PLSLZ,PLFZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PLSLZ,PLFZ)
              ENDIF
            ENDIF
!              Vertical residual advections for ice equation.
            IF(LDADVI) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PISLZ,PIFZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PISLZ,PIFZ)
              ENDIF
            ENDIF
!              Vertical residual advections for cloudiness equation.
            IF(LDADVA) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PASLZ,PAFZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PASLZ,PAFZ)
              ENDIF
            ENDIF
!              Vertical residual advections for prognostic ozone equation.
            IF(LDGPO3) THEN
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PO3SLZ,PO3FZ)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PO3SLZ,PO3FZ)
              ENDIF
            ENDIF
!              Vertical residual advections for passive scalars equations.
            DO JVAR=1,KFPASS
              IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
              IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PSVSLZ(1,IFLDN,1),PSVFZ(1,1,JVAR))
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PSVSLZ(1,IFLDN,1),PSVFZ(1,1,JVAR))
              ENDIF
            ENDDO

          ENDIF

!*       6.5   2D-interpolations for the continuity equation 3D-quantity
!              if vertical non interpolating scheme.

          LLTDLX=.FALSE.
          IF (KCUD.EQ.1) THEN
            IF (IVLAG.EQ.2) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &         ,PCSL,PDUR(1,IDC,1),PCF)
            ELSEIF (IVLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PCSL,PCF)
            ENDIF
          ELSE
            IF (IVLAG.EQ.2) THEN
              IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PCSL,PCF)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &           ,PCSL,PCF)
              ENDIF
            ELSEIF (IVLAG.EQ.3) THEN
              CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &         ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &         ,PCSL,PCF)
            ENDIF
          ENDIF

!*       6.6   2D-interpolation for additional 2D terms of continuity equation
!              if vertical non interpolating scheme.

          IF (IVLAG.NE.2) THEN

            LLTDLX=.FALSE.
            IF (KCUD.EQ.1) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,ILH0,LLTDLX,KDLX,PCUDWM
     &         ,PX,PDUR(1,IDSP,1),PDP)
            ELSE
              IF(.NOT.LDQMP.AND..NOT.LDQMHP) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX
     &           ,PX,PDP)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &           ,KFLDN,KFLDX
     &           ,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX
     &           ,PX,PDP)
              ENDIF
            ENDIF

          ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       7.    ORIGIN POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.3.AND.KWISA(2).EQ.2) THEN

        IF (KCUD.EQ.1) THEN

!           Initialisation of indices for array PDUR.

          ILVP2=1
          IPTX=KFLDN
          IDU=IPTX
          IPTX=IPTX+ILVP2
          IDV=IPTX
          IPTX=IPTX+ILVP2
          IDC=IPTX
          IPTX=IPTX+ILVP2

        ENDIF

!*       7.01 Interpolations for semi lagrangian terms
!              (2D shallow water model).

        LLTDLX=.FALSE.
        IF (KCUD.EQ.1) THEN
          CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &     ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &     ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &     ,PUSL,PDUR(1,IDU,1),PUF)
          CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &     ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &     ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &     ,PVSL,PDUR(1,IDV,1),PVF)
          CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &     ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &     ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &     ,PCSL,PDUR(1,IDC,1),PCF)
        ELSE
          IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PUSL,PUF)
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PVSL,PVF)
          ELSE
            CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PUSL,PUF)
            CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PVSL,PVF)
          ENDIF
          IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PCSL,PCF)
          ELSE
            CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PCSL,PCF)
          ENDIF
        ENDIF

        IF (IWLAG.EQ.3) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PUSL2,ZUF)
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PVSL2,ZVF)
          DO JROF=KSTART,KPROF
            PUF(JROF,1)=PUF(JROF,1)+ZUF(JROF,1)
            PVF(JROF,1)=PVF(JROF,1)+ZVF(JROF,1)
          ENDDO
        ENDIF

        IF (IVLAG.EQ.3) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PX0,ZTF)
          DO JROF=KSTART,KPROF
            PCF(JROF,1)=PCF(JROF,1)+ZTF(JROF,1)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       8.    ANTERIOR POINT INTERPOLATIONS. 3D MODEL.
!              ----------------------------------------

      IF (KWISA(1).EQ.4.AND.KWISA(2).EQ.3) THEN

        IF (KCUD.EQ.1) THEN

!           Initialisation of indices for array PDUR.

          ILVP2=KFLEV+2
          IPTX=KPTX
          IF (KANTW.EQ.1.AND.(IWLAG.EQ.1.OR.IWLAG.EQ.2)) THEN
            IDU=IPTX
            IPTX=IPTX+ILVP2
            IDV=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          IF (KANTT.EQ.1.AND.(ITLAG.EQ.1.OR.ITLAG.EQ.2)) THEN
            IDT=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          IF (KANTV.EQ.1.AND.(IVLAG.EQ.1.OR.IVLAG.EQ.2)) THEN
            IDSP=IPTX
            IPTX=IPTX+1
          ENDIF
          IF (KANTV.EQ.1.AND.(IVLAG.EQ.2)) THEN
            IDC=IPTX
            IPTX=IPTX+ILVP2
          ENDIF
          KPTX=IPTX

        ENDIF

!*       8.1  3D interpolations
!               - for U-wind equation quantity
!               - for V-wind equation quantity
!               - for temperature equation quantity

        IF (KWISA(3).EQ.0) THEN

          IF (KCUD.EQ.1) THEN

!             Momentum equation.
            IF (KANTW.EQ.1.AND.(IWLAG.EQ.1.OR.IWLAG.EQ.2)) THEN
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PUSL,PDUR(1,IDU,1),PUF)
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PVSL,PDUR(1,IDV,1),PVF)
            ELSEIF (KANTW.EQ.1.AND.IWLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PUSL,PUF)
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PVSL,PVF)
            ENDIF
!             Temperature equation.
            IF (KANTT.EQ.1.AND.(ITLAG.EQ.1.OR.ITLAG.EQ.2)) THEN
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PTSL,PDUR(1,IDT,1),PTF)
            ELSEIF (KANTT.EQ.1.AND.ITLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PTSL,PTF)
            ENDIF
!             Continuity equation.
            IF (KANTV.EQ.1.AND.IVLAG.EQ.2) THEN
              CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM
     &         ,PCSL,PDUR(1,IDC,1),PCF)
            ELSEIF (KANTV.EQ.1.AND.IVLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PCSL,PCF)
            ENDIF
            LLTDLX=.FALSE.
            IF (KANTV.EQ.1.AND.(IVLAG.EQ.1.OR.IVLAG.EQ.2)) THEN
              CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &         ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,ILH0,LLTDLX,KDLX,PCUDWM
     &         ,PX,PDUR(1,IDSP,1),PDP)
            ENDIF

          ELSE

!             Momentum equation.
            IF (KANTW.EQ.1.AND.(IWLAG.EQ.1.OR.IWLAG.EQ.2)) THEN
              IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PUSL,PUF)
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PVSL,PVF)
              ELSEIF(LDQMW) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PUSL,PUF)
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PVSL,PVF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PUSL,PUF)
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PVSL,PVF)
              ENDIF
            ELSEIF (KANTW.EQ.1.AND.IWLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PUSL,PUF)
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PVSL,PVF)
            ENDIF
!             Temperature equation.
            IF (KANTT.EQ.1.AND.(ITLAG.EQ.1.OR.ITLAG.EQ.2)) THEN
              IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PTSL,PTF)
              ELSEIF(LDQMT) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PTSL,PTF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PTSL,PTF)
              ENDIF
            ELSEIF (KANTT.EQ.1.AND.ITLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PTSL,PTF)
            ENDIF
!             Continuity equation.
            IF (KANTV.EQ.1.AND.IVLAG.EQ.2) THEN
              IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
                CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PCSL,PCF)
              ELSEIF(LDQMP) THEN
                CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PCSL,PCF)
              ELSE
                CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW
     &           ,PCSL,PCF)
              ENDIF
            ELSEIF (KANTV.EQ.1.AND.IVLAG.EQ.3) THEN
              CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV
     &         ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER
     &         ,PCSL,PCF)
            ENDIF
            LLTDLX=.FALSE.
            IF (KANTV.EQ.1.AND.(IVLAG.EQ.1.OR.IVLAG.EQ.2)) THEN
              IF(.NOT.LDQMP.AND..NOT.LDQMHP) THEN
                CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX
     &           ,PX,PDP)
              ELSE
                CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN
     &           ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX
     &           ,PX,PDP)
              ENDIF
            ENDIF

          ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       9.    ANTERIOR POINT INTERPOLATIONS. 2D MODEL.
!              ----------------------------------------

!C    For two time level scheme if interpolations of t-dt values are needed.
!C    To be coded later.

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LARCIN


