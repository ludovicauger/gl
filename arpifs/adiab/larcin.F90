SUBROUTINE LARCIN(CDCONF,LDFULLIMP &
          &,KASLB1,KPROMA &
          &,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KCUD,KHVI,LDHVSV,LDHVO3,KFPASS,KBUF,KSTABUF,KBUFP &
          &,KVSEPC,KVSEPL,LDFINDVSEP &
          &,KWISA,KXLAG,KROT,LDDAORG,LDPLANE,LDNHDYN &
          &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
          &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD &
          &,LDSLPHY,LDADVO3,LDADVL,LDADVI,LDADVA,LD2TLFF1 &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
          &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,PURL0,PVRL0,PWRL0,PX,PX0 &
          &,PUSL,PVSL,PUSL2,PVSL2,PTSL,PDATSL,PTSL2,PQSL &
          &,PO3SL,PLSL,PISL,PASL,PSVSL,PCSL,PDACSL &
          &,PSVDSL,PSVDSL2,PSPDSL,PSPDSL2,PYSL &
          &,PUSLZ,PVSLZ,PTSLZ,PQSLZ &
          &,PO3SLZ,PLSLZ,PISLZ,PASLZ,PSVSLZ,PDUR &
          &,PUSLP,PVSLP,PTSLP,PQSLP,PO3SLP,PLSLP,PISLP,PASLP &
          &,KPTX &
          &,PLON,PLAT,PO,PQ &
          &,PUF0,PVF0,PWF0,PDP,PDP0 &
          &,PUF,PVF,PTF,PDATF,PQF &
          &,PO3F,PLF,PIF,PAF,PSVF,PCF,PDACF,PSVDF,PSPDF,PYF &
          &,PUFZ,PVFZ,PTFZ,PQFZ &
          &,PO3FZ,PLFZ,PIFZ,PAFZ,PSVFZ &
          &,PUPF,PVPF,PTPF,PQPF,PO3PF,PLPF,PIPF,PAPF,PB1)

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
!          CDCONF    - configuration of work (will be needed for impl. physics)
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
!          KCUD    - switch for CUD interpolation at origin pointS, 1->ON.
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          LDHVSV  - T/F: Hermite cubic/4 points cubic vertical interpolations
!                    for passive scalars.
!          LDHVO3  - T/F: Hermite cubic/4 points cubic vertical interpolations
!                    for thermodynamical ozone.
!          KFPASS  - number of passive scalars.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          KWISA   - array containing switches.
!                    KWISA(1)=1: interpolations for wind to find trajectory.
!                    KWISA(1)=2 (resp. 3): medium (resp. origin) point interp.
!                    KWISA(1)=4: origin point interpolations, U and V only
!                                (used in adjoint of semi-Lagrangian scheme)
!                    KWISA(2)=3          : 3D model.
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
!          LDDAORG - switch: .T. = doubly sp.averaged orography;
!                            .F. = no double sp.averaging of orography.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn.
!          LDQM[X] - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Pressure,Q,passive Variables,
!                    NH variables).
!          LDQMH[X]- Use quasi-monotone interpolation in the horizontal
!                    for field X (Wind,Temp,Pressure,Q,passive Variables,
!                    NH variables).
!          LDSLPHY - split physics in semi lagrangian mode
!          LDADVO3 - Advect thermodynamical ozone.
!          LDADVL  - Advect cloud liquid water.
!          LDADVI  - Advect cloud ice.
!          LDADVA  - Advect cloud fraction.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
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
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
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
!          PVRLEVX - REAL(KRLEVX).
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - W-component of the wind.
!          PX      - 2D quantity to interpolate at the origin or medium point
!                    point in the continuity equation.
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
!          PTSL    - Quantity to interpolate at the origin or medium point
!                    in the temperature equation.
!          PDATSL  - Corrective term to interpolate at the origin point
!                    in T-eqn. with doubly sp.averaged orography.
!          PTSL2   - Second quantity to interpolate at the origin point
!                    (if NTLAG=3) in the temperature equation.
!          PQSL    - Quantity to interpolate at the origin or medium point
!                    in the humidity equation.
!          PO3SL   - Quantity to interpolate at the origin or medium point
!                    for grid-point prognostic ozone.
!          PLSL    - Quantity to interpolate at the origin or medium point
!                    for cloud liquid water.
!          PISL    - Quantity to interpolate at the origin or medium point
!                    for cloud ice.
!          PASL    - Quantity to interpolate at the origin or medium point
!                    for cloud fraction.
!          PSVSL   - Quantity to interpolate at the origin or medium point
!                    in the passive scalars equations.
!          PCSL    - 3D quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PDACSL  - Corrective 3D quantity to interpolate at the origin point
!                    in the continuity eqn. with doubly sp.averaged orography.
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
!          PO3SLZ  - Quantity to interpolate at the origin or medium point
!                    for grid-point prognostic ozone,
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
!          PSVSLZ  - Quantity to interpolate at the origin or medium point
!                    in the passive scalars equations,
!                    containing the vertical derivative.
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.
!          PUSLP   - additional quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PVSLP   - additional quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PTSLP   - additional quantity in T eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PQSLP   - additional quantity in q eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PO3SLP  - additional quantity in ozone eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PLSLP   - additional quantity in ql eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PISLP   - additional quantity in qi eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PASLP   - additional quantity in qa eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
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
!          PDATF   - Interpolated corrective term at the origin point for
!                    doubly sp.averaged orography in T-equation.
!          PQF     - Interpolated quantity at the origin or medium point
!                    in the humidity equation.
!          PO3F    - Interpolated quantity at the origin or medium point
!                    for grid-point prognostic ozone.
!          PLF     - Interpolated quantity at the origin or medium point
!                    for cloud liquid water.
!          PIF     - Interpolated quantity at the origin or medium point
!                    for cloud ice.
!          PAF     - Interpolated quantity at the origin or medium point
!                    for cloud fraction.
!          PSVF    - Interpolated quantity at the origin or medium point
!                    for passive scalars.
!          PCF     - Interpolated 3D quantity at the origin or medium point
!                    in the continuity equation.
!          PDACF   - Interpolated corrective 3D term for continuity equation
!                    with doubly sp.averaged orography (origin point).
!          PSVDF   - Interpolated 3D quantity at the origin or medium point
!                    in the vertical divergence equation.
!          PSPDF   - Interpolated 3D quantity at the origin or medium point
!                    in the pressure departure equation.
!          PYF     - Interpolated 3D quantity at the origin or medium point
!                    in the Y-term.
!          PUFZ    - Interpolated quantity at the origin or medium point
!                    in the U component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PVFZ    - Interpolated quantity at the origin or medium point
!                    in the V component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]
!          PTFZ    - Interpolated quantity at the origin or medium point
!                    in the temperature equation,
!                    containing the vertical derivative.
!          PQFZ    - Interpolated quantity at the origin or medium point
!                    in the humidity equation,
!                    containing the vertical derivative.
!          PO3FZ   - Interpolated quantity at the origin or medium point
!                    for grid-point prognostic ozone,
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
!          PSVFZ   - Interpolated quantity at the origin or medium point
!                    for passive scalars,
!                    containing the vertical derivative.
!          PUPF    - Interpolated quantity at the origin point in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVPF    - Interpolated quantity at the origin point in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTPF    - Interpolated quantity at the origin point in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PQPF    - Interpolated quantity at the origin point in q eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PO3PF   - Interpolated quantity at the origin point in ozone eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PLPF    - Interpolated quantity at the origin point in ql eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PIPF    - Interpolated quantity at the origin point in qi eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PAPF    - Interpolated quantity at the origin point in qa eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PB1     - Semi-Lagrangian Buffer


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
!        Modified 98-01-19 by C. Temperton:
!                 2D (SWE) options removed and transferred to LARCIN2
!        Modified 98-09-01 by N. Wedi:
!                 split physics in semi-lagrangian mode
!        Modified 98-03-20 by K. YESSAD: bug corrections.
!        Modified 98-05-07 by K. YESSAD: adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!               - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!               - complete declaration of dummy arguments.
!               - correction of false comments.
!               - improvement of code readability (indentation and numbering
!                 of comments for ex.).
!        Modified 98-05-27 by E. Holm: 
!               - Changed order of ozone in call and inside routine.
!        Modified 99-11-16 by C. Temperton: added KWISA(2)=4 option.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-09-21 by D.SALMOND: On Demand Semi-Lagrangian Comms
!        Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                           when NVLAG=3.
!        Modified 00-02-11 by C. Temperton: added computation of KVSEP
!        Modified 00-06-15 by C. Temperton: KVSEP -> KVSEPC,KVSEPL.
!                                           (and logic corrected!)
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'krlatx', 'kindlat' and 'pdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!        Modified 99-12-22 by C. Fischer: clean out call to elacudw
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMMP    , ONLY : NASLB1    ,NSLPROCS  ,&
           &NSLMPBUFSZ,NSLRPT    ,NSLSPT    ,NSLSENDPOS,&
           &NSLRECVPOS,NSENDPTR  ,NRECVPTR  ,NSLCOMM   ,&
           &NSLSTA    ,NSLONL    ,NSLOFF
USE YOMCT0   , ONLY : NPROC
USE YOMSC2   , ONLY : NSLWIDE   ,NFLDSLB1
USE PTRSLB1  , ONLY : RPARSL1   ,MSLB1UR0, MSLB1WR0
USE YOMDIM   , ONLY : NFLEVG
USE YOMMASK  , ONLY : LSLONDEM,  NFIXSFLD, LSLONDEM_ACTIVE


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
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(INOUT) ::  KVSEPC
INTEGER_M,INTENT(INOUT) ::  KVSEPL
LOGICAL,INTENT(IN) ::  LDFINDVSEP
INTEGER_M,INTENT(IN) ::  KWISA(4)
INTEGER_M,INTENT(IN) ::  KXLAG(6)
INTEGER_M,INTENT(IN) ::  KROT
LOGICAL,INTENT(IN) ::  LDDAORG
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
REAL_B,INTENT(IN) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLEV(KPROMA,KFLEV)
INTEGER_M,INTENT(IN) ::  KDLX(KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDATSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3SL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PISL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PASL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVSL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDACSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PYSL   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQSLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3SLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLSLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PISLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PASLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVSLZ(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDUR  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3SLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PISLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PASLP(KASLB1,KFLDN:KFLDX,KBUF)
!     INPUT/OUTPUT:
INTEGER_M,INTENT(INOUT) ::  KPTX
!     OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PWF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDATF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3F(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PIF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PAF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSVF(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(OUT) ::  PCF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDACF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSVDF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSPDF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PYF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3FZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PIFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PAFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSVFZ(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(OUT) ::  PUPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3PF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PIPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PAPF (KPROMA,KFLEV)
REAL_B             ::  PB1 (KASLB1 )
!     LOCAL:
REAL_B :: ZDLAT(KPROMA,KFLEV)
REAL_B :: ZCLA (KPROMA,KFLEV,2-KCUD:4)
REAL_B :: ZDLO (KPROMA,KFLEV,-3*KCUD:3+3*KCUD)
REAL_B :: ZDX1 (KCUD*KPROMA,KFLEV,-1:3)
REAL_B :: ZDX2 (KCUD*KPROMA,KFLEV,-1:3)
REAL_B :: ZDX3 (KCUD*KPROMA,KFLEV,-1:3)
REAL_B :: ZDX4 (KCUD*KPROMA,KFLEV,-1:3)
INTEGER_M :: IL0  (KPROMA,KFLEV,-3*KCUD:3+3*KCUD)
INTEGER_M :: ILH0 (KPROMA,KFLEV,-3*KCUD:3+3*KCUD)
INTEGER_M :: ILEV (KPROMA,KFLEV)
INTEGER_M :: ISEP (KPROMA)
REAL_B :: ZDVER   (KPROMA,KFLEV)
REAL_B :: ZVINTW  (KPROMA,KFLEV,2:4)
REAL_B :: ZVDERW  (KPROMA,KFLEV,2*KHVI,2*KHVI)
REAL_B :: ZHVW    (KPROMA,KFLEV,4*KHVI)
REAL_B :: ZUF     (KPROMA,KFLEV)
REAL_B :: ZVF     (KPROMA,KFLEV)
REAL_B :: ZTF     (KPROMA,KFLEV)
REAL_B :: ZSVDF   (KPROMA,KFLEV)
REAL_B :: ZSPDF   (KPROMA,KFLEV)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IDA, IDAZ, IDC, IDI, IDIZ, IDL, IDLZ, IDQ,&
             &IDQZ, IDSP, IDSV, IDSVZ, IDT, IDTZ, IDU, &
             &IDUR, IDUZ, IDV, IDVR, IDVZ, IFLD, IFLDN, &
             &IFLDZ, IHOR, ILVP2, INCUD, IPTX, IQLAG, ISPDLAG, &
             &ISVDLAG, ITLAG, IVLAG, IWIS, IWLAG, JLEV, &
             &JROF, JVAR, IMINSEP, IVSEP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTDLX, LLVENIN, LLDONE


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IHOR=1


! * SLI/SLNI:
IF (KWISA(3) == 0) THEN
  LLVENIN=.FALSE.
ELSEIF (KWISA(3) == 1) THEN
  LLVENIN=.TRUE.
ELSE
  CALL ABOR1('LARCIN: WRONG VALUE FOR KWISA(3)')
ENDIF

! * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IF (LLVENIN.AND.KXLAG(3) == 1) THEN
  IQLAG=1
ELSEIF (LLVENIN.AND.KXLAG(3) == 2) THEN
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

! * CUD-5 interpolations required (1) or not (0).
IF (KCUD == 1.AND.KWISA(1) == 3) THEN
  INCUD=1
ELSE
  INCUD=0
ENDIF

! * Input variable IWIS for LASCAW and LACUDW.
IF (KWISA(1) == 1) THEN
! * trajectory research.
  IWIS=101
ELSEIF (KWISA(1) == 2) THEN
! * medium point interpolations.
  IF (IVLAG /= 1.AND.&
   &(ITLAG == 1.OR.IQLAG == 1.OR.IWLAG == 1.OR.&
   &ISVDLAG == 1.OR.ISPDLAG == 1)) THEN
    IWIS=101
  ELSEIF (IVLAG == 1) THEN
    IWIS=102
  ENDIF
ELSEIF (KWISA(1) == 3) THEN
! * origin point interpolations.
  IF (LLVENIN.AND.IVLAG == 2) THEN
    IWIS=204
  ELSEIF (LLVENIN.AND.IVLAG /= 2) THEN
    IWIS=205
  ELSE
    IWIS=103+KHVI
  ENDIF
ELSEIF (KWISA(1) == 4) THEN
  IWIS=103
ELSE
  IWIS=-999
  CALL ABOR1('LARCIN: WRONG VALUE FOR IWIS')
ENDIF

IF(LDFULLIMP)THEN
  IF(IWLAG /=4 .OR.ITLAG /=4 .OR.IVLAG /=4 ) THEN
  CALL ABOR1('LARCIN: WRONG VALUE for IWLAG with LDFULLIMP')
  ENDIF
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

  IF (KROT == 1) THEN
    CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
     &PGEMU,PGSQM2,PGECLO,PGESLO,&
     &PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
  ENDIF

  IF (INCUD == 0) THEN
    CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,KHVI &
     &,PCOSCO,PSINCO,PLEV &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
     &,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW)
  ELSE
    CALL ABOR1('LARCIN: ELACUDW NOT YET CODED ')
  ENDIF

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,KROT,PLON,PLAT,PO,PQ)

  IF (INCUD == 0) THEN
    CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,KHVI &
     &,P4JP,PIS2,PLSDEPI,PLATI &
     &,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
     &,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW)
  ELSE
    CALL LACUDW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR &
     &,P4JP,PI,PIS2,PLSDEPI,PLATI &
     &,PLON,PLAT,PLEV &
     &,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,ZDLAT,ZCLA &
     &,ZDLO,ZDX1,ZDX2,ZDX3,ZDX4 &
     &,IL0,ILH0,ILEV,ZDVER,ZVINTW)
  ENDIF

ENDIF

IF (LDFINDVSEP) THEN

  IVSEP=KVSEPC-1
  LLDONE=.FALSE.
  DO WHILE (.NOT.LLDONE)
    IVSEP=IVSEP+1
    DO JROF=KSTART,KPROF
      ISEP(JROF)=ILEV(JROF,IVSEP+1)-ILEV(JROF,1)
    ENDDO
    DO JLEV=2,KFLEV-IVSEP
      DO JROF=KSTART,KPROF
        ISEP(JROF)=MIN(ISEP(JROF),(ILEV(JROF,JLEV+IVSEP)-ILEV(JROF,JLEV)))
      ENDDO
    ENDDO
    IMINSEP=KFLEV
    DO JROF=KSTART,KPROF
      IMINSEP=MIN(IMINSEP,ISEP(JROF))
    ENDDO
    LLDONE = IMINSEP >= 4 .OR. IVSEP == KFLEV-1
  ENDDO
  IF (IMINSEP < 4) THEN
    CALL ABOR1('LARCIN: UNABLE TO COMPUTE NVSEPC')
  ENDIF
  KVSEPC=MAX(KVSEPC,IVSEP)

  IVSEP=KVSEPL-1
  LLDONE=.FALSE.
  DO WHILE (.NOT.LLDONE)
    IVSEP=IVSEP+1
    DO JROF=KSTART,KPROF
      ISEP(JROF)=ILEV(JROF,IVSEP+1)-ILEV(JROF,1)
    ENDDO
    DO JLEV=2,KFLEV-IVSEP
      DO JROF=KSTART,KPROF
        ISEP(JROF)=MIN(ISEP(JROF),(ILEV(JROF,JLEV+IVSEP)-ILEV(JROF,JLEV)))
      ENDDO
    ENDDO
    IMINSEP=KFLEV
    DO JROF=KSTART,KPROF
      IMINSEP=MIN(IMINSEP,ISEP(JROF))
    ENDDO
    LLDONE = IMINSEP >= 2 .OR. IVSEP == KFLEV-1
  ENDDO
  IF (IMINSEP < 2) THEN
    CALL ABOR1('LARCIN: UNABLE TO COMPUTE NVSEPL')
  ENDIF
  KVSEPL=MAX(KVSEPL,IVSEP)

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------

IF (KWISA(1) == 1) THEN

!*      Trilinear interpolations.

  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
   &,PURL0,PUF0)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
   &,PVRL0,PVF0)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
   &,PWRL0,PWF0)


ENDIF

!     ------------------------------------------------------------------

!*       4.    MEDIUM POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA(1) == 2) THEN

!*      Trilinear interpolation for 3D term.
!       4 points interpolation for 2D term.

! * Continuity equation.
  IF (IVLAG == 1) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,PCSL,PCF)
  ENDIF
! * Momentum equation.
  IF(IWLAG == 1) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,PUSL,PUF)
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,PVSL,PVF)
    IF(LLVENIN) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
       &,PUSLZ,PUFZ)
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
       &,PVSLZ,PVFZ)
    ENDIF
  ENDIF
! * Temperature equation.
  IF(ITLAG == 1) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,PTSL,PTF)
    IF(LLVENIN) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
       &,PTSLZ,PTFZ)
    ENDIF
  ENDIF
! * Humidity equation.
  IF(IQLAG == 1) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,PQSL,PQF)
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,PQSLZ,PQFZ)
  ENDIF
! * Additional NH variables equations.
  IF (LDNHDYN) THEN
!   * Vertical divergence equation.
    IF(ISVDLAG == 1) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
       &,PSVDSL,PSVDF)
      IF(LLVENIN) THEN
!       (not yet coded, dummy PSVDSLZ,PSVDFZ not yet provided)
!       CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
!        &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!        &,PSVDSLZ,PSVDFZ)
      ENDIF
    ENDIF
!   * Pressure departure equation.
    IF(ISPDLAG == 1) THEN
      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
       &,PSPDSL,PSPDF)
      IF(LLVENIN) THEN
!       (not yet coded, dummy PSPDSLZ,PSPDFZ not yet provided)
!       CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
!        &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!        &,PSPDSLZ,PSPDFZ)
      ENDIF
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA(1) == 3) THEN


     IF (NPROC > 1 .AND. LSLONDEM_ACTIVE) THEN

!      CALL GSTATS(8,2)
!      CALL GSTATS(89,0)

       CALL SLCOMM2(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,&
        &NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,&
        &NFLDSLB1,PB1)

!      CALL GSTATS(89,1)
!      CALL GSTATS(8,3)

       CALL SLEXTPOL2(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,&
        &NFLDSLB1,PB1,RPARSL1)

     ENDIF


  IF (KCUD == 1) THEN

!         5.0   Initialisation of indices for array PDUR.

    ILVP2=KFLEV+2
    IPTX=KFLDN
    IF (LD2TLFF1) THEN
      IDUR=IPTX
      IPTX=IPTX+ILVP2
      IDVR=IPTX
      IPTX=IPTX+ILVP2
    ENDIF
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
    IF (IVLAG == 2) THEN
      IDC=IPTX
      IPTX=IPTX+ILVP2
    ENDIF
    IF (KFPASS /= 0) THEN
      IDSV=IPTX
      IPTX=IPTX+ILVP2*KFPASS
    ENDIF
    IF (LLVENIN) THEN
      IF (IWLAG == 2) THEN
        IDUZ=IPTX
        IPTX=IPTX+ILVP2
        IDVZ=IPTX
        IPTX=IPTX+ILVP2
      ENDIF
      IF (ITLAG == 2) THEN
        IDTZ=IPTX
        IPTX=IPTX+ILVP2
      ENDIF
      IF (IQLAG == 2) THEN
        IDQZ=IPTX
        IPTX=IPTX+ILVP2
      ENDIF
!     (not yet coded for ozone: index IDO3Z)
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
      IF (KFPASS /= 0) THEN
        IDSVZ=IPTX
        IPTX=IPTX+ILVP2*KFPASS
      ENDIF
!     (not yet coded for NH variables: indices IDSVDZ, IDSPDZ)
    ENDIF
    KPTX=IPTX

  ENDIF

  IF (.NOT.LLVENIN) THEN

!         5.1   Vertical interpolating scheme.

!*        5.1.1 Tridimensional interpolations:
!                 - for the U-wind equation quantity.
!                 - for the V-wind equation quantity.
!                 - for the temperature equation quantity.
!                 - for corrective quantity in T-equn. 
!                   if doubly sp.averaged orography.
!                 - for the humidity equation quantity.
!                 - for the liquid water equation quantity.
!                 - for the ice equation quantity.
!                 - for the cloudiness equation quantity.
!                 - for the prognostic ozone equation quantity.
!                 - for the passive scalar equation quantity
!                 - for the vertical divergence equation quantity
!                 - for the pressure departure equation quantity
!                 - for the Y-term (s.-i. n.-h. iterations) quantity
!                   if vertical interpolating scheme.

    IF (KCUD == 1) THEN

!     * Momentum equation.
      CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
       &,PUSL,PDUR(1,IDU,1),PUF)
      CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
       &,PVSL,PDUR(1,IDV,1),PVF)
      IF(IWLAG == 3) THEN
        IF (LD2TLFF1) THEN
!         Interpolate U, V at the origin point and use PUFZ, PVFZ
!         to store the interpolated quantities.
          CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
           &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
           &,PURL0,PDUR(1,IDUR,1),PUFZ)
          CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
           &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
           &,PVRL0,PDUR(1,IDVR,1),PVFZ)
        ELSE
!         Save PUF,PVF in case of refined treatment of
!         Coriolis term and lagged physics in 2TL scheme:
          PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
          PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
        ENDIF
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PUSL2,ZUF)
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PVSL2,ZVF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
            PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
          ENDDO
        ENDDO
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PUSLP,PUPF)              
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PVSLP,PVPF) 
        ENDIF
      ENDIF
!     * Temperature equation.
      CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
       &,PTSL,PDUR(1,IDT,1),PTF)
      IF(ITLAG == 3) THEN
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PTSL2,ZTF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
          ENDDO
        ENDDO
        IF (LDDAORG) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PDATSL,PDATF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PTSLP,PTPF)
        ENDIF
      ENDIF
!     * Humidity equation.
      CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
       &,PQSL,PDUR(1,IDQ,1),PQF)
      IF(LDSLPHY) THEN
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PQSLP,PQPF)
      ENDIF
!     * Ozone equation.
!       (not yet coded for CUD5).
!     * Liquid water equation.
      IF(LDADVL) THEN
        CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
         &,PLSL,PDUR(1,IDL,1),PLF)
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PLSLP,PLPF)
        ENDIF
      ENDIF
!     * Ice equation.
      IF(LDADVI) THEN
        CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
         &,PISL,PDUR(1,IDI,1),PIF)
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PISLP,PIPF)
        ENDIF
      ENDIF
!     * Cloudiness equation.
      IF(LDADVA) THEN
        CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
         &,PASL,PDUR(1,IDA,1),PAF)
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PASLP,PAPF)
        ENDIF
      ENDIF
!     * Passive scalar equation.
      DO JVAR=1,KFPASS
        IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
        IFLD=IDSV+(JVAR-1)*(KFLEV+2)
        CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
         &,PSVSL(1,IFLDN,1),PDUR(1,IFLD,1),PSVF(1,1,JVAR))
      ENDDO
!     * NH variables equations.
!       (not yet coded for CUD5).

    ELSE ! KCUD /= 1

!     * Momentum equation.
      IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PUSL,PUF)
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PVSL,PVF)
      ELSEIF(LDQMW) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PUSL,PUF)
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PVSL,PVF)
      ELSE
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PUSL,PUF)
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PVSL,PVF)
      ENDIF
      IF(IWLAG == 3.OR.IWLAG == 4) THEN
        IF (LD2TLFF1) THEN
!         Interpolate U, V at the origin point and use PUFZ, PVFZ
!         to store the interpolated quantities.
          IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
            CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PURL0,PUFZ)
            CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PVRL0,PVFZ)
          ELSEIF(LDQMW) THEN
            CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PURL0,PUFZ)
            CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PVRL0,PVFZ)
          ELSE
            CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PURL0,PUFZ)
            CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PVRL0,PVFZ)
          ENDIF
        ELSE
!         Save PUF,PVF in case of refined treatment of
!         Coriolis term and lagged physics in 2TL scheme:
          PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
          PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF(IWLAG == 3) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PUSL2,ZUF)
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PVSL2,ZVF)
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
              PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PUSLP,PUPF)              
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PVSLP,PVPF) 
        ENDIF
      ENDIF
!     * Temperature equation.
      IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PTSL,PTF)
      ELSEIF(LDQMT) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PTSL,PTF)
      ELSE
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PTSL,PTF)
      ENDIF
      IF(ITLAG == 3) THEN
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PTSL2,ZTF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
          ENDDO
        ENDDO
        IF (LDDAORG) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PDATSL,PDATF)
        ENDIF
      ENDIF
      IF(ITLAG == 3 .OR. ITLAG == 4) THEN
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PTSLP,PTPF)
        ENDIF
      ENDIF
!     * Humidity equation.
      IF(.NOT.LDQMHQ.AND..NOT.LDQMQ) THEN
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PQSL,PQF)
      ELSEIF(LDQMQ) THEN
        CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PQSL,PQF)
      ELSE
        CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
         &,PQSL,PQF)
      ENDIF
      IF(LDSLPHY) THEN
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PQSLP,PQPF)
      ENDIF
!     * Prognostic ozone equation.
      IF(LDADVO3) THEN
        IF (LDHVO3) THEN
          IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
            CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW &
             &,ZHVW,PO3SL,PO3F)
          ELSEIF(LDQMV) THEN
            CALL LAIHVTQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW &
             &,ZHVW,PO3SL,PO3F)
          ELSE
            CALL LAIHVTQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
             &,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW &
             &,ZHVW,PO3SL,PO3F)
          ENDIF
        ELSE
          IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
            CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PO3SL,PO3F)
          ELSEIF(LDQMV) THEN
            CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PO3SL,PO3F)
          ELSE
            CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PO3SL,PO3F)
          ENDIF
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PO3SLP,PO3PF)
        ENDIF
      ENDIF
!     * Liquid water equation.
      IF(LDADVL) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PLSL,PLF)
        ELSEIF(LDQMV) THEN
          CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PLSL,PLF)
        ELSE
          CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PLSL,PLF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PLSLP,PLPF)
        ENDIF
      ENDIF
!     * Ice equation.
      IF(LDADVI) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PISL,PIF)
        ELSEIF(LDQMV) THEN
          CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PISL,PIF)
        ELSE
          CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PISL,PIF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PISLP,PIPF)
        ENDIF
      ENDIF
!     * Cloudiness equation.
      IF(LDADVA) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PASL,PAF)
        ELSEIF(LDQMV) THEN
          CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PASL,PAF)
        ELSE
          CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PASL,PAF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PASLP,PAPF)
        ENDIF
      ENDIF
!     * Passive scalar equation.
      DO JVAR=1,KFPASS
       IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
        IF (LDHVSV) THEN
          IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
            CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW &
             &,ZHVW,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
          ELSEIF(LDQMV) THEN
            CALL LAIHVTQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW &
             &,ZHVW,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
          ELSE
            CALL LAIHVTQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
             &,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVDERW &
             &,ZHVW,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
          ENDIF
        ELSE
          IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
            CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
          ELSEIF(LDQMV) THEN
            CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
          ELSE
            CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
             &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
             &,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
          ENDIF
        ENDIF
      ENDDO
!     * Additional NH variables equations.
      IF (LDNHDYN) THEN
!       * Vertical divergence equation.
        IF(.NOT.LDQMHVD.AND..NOT.LDQMVD) THEN
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PSVDSL,PSVDF)
        ELSEIF(LDQMVD) THEN
          CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PSVDSL,PSVDF)
        ELSE
          CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PSVDSL,PSVDF)
        ENDIF
        IF(ISVDLAG == 3) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PSVDSL2,ZSVDF)
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PSVDF(JROF,JLEV)=PSVDF(JROF,JLEV)+ZSVDF(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF
!       * Pressure departure equation.
        IF(.NOT.LDQMHPD.AND..NOT.LDQMPD) THEN
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PSPDSL,PSPDF)
        ELSEIF(LDQMPD) THEN
          CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PSPDSL,PSPDF)
        ELSE
          CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PSPDSL,PSPDF)
        ENDIF
        IF(ISPDLAG == 3) THEN
          CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
           &,PSPDSL2,ZSPDF)
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PSPDF(JROF,JLEV)=PSPDF(JROF,JLEV)+ZSPDF(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF
!       * Semi-implicit Y-term.
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PYSL,PYF)
      ENDIF

    ENDIF

!*        5.1.2 Tridimensional interpolation
!               for the 3D continuity equation quantity
!               if vertical interpolating scheme.

    IF(IVLAG == 2) THEN

      IF (KCUD == 1) THEN

        CALL LAICDT(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,ZVINTW,PCUDWM &
         &,PCSL,PDUR(1,IDC,1),PCF)

      ELSE

        IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
          CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PCSL,PCF)
        ELSEIF(LDQMP) THEN
          CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PCSL,PCF)
        ELSE
          CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
           &,PCSL,PCF)
        ENDIF

      ENDIF

    ENDIF

    IF(IVLAG == 3) THEN

      CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
       &,PCSL,PCF)
      IF (LDDAORG) THEN
        CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
         &,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
         &,PDACSL,PDACF)
      ENDIF

    ENDIF

    IF(IVLAG == 4) THEN

      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
       &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
       &,PCSL,PCF)

    ENDIF


!*        5.1.3 Interpolation for 2D terms of continuity equation
!               if vertical interpolating scheme.

    LLTDLX=.FALSE.
    IF (KCUD == 1) THEN
      CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,ILH0,LLTDLX,KDLX,PCUDWM &
       &,PX,PDUR(1,IDSP,1),PDP)
    ELSE
      IF(.NOT.LDQMP.AND..NOT.LDQMHP) THEN
        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX &
         &,PX,PDP)
      ELSE
        CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX &
         &,PX,PDP)
      ENDIF
    ENDIF

  ENDIF

  IF (LLVENIN) THEN

!         5.2   Vertical non interpolating scheme.

!*        5.2.1 Interpolations if non interpolating vertical scheme:
!                 - for the U-wind equation quantities.
!                 - for the V-wind equation quantities.
!                 - for the temperature equation quantities.
!                 - for the humidity equation quantities.
!                 - for the liquid water equation quantity.
!                 - for the ice equation quantity.
!                 - for the cloudiness equation quantity.
!                 - for the ozone equation quantity.
!                 - for the passive scalar equation quantities.

    IF (KCUD == 1) THEN

!*          CUD interpolations.

      LLTDLX=.FALSE.
!     * Momentum equation.
      CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
       &,PUSL,PDUR(1,IDU,1),PUF)
      CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
       &,PVSL,PDUR(1,IDV,1),PVF)
      IF(IWLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PUSL2,ZUF)
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PVSL2,ZVF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
            PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
          ENDDO
        ENDDO
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PUSLP,PUPF)              
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PVSLP,PVPF) 
        ENDIF
      ENDIF
!     * Temperature equation.
      CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
       &,PTSL,PDUR(1,IDT,1),PTF)
      IF(ITLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PTSL2,ZTF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PTF(JROF,JLEV)=PTF(JROF,JLEV) +ZTF(JROF,JLEV)
          ENDDO
        ENDDO
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PTSLP,PTPF) 
        ENDIF
      ENDIF
!     * Humidity equation.
      CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
       &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
       &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
       &,PQSL,PDUR(1,IDQ,1),PQF)
      IF(LDSLPHY) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PQSLP,PQPF)
      ENDIF
!     * Ozone equation.
!       (not yet coded for CUD5).
!     * Liquid water equation.
      IF(LDADVL) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PLSL,PDUR(1,IDL,1),PLF)
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PLSLP,PLPF)
        ENDIF
      ENDIF
!     * Ice equation.
      IF(LDADVI) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PISL,PDUR(1,IDI,1),PIF)
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PISLP,PIPF)
        ENDIF
      ENDIF
!     * Cloudiness equation.
      IF(LDADVA) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PASL,PDUR(1,IDA,1),PAF)
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PASLP,PAPF)
        ENDIF
      ENDIF
!     * Passive scalars.
      DO JVAR=1,KFPASS
        IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
        IFLD =IDSV +(JVAR-1)*(KFLEV+2)
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PSVSL(1,IFLDN,1),PDUR(1,IFLD,1),PSVF(1,1,JVAR))
      ENDDO
!     * Additional NH variables equations.
!       (not yet coded for CUD5).
!       (not yet coded for SLNI scheme).

      LLTDLX=.TRUE.
!     * Vertical residual advections for momentum equation.
      IF(IWLAG == 2) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PUSLZ,PDUR(1,IDUZ,1),PUFZ)
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PVSLZ,PDUR(1,IDVZ,1),PVFZ)
      ENDIF
      IF(IWLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PUSLZ,PUFZ)
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PVSLZ,PVFZ)
      ENDIF
!     * Vertical residual advections for temperature equation.
      IF(ITLAG == 2) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PTSLZ,PDUR(1,IDTZ,1),PTFZ)
      ENDIF
      IF(ITLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PTSLZ,PTFZ)
      ENDIF
!     * Vertical residual advections for humidity equation.
      IF(IQLAG == 2) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PQSLZ,PDUR(1,IDQZ,1),PQFZ)
      ENDIF
!     * Vertical residual advections for ozone equation.
!       (not yet coded for CUD5).

!     * Vertical residual advections for liquid water equation.
      IF(LDADVL) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PLSLZ,PDUR(1,IDLZ,1),PLFZ)
      ENDIF
!     * Vertical residual advections for ice equation.
      IF(LDADVI) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PISLZ,PDUR(1,IDIZ,1),PIFZ)
      ENDIF
!     * Vertical residual advections for cloudiness equation.
      IF(LDADVA) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PASLZ,PDUR(1,IDAZ,1),PAFZ)
      ENDIF
!     * Vertical residual advections for passive scalars equations.
      DO JVAR=1,KFPASS
        IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
        IFLDZ=IDSVZ+(JVAR-1)*(KFLEV+2)
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PSVSLZ(1,IFLDN,1),PDUR(1,IFLDZ,1),PSVFZ(1,1,JVAR))
      ENDDO
!     * Vertical residual advections for additional NH variables eqns.
!       (not yet coded for CUD5).
!       (not yet coded for SLNI scheme).

    ELSE ! KCUD \= 1

!*          12 points interpolations.

      LLTDLX=.FALSE.
!     * Momentum equation.
      IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PUSL,PUF)
        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PVSL,PVF)
      ELSE
        CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PUSL,PUF)
        CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PVSL,PVF)
      ENDIF
      IF(IWLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PUSL2,ZUF)
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PVSL2,ZVF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
            PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
          ENDDO
        ENDDO
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PUSLP,PUPF)              
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PVSLP,PVPF) 
        ENDIF
      ENDIF
!     * Temperature equation.
      IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PTSL,PTF)
      ELSE
        CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PTSL,PTF)
      ENDIF
      IF(ITLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PTSL2,ZTF)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PTF(JROF,JLEV)=PTF(JROF,JLEV) +ZTF(JROF,JLEV)
          ENDDO
        ENDDO
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PTSLP,PTPF) 
        ENDIF
      ENDIF
!     * Humidity equation.
      IF(.NOT.LDQMHQ.AND..NOT.LDQMQ) THEN
        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PQSL,PQF)
      ELSE
        CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
         &,PQSL,PQF)
      ENDIF
      IF(LDSLPHY) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PQSLP,PQPF)
      ENDIF
!     * Prognostic ozone equation.
      IF(LDADVO3) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PO3SL,PO3F)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PO3SL,PO3F)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PO3SLP,PO3PF)
        ENDIF
      ENDIF
!     * Liquid water equation.
      IF(LDADVL) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PLSL,PLF)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PLSL,PLF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PLSLP,PLPF)
        ENDIF
      ENDIF
!     * Ice equation.
      IF(LDADVI) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PISL,PIF)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PISL,PIF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PISLP,PIPF)
        ENDIF
      ENDIF
!     * Cloudiness equation.
      IF(LDADVA) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PASL,PAF)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PASL,PAF)
        ENDIF
        IF(LDSLPHY) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
           &,PASLP,PAPF)
        ENDIF
      ENDIF
!     * Passive scalars.
      DO JVAR=1,KFPASS
        IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PSVSL(1,IFLDN,1),PSVF(1,1,JVAR))
        ENDIF
      ENDDO
!     * Additional NH variables equations.
!       (not yet coded for SLNI scheme).

      LLTDLX=.TRUE.
!     * Vertical residual advections for momentum equation.
      IF(IWLAG == 2) THEN
        IF(.NOT.LDQMHW.AND..NOT.LDQMW) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PUSLZ,PUFZ)
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PVSLZ,PVFZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PUSLZ,PUFZ)
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PVSLZ,PVFZ)
        ENDIF
      ENDIF
      IF(IWLAG == 3.OR.IWLAG == 4) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PUSLZ,PUFZ)
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PVSLZ,PVFZ)
      ENDIF
!     * Vertical residual advections for temperature equation.
      IF(ITLAG == 2) THEN
        IF(.NOT.LDQMHT.AND..NOT.LDQMT) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX &
           &,KDLX,PTSLZ,PTFZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX &
           &,KDLX,PTSLZ,PTFZ)
        ENDIF
      ENDIF
      IF(ITLAG == 3.OR.ITLAG == 4) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PTSLZ,PTFZ)
      ENDIF
!     * Vertical residual advections for humidity equation.
      IF(IQLAG == 2) THEN
        IF(.NOT.LDQMHQ.AND..NOT.LDQMQ) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX &
           &,KDLX,PQSLZ,PQFZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX &
           &,KDLX,PQSLZ,PQFZ)
        ENDIF
      ENDIF
!     * Vertical residual advections for prognostic ozone equation.
      IF(LDADVO3) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PO3SLZ,PO3FZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PO3SLZ,PO3FZ)
        ENDIF
      ENDIF
!     * Vertical residual advections for liquid water equation.
      IF(LDADVL) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PLSLZ,PLFZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PLSLZ,PLFZ)
        ENDIF
      ENDIF
!     * Vertical residual advections for ice equation.
      IF(LDADVI) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PISLZ,PIFZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PISLZ,PIFZ)
        ENDIF
      ENDIF
!     * Vertical residual advections for cloudiness equation.
      IF(LDADVA) THEN
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PASLZ,PAFZ)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PASLZ,PAFZ)
        ENDIF
      ENDIF
!     * Vertical residual advections for passive scalars equations.
      DO JVAR=1,KFPASS
        IFLDN=KFLDN+(JVAR-1)*(KFLEV+2)
        IF(.NOT.LDQMHV.AND..NOT.LDQMV) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PSVSLZ(1,IFLDN,1),PSVFZ(1,1,JVAR))
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PSVSLZ(1,IFLDN,1),PSVFZ(1,1,JVAR))
        ENDIF
      ENDDO
!     * Vertical residual advections for additional NH variables eqns.
!       (not yet coded for SLNI scheme).

    ENDIF

!*        5.2.2 2D-interpolations for the continuity equation 3D-quantity
!               if vertical non interpolating scheme.

    LLTDLX=.FALSE.
    IF (KCUD == 1) THEN
      IF (IVLAG == 2) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM &
         &,PCSL,PDUR(1,IDC,1),PCF)
      ELSEIF (IVLAG == 3) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PCSL,PCF)
      ENDIF
    ELSE
      IF (IVLAG == 2) THEN
        IF(.NOT.LDQMHP.AND..NOT.LDQMP) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PCSL,PCF)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
           &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX &
           &,PCSL,PCF)
        ENDIF
      ELSEIF (IVLAG == 3.OR.IVLAG == 4) THEN
        CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
         &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)&
         &,PCSL,PCF)
      ENDIF
    ENDIF

!*        5.2.3 2D-interpolation for additional 2D terms of continuity equation
!               if vertical non interpolating scheme.

    IF (IVLAG /= 2) THEN

      LLTDLX=.FALSE.
      IF (KCUD == 1) THEN
        CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
         &,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO &
         &,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,ILH0,LLTDLX,KDLX,PCUDWM &
         &,PX,PDUR(1,IDSP,1),PDP)
      ELSE
        IF(.NOT.LDQMP.AND..NOT.LDQMHP) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX &
           &,PX,PDP)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV &
           &,KFLDN,KFLDX &
           &,KBUF,ZDLAT,ZCLA,ZDLO,ILH0(1,1,0),LLTDLX,KDLX &
           &,PX,PDP)
        ENDIF
      ENDIF

    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       6.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------
!  (U and V only; used in adjoint of semi-Lagrangian. Assumes NWLAG=3,
!  simple cubic and linear interpolations)

IF (KWISA(1) == 4) THEN

  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
    &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
    &,PUSL,PUF)
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
    &,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ZDVER,ZVINTW &
    &,PVSL,PVF)
!       Save PUF,PVF in case of refined treatment of
!       Coriolis term and lagged physics in 2TL scheme:
  PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
  PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
    &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
    &,PUSL2,ZUF)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
    &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
    &,PVSL2,ZVF)
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
      PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCIN
