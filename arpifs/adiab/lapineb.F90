SUBROUTINE LAPINEB(CDCONF,LDFULLIMP &
 &,KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX &
 &,KBUF,LDSLPHY,KVSEPC,KVSEPL &
 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PGNORDL,PGNORDM,PINDX,PINDY,PVMAXTORO &
 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9,PURL,PVRL,PWRL &
 &,PX0,PX9 &
 &,PUL9,PVL9,PTL9,PDATL9,PQL9 &
 &,PO3L9,PLL9,PIL9,PAL9 &
 &,PSVL9,PCL9,PDACL9,PSVDL9,PSPDL9,PYL9 &
 &,PUZ9,PVZ9,PTZ9,PQZ9 &
 &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
 &,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0 &
 &,PUZ0,PVZ0,PTZ0,PQZ0 &
 &,PO3Z0,PLZ0,PIZ0,PAZ0,PSVZ0,PDUR &
 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
 &,PXUT0L,PXVT0L,PXTT0L,PXQT0L,PXO3T0L &
 &,PXLT0L,PXIT0L,PXSVT0L,PXSPDT0L,PXSVDT0L,PXSPT0L &
 &,PXUT0M,PXVT0M,PXTT0M,PXQT0M,PXO3T0M &
 &,PXLT0M,PXIT0M,PXSVT0M,PXSPDT0M,PXSVDT0M,PXSPT0M &
 &,PUT1,PVT1,PTT1,PQT1 &
 &,PO3T1,PLT1,PIT1,PAT1,PSVT1 &
 &,PSVDT1,PSPDT1,PYT1,PSPT1 &
 &,PDATT99,PDACT99 &
 &,PQX,PQY,PR,PS &
 &,PDP0,PDP9,PU9,PV9,PT9,PQ9 &
 &,PO39,PL9,PI9,PA9,PC9,PU0 &
 &,PV0,PT0,PQ0,PC0,PWF &
 &,PUP9,PVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
 &,PUF,PVF &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
 &,PCOSCO,PSINCO,PCOPHI,PSINLA &
 &,PLEV,KDLX)



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,&
            &NRLEVX   ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA     ,LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LVENIN   ,LNHDYN   ,LRPLANE  ,LCUD     ,&
            &LRADVTORO,LRDAORG
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : RCUDWM   ,NVLAG    ,NWLAG    ,&
            &NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,&
            &VMAX1    ,VMAX2    ,VESL     ,VETAON   ,&
            &VETAOX   ,LVADRES  ,LADVAMV  ,LADVF    ,LCORAN   ,&
            &LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
            &LQMHP    ,LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,&
            &LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
            &L2TLFF   ,LHVSV    ,LHVO3    ,LSETTLS  ,LELTRA   ,&
            &RWTORO
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VDELB    ,VETAF    ,&
            &VCUICO   ,NVAUTF   ,NVAUTN   ,&
            &NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
            &RC2P1    ,RC2M1    ,VRLEVX
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOMCVER  , ONLY : LVERTFE
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : LFINDVSEP

#ifdef DOC
!**** *LAPINEB* - semi-LAgrangian scheme(Interpolation):
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.

!**   Interface.
!     ----------
!        *CALL* *LAPINEB(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          CDCONF    - configuration of work
!          LDFULLIMP - predictor/corrector activated
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KSTGLO  - global offset into nproma buffer.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          KBUF    - number of buffers.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the vector pointed towards the
!                    true North pole.
!          PGNORDM - meridian component of the vector pointed towards the
!                    true North pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PVMAXTORO maximum authorized wind for option 'lradvtoro'.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - W-component of the wind, to be interpolated.
!          PURL9   - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL9   - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL    - U-component of the wind for research of medium point.
!          PVRL    - V-component of the wind for research of medium point.
!          PWRL    - W-component of the wind for research of medium point.
!          PX0     - 2D quantity to interpolate at the medium point
!                    in the continuity equation or linearly at the
!                    departure point if NVLAG=3.
!          PX9     - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PTL9    - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PDATL9  - Corrective quantity to interpolate at the origin point 
!                    in the T-eqn. with doubly sp.averaged orography.
!          PQL9    - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L9   - Quantity to interpolate at the origin point for
!                    ozone mixing ratio (EC).
!          PLL9    - Quantity to interpolate at the origin point for
!                    cloud liquid water.
!          PIL9    - Quantity to interpolate at the origin point for
!                    cloud ice.
!          PAL9    - Quantity to interpolate at the origin point for
!                    cloud fraction.
!          PSVL9   - Quantity to interpolate at the origin point in the
!                    passive scalar equations.
!          PCL9    - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PDACL9  - Corrective 3D quantity to interpolate at the origin point
!                    in the continuity eqn. with double sp.averaged orography.
!          PSVDL9  - 3D quantity to interpolate at the origin point
!                    in the vertical divergence equation.
!          PSPDL9  - 3D quantity to interpolate at the origin point
!                    in the pressure departure equation.
!          PYL9    - 3D quantity to interpolate at the origin point
!                    in the Y-term s.-i. n.-h. iterations.
!          PUZ9    - Quantity to interpolate at O or M according to NWLAG 
!                    in the U-component of the wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PVZ9    - Quantity to interpolate at O or M according to NWLAG
!                    in the V-component of the wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PTZ9    - Quantity to interpolate at O or M according to NTLAG
!                    in the temperature equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PQZ9    - Quantity to interpolate at O or M according to NQLAG
!                    in the specific humidity equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PO3Z9   - Quantity to interpolate at the origin point for
!                    ozone mixing ratio: part containing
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
!          PUL0    - Quantity to interpolate at the medium point in the
!                    zonal wind equation.
!          PVL0    - Quantity to interpolate at the medium point in the
!                    meridional wind equation.
!          PTL0    - Quantity to interpolate at the medium point in the
!                    temperature equation.
!          PQL0    - Quantity to interpolate at the medium point in the
!                    moisture equation.
!          PCL0    - 3D quantity to interpolate at the medium point in the
!                    continuity equation.
!          PSVDL0  - 3D quantity to interpolate at the medium point in the
!                    vertical divergence equation.
!          PSPDL0  - 3D quantity to interpolate at the medium point in the
!                    pressure departure equation.
!          PUZ0    - Part of the t term evaluated at the final point in
!                    the U-component of the wind equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PVZ0    - Part of the t term evaluated at the final point in
!                    the V-component of the wind equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PTZ0    - Part of the t term evaluated at the final point in
!                    the temperature equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PQZ0    - Part of the t term evaluated at the final point in
!                    the specific humidity equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PO3Z0   - Part of the t term evaluated at the final point in
!                    the ozone mixing ratio, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PLZ0    - Part of the t term evaluated at the final point in
!                    the cloud liquid water, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PIZ0    - Part of the t term evaluated at the final point in
!                    the cloud ice, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PAZ0    - Part of the t term evaluated at the final point in
!                    the cloud fraction, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PSVZ0   - Part of the t term evaluated at the final point in
!                    the passive scalars equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.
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
!          PXUT0L  - SLB2-buffer for first zonal der of U-wind.
!          PXVT0L  - SLB2-buffer for first zonal der of V-wind.
!          PXTT0L  - SLB2-buffer for first zonal der of T.
!          PXQT0L  - SLB2-buffer for first zonal der of q.
!          PXO3T0L - SLB2-buffer for first zonal der of O3.
!          PXLT0L  - SLB2-buffer for first zonal der of liquid water.
!          PXIT0L  - SLB2-buffer for first zonal der of ice.
!          PXSVT0L - SLB2-buffer for first zonal der of passive scalars.
!          PXSPDT0L- SLB2-buffer for first zonal der of Pcha.
!          PXSVDT0L- SLB2-buffer for first zonal der of dcha.
!          PXSPT0L - SLB2-buffer for first zonal der of ps/ln(ps).
!          PXUT0M  - SLB2-buffer for first meridian der of U-wind.
!          PXVT0M  - SLB2-buffer for first meridian der of V-wind.
!          PXTT0M  - SLB2-buffer for first meridian der of T.
!          PXQT0M  - SLB2-buffer for first meridian der of q.
!          PXO3T0M - SLB2-buffer for first meridian der of O3.
!          PXLT0M  - SLB2-buffer for first meridian der of liquid water.
!          PXIT0M  - SLB2-buffer for first meridian der of ice.
!          PXSVT0M - SLB2-buffer for first meridian der of passive scalars.
!          PXSPDT0M- SLB2-buffer for first meridian der of Pcha.
!          PXSVDT0M- SLB2-buffer for first meridian der of dcha.
!          PXSPT0M - SLB2-buffer for first meridian der of ps/ln(ps).

!        INPUT AND OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint of cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PTT1    - t+dt temperature.
!          PQT1    - t+dt humidity.
!          PO3T1   - t+dt ozone mixing ratio.
!          PLT1    - t+dt cloud liquid water.
!          PIT1    - t+dt cloud ice.
!          PAT1    - t+dt cloudiness.
!          PSVT1   - t+dt passive scalars.
!          PSVDT1  - t+dt vertical divergence.
!          PSPDT1  - t+dt pressure departure.
!          PYT1    - t+dt Y-term for the s.-i. n.-h. iterations.
!          PSPT1   - t+dt ground pressure term ps or ln(ps).
!          PDATT99 - Corrective t-dt term in T-eqn. with doubly 
!                    sp.averaged orography.
!          PDACT99 - Corrective t-dt term in the continuity equation 
!                    with doubly sp.averaged orography.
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

!        WORKSPACE: work arrays put as dummy arguments only to save memory.
!          These quantities are used in 'CALL LARMES/ELARMES' or 'CALL LAINOR',
!          so see comments in these subroutines for meaning.

!          PSINCO
!          PCOSCO
!          PSINLA
!          PCOPHI
!          PLEV
!          PQX
!          PQY
!          PR
!          PS
!          PDP0
!          PDP9
!          PU9
!          PV9
!          PT9
!          PQ9
!          PO39
!          PL9
!          PI9
!          PA9
!          PC9
!          PU0
!          PV0
!          PT0
!          PQ0
!          PC0
!          PWF
!          PUP9
!          PVP9
!          PTP9
!          PQP9
!          PO3P9
!          PLP9
!          PIP9
!          PAP9

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LAINOR  - Computes the origin point coordinates then
!     ----------              interpolations at this point.
!                   LACONE  - Analytical computation of 2*Omega*Vec*r if
!                             LADVF=.T. and LCORAN=.T.
!                   LARCHE
!                   Called by CALL_SL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine CPLGDY2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP).  22/11/1991.
!        K. YESSAD: FEBRUARY 1992.
!        K. YESSAD: MAY 1992.
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        M.HAMRUD: 94-01-31 Memory savings (use of "work-space")
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 94-10-17 M. Tolstykh: CUD interpolation, variable decentering
!        K. YESSAD (JAN 1995):
!             - Introduction of array RCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Constant part of decentering factor becomes VESLA for
!               explicit terms and vertical residual advections.
!        R. BUBNOVA (22 JAN 1995):
!             - Plane geometry, after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!             - Second-order decentering in two-time level SL scheme.
!             - DO loops updated according to F90 norms.
!        K. YESSAD (MARCH 1996):
!             - New option LCORAN=.T. (analytical computation of 2*Omega*Vec*r).
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified 96-04-17 by C. Temperton:
!             - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Removal of variable uncentering.
!        Modified 96-10-23 by C. Temperton / M. Hortal:
!             - Analytic treatment of Coriolis term in 2TL scheme for
!               option L2TLFF=T.
!        Modified 97-05-19 by C. Temperton: LCUTRA option added      
!               (only used for 2D model)
!        Modified by K. YESSAD (MAY 1998): adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - VESLA is replaced by VESL.
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!             - replace NDGSA,NDGEN by NDGSAG,NDGENG
!             - adaptation of L2TLFF to NSTTYP=2 (correction of residual bugs).
!             - LRPLANE version of L2TLFF.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call
!               and in calls to LARMES and LAINOR.
!        Modified 98-09-01 by N. Wedi, added parameters for SL-physics
!        Modified 98-12-02 by K. YESSAD: new option LRADVTORO.
!        Modified 98-12-18 by K. YESSAD and I. GOSPODINOV: option LELTRA.
!        Modified 99-11-16 by C. Temperton: added LLADJO in call to LAINOR;
!                                           allowed LSLAG+LSPO3.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-11 by C. Temperton: added KVSEP, LFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'nrlatx', 'nindlat' and 'rdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!           Remark: (PX0,PDP0) is now useless but has to be kept to make
!           easier a test of a pure 2D formulation of continuity equation.
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


! INPUT:
CHARACTER*1 CDCONF
LOGICAL,INTENT(IN)   ::  LDFULLIMP
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KBUF
LOGICAL,INTENT(IN) ::  LDSLPHY
INTEGER_M,INTENT(INOUT) ::  KVSEPC
INTEGER_M,INTENT(INOUT) ::  KVSEPL
REAL_B,INTENT(IN) ::  PCOLON (KPROMA )
REAL_B,INTENT(IN) ::  PSILON (KPROMA )
REAL_B,INTENT(IN) ::  PGM    (KPROMA )
REAL_B,INTENT(IN) ::  PGEMU  (KPROMA )
REAL_B,INTENT(IN) ::  PGSQM2 (KPROMA )
REAL_B,INTENT(IN) ::  PGECLO (KPROMA )
REAL_B,INTENT(IN) ::  PGESLO (KPROMA )
REAL_B,INTENT(IN) ::  PGNORDL(KPROMA )
REAL_B,INTENT(IN) ::  PGNORDM(KPROMA )
REAL_B,INTENT(IN) ::  PINDX  (KPROMA )
REAL_B,INTENT(IN) ::  PINDY  (KPROMA )
REAL_B,INTENT(IN) ::  PVMAXTORO(KPROMA )
REAL_B,INTENT(IN) ::  PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVRL  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PWRL  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PX0   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX9   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDATL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3L9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PIL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PAL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PDACL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PYL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3Z9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PIZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PAZ9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVZ9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PVZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PTZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PQZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PO3Z0 (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PLZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PIZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PAZ0  (KASLB1,NFLEVG)
REAL_B,INTENT(IN) ::  PSVZ0 (KASLB1,NFLEVG+2,NFPASS)
REAL_B,INTENT(IN) ::  PDUR  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PULP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PLLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PILP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PALP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PXUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXO3T0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXLT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXIT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXSVT0L(KPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN) ::  PXSPDT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXSVDT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXSPT0L(KPROMA)
REAL_B,INTENT(IN) ::  PXUT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXVT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXO3T0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXLT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXIT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXSVT0M(KPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN) ::  PXSPDT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXSVDT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PXSPT0M(KPROMA)
REAL_B,INTENT(IN) ::  PUF(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVF(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PDLO (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(IN) :: KL0 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(IN) :: KLH0 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(IN) :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(IN) :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVINTW(KPROMA,NFLEVG,2:4)


! INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) ::  PUT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PO3T1 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PLT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PIT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PAT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVT1 (KPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT) ::  PSVDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PYT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT1 (KPROMA)
REAL_B,INTENT(INOUT) ::  PDATT99 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PDACT99 (KPROMA,NFLEVG)

! WORKSPACE:

! * trigonometric arrays.
REAL_B :: PSINCO(KPROMA,NFLEVG)
REAL_B :: PCOSCO(KPROMA,NFLEVG)
REAL_B :: PSINLA(KPROMA,NFLEVG)
REAL_B :: PCOPHI(KPROMA,NFLEVG)
REAL_B :: PLEV  (KPROMA,NFLEVG)
INTEGER_M,INTENT(INOUT) :: KDLX(NFLEVG)
REAL_B :: PQX   (KPROMA,NFLEVG)
REAL_B :: PQY   (KPROMA,NFLEVG)
REAL_B :: PR    (KPROMA,NFLEVG)
REAL_B :: PS    (KPROMA,NFLEVG)

! * interpolated quantities arrays.
REAL_B :: PDP0(KPROMA,NFLEVG)
REAL_B :: PDP9(KPROMA,NFLEVG)
REAL_B :: PU9 (KPROMA,NFLEVG)
REAL_B :: PV9 (KPROMA,NFLEVG)
REAL_B :: PT9 (KPROMA,NFLEVG)
REAL_B :: PQ9 (KPROMA,NFLEVG)
REAL_B :: PO39(KPROMA,NFLEVG)
REAL_B :: PL9 (KPROMA,NFLEVG)
REAL_B :: PI9 (KPROMA,NFLEVG)
REAL_B :: PA9 (KPROMA,NFLEVG)
REAL_B :: PC9 (KPROMA,NFLEVG)
REAL_B :: PU0 (KPROMA,NFLEVG)
REAL_B :: PV0 (KPROMA,NFLEVG)
REAL_B :: PT0 (KPROMA,NFLEVG)
REAL_B :: PQ0 (KPROMA,NFLEVG)
REAL_B :: PC0 (KPROMA,NFLEVG)
REAL_B :: PWF (KPROMA,NFLEVG)
REAL_B :: PUP9 (KPROMA,NFLEVG)
REAL_B :: PVP9 (KPROMA,NFLEVG)
REAL_B :: PTP9 (KPROMA,NFLEVG)
REAL_B :: PQP9 (KPROMA,NFLEVG)
REAL_B :: PO3P9(KPROMA,NFLEVG)
REAL_B :: PLP9 (KPROMA,NFLEVG)
REAL_B :: PIP9 (KPROMA,NFLEVG)
REAL_B :: PAP9 (KPROMA,NFLEVG)

! LOCAL INTEGER:
INTEGER_M :: ICUDM
INTEGER_M :: ICUDO
INTEGER_M :: IDLX(NFLEVG)
INTEGER_M :: IGLGLO
INTEGER_M :: IHVIM
INTEGER_M :: IHVIO
INTEGER_M :: IPTX
INTEGER_M :: ISTALAT(NDGSAH:NDGENH)
INTEGER_M :: JGL
INTEGER_M :: JLEV
INTEGER_M :: JROF
INTEGER_M :: JVAR

! LOCAL LOGICAL:
LOGICAL :: LL2TLFFO
LOGICAL :: LLADJO
LOGICAL :: LLADVO3
LOGICAL :: LLADVA
LOGICAL :: LLADVI
LOGICAL :: LLADVL
LOGICAL :: LLCUTRA
LOGICAL :: LLHVSV
LOGICAL :: LLHVO3
LOGICAL :: LLSETTLS

! LOCAL REAL:
! * interpolated quantities arrays.
REAL_B :: ZUT1(KPROMA,NFLEVG)
REAL_B :: ZVT1(KPROMA,NFLEVG)
REAL_B :: ZUTORO(KPROMA,NFLEVG)
REAL_B :: ZVTORO(KPROMA,NFLEVG)
REAL_B :: ZSV9(KPROMA,NFLEVG,NFPASS)
REAL_B :: ZUZ9(KPROMA,NFLEVG)
REAL_B :: ZVZ9(KPROMA,NFLEVG)
REAL_B :: ZTZ9(KPROMA,NFLEVG)
REAL_B :: ZQZ9(KPROMA,NFLEVG)
REAL_B :: ZO3Z9(KPROMA,NFLEVG)
REAL_B :: ZLZ9(KPROMA,NFLEVG)
REAL_B :: ZIZ9(KPROMA,NFLEVG)
REAL_B :: ZAZ9(KPROMA,NFLEVG)
REAL_B :: ZSVZ9(KPROMA,NFLEVG,NFPASS)
REAL_B :: ZDAT9(KPROMA,NFLEVG)
REAL_B :: ZDAC9(KPROMA,NFLEVG)
REAL_B :: ZSPT1(KPROMA,NFLEVG), ZSPTO(KPROMA,NFLEVG+1)
! * interpolated quantities arrays for NH:
REAL_B,ALLOCATABLE :: ZSVD0(:,:), ZSPD0(:,:)
REAL_B,ALLOCATABLE :: ZSVD9(:,:), ZSPD9(:,:), ZY9(:,:)
! * other quantities (declared in alphabetical order).
REAL_B :: ZCOEF
REAL_B :: ZCOPHI
REAL_B :: ZDEPI
REAL_B :: ZDGUN
REAL_B :: ZDGUX
REAL_B :: ZDLUN
REAL_B :: ZDLUX
REAL_B :: ZDSTRET
REAL_B :: ZDV
REAL_B :: ZESGM
REAL_B :: ZESGP
REAL_B :: ZGMDTX(KPROMA)
REAL_B :: ZGMDTY(KPROMA)
REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)
REAL_B :: ZNORMVTORO
REAL_B :: ZPHI
REAL_B :: ZPIS2
REAL_B :: ZPP
REAL_B :: ZPP1
REAL_B :: ZPP9
REAL_B :: ZQQ
REAL_B :: ZQQ1
REAL_B :: ZQQ9
REAL_B :: ZRR
REAL_B :: ZSINX
REAL_B :: ZSS
REAL_B :: ZSV0
REAL_B :: ZSVL0
REAL_B :: ZTXO
REAL_B :: ZTYO

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:
!     interpolated quantities for physics tendencies

REAL_B ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)

!              ---------------------------

ZDEPI=_TWO_*RPI
ZPIS2=_HALF_*RPI

ZDSTRET=_TWO_*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
 &MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IF(LNHDYN) THEN
  ALLOCATE (ZSVD0(KPROMA,NFLEVG),ZSPD0(KPROMA,NFLEVG))
  ALLOCATE (ZSVD9(KPROMA,NFLEVG),ZSPD9(KPROMA,NFLEVG))
  ALLOCATE (ZY9(KPROMA,NFLEVG))
ENDIF

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=_ZERO_
  ZVP9(:,:)=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  IDLX(JLEV)=0
ENDDO
LLADVO3=.FALSE.
IF(LSPO3.OR.LGPO3) LLADVO3=.TRUE.
LLADVL=.FALSE.
LLADVI=.FALSE.
LLADVA=.FALSE.
IF(LADVAMV) THEN
  IF(LSPL.OR.LGPL) LLADVL=.TRUE.
  IF(LSPI.OR.LGPI) LLADVI=.TRUE.
  IF(LSPA.OR.LGPA) LLADVA=.TRUE.
ENDIF
IF(LCUD) THEN
  ICUDM=0
  ICUDO=1
ELSE
  ICUDM=0
  ICUDO=0
ENDIF

LLHVO3=LLADVO3.AND.LHVO3
LLHVSV=(NFPASS > 0).AND.LHVSV
IF ((LLHVO3.OR.LLHVSV).AND.(.NOT.LVENIN)) THEN
  IHVIM=0
  IHVIO=1
ELSE
  IHVIM=0
  IHVIO=0
ENDIF

! * Dirty specification of LCUTRA:
LLCUTRA=.FALSE.

LL2TLFFO=(LRADVTORO.OR.L2TLFF).AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.FALSE.      ! tells LAINOR it's being called from LAPINE 

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUN,JPRB)
  ZDLUX=REAL(NDLUX,JPRB)
  ZDGUN=REAL(NDGUN,JPRB)
  ZDGUX=REAL(NDGUX,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
     &(ZDLUX-PINDX(JROF))))*&
     &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
  ENDDO
  ! Retrieve the origin point coordinates from LAPINEA
  ! for 2 Omega x R recalculation
  IF(LCORAN) THEN
    ZLON(KSTART:KPROF,:)=PSINLA(KSTART:KPROF,:)
    ZLAT(KSTART:KPROF,:)=PCOPHI(KSTART:KPROF,:)
  ENDIF
ENDIF

ZESGM=_ONE_-VESL
ZESGP=_ONE_+VESL

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

CALL LAINOR(CDCONF,LDFULLIMP &
 &,KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN &
 &,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
 &,ICUDO,IHVIO,LHVSV,LHVO3,KVSEPC,KVSEPL,LFINDVSEP,LLADJO &
 &,NFPASS,KBUF,ISTALAT &
 &,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG,LRDAORG,LVENIN,LRPLANE &
 &,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,LQMQ,LQMHQ &
 &,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD &
 &,LDSLPHY,LLADVO3,LLADVL,LLADVI,LLADVA,LL2TLFFO &
 &,PURL9,PVRL9 &
 &,PUL9,PVL9,PUL0,PVL0,PTL9,PDATL9,PTL0,PQL9 &
 &,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PDACL9,PX9,PX0 &
 &,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9 &
 &,PUZ9,PVZ9,PTZ9,PQZ9 &
 &,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9,PDUR &
 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9 &
 &,PINDX,PINDY &
 &,VETAF,VETAH,VETAON,VETAOX &
 &,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
 &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
 &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
 &,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,IDLX &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,IPTX &
 &,ZLON,ZLAT &
 &,PQX,PQY &
 &,PDP9,PDP0,PU9,PV9,PT9,ZDAT9,PQ9 &
 &,PO39,PL9,PI9,PA9,ZSV9,PC9,ZDAC9,ZSVD9,ZSPD9,ZY9 &
 &,ZUZ9,ZVZ9,ZTZ9,ZQZ9 &
 &,ZO3Z9,ZLZ9,ZIZ9,ZAZ9,ZSVZ9 &
 &,ZUP9,ZVP9,PTP9,PQP9,PO3P9,PLP9,PIP9,PAP9 &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW )


!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.
!              ----------------------------------------------------

!        4.1   ADD CONTRIBUTIONS COMMON TO SLI AND SLNI SCHEMES.

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
    ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
    IF (NWLAG == 1) THEN
      ZRR=PR(JROF,JLEV)*PGNORDM(JROF)-PS(JROF,JLEV)*PGNORDL(JROF)
      ZSS=PS(JROF,JLEV)*PGNORDM(JROF)+PR(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       &+ZRR*PU0(JROF,JLEV)+ZSS*PV0(JROF,JLEV)&
       &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       &-ZSS*PU0(JROF,JLEV)+ZRR*PV0(JROF,JLEV)&
       &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
    ELSE
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
      IF( LDSLPHY ) THEN
        PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
        PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
      ENDIF
    ENDIF
  ENDDO
ENDDO

IF (NTLAG == 1) THEN
  PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG) &
   &+PT9(KSTART:KPROF,1:NFLEVG)+PT0(KSTART:KPROF,1:NFLEVG)
ELSE
  PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG) &
   &+PT9(KSTART:KPROF,1:NFLEVG)
  IF (LRDAORG) THEN
    IF (NSTEP > 0) THEN
      PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG) &
       &+ZDAT9(KSTART:KPROF,1:NFLEVG)
    ENDIF
    PDATT99(KSTART:KPROF,1:NFLEVG)=PDATT99(KSTART:KPROF,1:NFLEVG) &
     &+ZDAT9(KSTART:KPROF,1:NFLEVG)
  ENDIF
ENDIF
IF (LVENIN.AND.NQLAG == 1) THEN
  PQT1(KSTART:KPROF,1:NFLEVG)=PQT1(KSTART:KPROF,1:NFLEVG) &
   &+PQ9(KSTART:KPROF,1:NFLEVG)+PQ0(KSTART:KPROF,1:NFLEVG)
ELSE
  PQT1(KSTART:KPROF,1:NFLEVG)=PQT1(KSTART:KPROF,1:NFLEVG) &
   &+PQ9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVO3) THEN
  PO3T1(KSTART:KPROF,1:NFLEVG)=PO3T1(KSTART:KPROF,1:NFLEVG) &
   &+PO39(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVL) THEN
  PLT1(KSTART:KPROF,1:NFLEVG)=PLT1(KSTART:KPROF,1:NFLEVG) &
   &+PL9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVI) THEN
  PIT1(KSTART:KPROF,1:NFLEVG)=PIT1(KSTART:KPROF,1:NFLEVG) &
   &+PI9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LLADVA) THEN
  PAT1(KSTART:KPROF,1:NFLEVG)=&
   &PAT1(KSTART:KPROF,1:NFLEVG)+PA9(KSTART:KPROF,1:NFLEVG)
ENDIF
IF(LNHDYN) THEN
  IF (NSVDLAG == 1) THEN
    PSVDT1(KSTART:KPROF,1:NFLEVG)=PSVDT1(KSTART:KPROF,1:NFLEVG) &
     &+ZSVD9(KSTART:KPROF,1:NFLEVG)+ZSVD0(KSTART:KPROF,1:NFLEVG)
  ELSE
    PSVDT1(KSTART:KPROF,1:NFLEVG)=PSVDT1(KSTART:KPROF,1:NFLEVG) &
     &+ZSVD9(KSTART:KPROF,1:NFLEVG)
  ENDIF
  IF (NSPDLAG == 1) THEN
    PSPDT1(KSTART:KPROF,1:NFLEVG)=PSPDT1(KSTART:KPROF,1:NFLEVG) &
     &+ZSPD9(KSTART:KPROF,1:NFLEVG)+ZSPD0(KSTART:KPROF,1:NFLEVG)
  ELSE
    PSPDT1(KSTART:KPROF,1:NFLEVG)=PSPDT1(KSTART:KPROF,1:NFLEVG) &
     &+ZSPD9(KSTART:KPROF,1:NFLEVG)
  ENDIF
  PYT1(KSTART:KPROF,1:NFLEVG)=&
   &PYT1(KSTART:KPROF,1:NFLEVG)+ZY9(KSTART:KPROF,1:NFLEVG)
ENDIF
PSVT1(KSTART:KPROF,1:NFLEVG,1:NFPASS)=&
 &PSVT1(KSTART:KPROF,1:NFLEVG,1:NFPASS)+ZSV9(KSTART:KPROF,1:NFLEVG,1:NFPASS)

!        4.2   SPECIAL TREATMENT OF CORIOLIS TERM.

IF (LADVF.AND.LCORAN) THEN

  IF (LRPLANE) THEN

! * calculation of LACONE done already in ELARCHE -> results are in
!   zlon, zlat tables.

    PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
    PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)

  ELSE

    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
     &,ZLON,ZLAT,PU9,PV9)

  ENDIF

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

! * Refined calculation of the origin point.
!   Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!   Works for the following configurations:
!    - 3TL SLI scheme, LADVF=.T., LCORAN=.T. or
!      2TL SL scheme, LADVF=.T., LCORAN=.T.,
!    - NWLAG=3.

IF (L2TLFF.OR.LRADVTORO) THEN

  IF (LRPLANE) THEN

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
!       * old rotation and vector deplacement:
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
!       * new estimate of trajectory wind:
        ZUT1(JROF,JLEV)=RWTORO*_HALF_*(PUT1(JROF,JLEV) + ZUZ9(JROF,JLEV))&
         &+(_ONE_-RWTORO)*PUF(JROF,JLEV)
        ZVT1(JROF,JLEV)=RWTORO*_HALF_*(PVT1(JROF,JLEV) + ZVZ9(JROF,JLEV))&
         &+(_ONE_-RWTORO)*PVF(JROF,JLEV)
!       * subtract old estimate of advected Coriolis term:
        IF (L2TLFF) THEN
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
        ENDIF
!       * compute new origin point:
        ZTXO=PINDX(JROF)-_TWO_*ZUT1(JROF,JLEV)*ZGMDTX(JROF)
        ZTYO=PINDY(JROF)-_TWO_*ZVT1(JROF,JLEV)*ZGMDTY(JROF)
        ZLON(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
        ZLAT(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
        ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        PCOSCO(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
        PSINCO(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term at the new origin point.
    CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG &
     &,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PQX,PQY,ZLON,ZLAT)
    IF (L2TLFF) THEN
      PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
      PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
!     * add new estimate of advected Coriolis term:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ELSE

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        ZPP9=PQX(JROF,JLEV)
        ZQQ9=PQY(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
!       * new estimate of trajectory wind:
        ZUT1(JROF,JLEV)=RWTORO*_HALF_*(&
         &ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
         &+ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
         &+(_ONE_-RWTORO)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))
        ZVT1(JROF,JLEV)=RWTORO*_HALF_*(&
         &-ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
         &-ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
         &+(_ONE_-RWTORO)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))
!       * subtract old estimate of advected Coriolis term:
        IF (L2TLFF) THEN
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
        ENDIF
!       * compute new origin point:
        ZPHI=_HALF_*RTDT*SQRT(ZUT1(JROF,JLEV)*ZUT1(JROF,JLEV)&
         &+ZVT1(JROF,JLEV)*ZVT1(JROF,JLEV))/RA
        ZCOPHI=_ONE_-_HALF_*ZPHI*ZPHI
        ZSINX=ZCOPHI*RTDT*(_ONE_-ZPHI*ZPHI/6.0_JPRB)/RA
        PSINLA(JROF,JLEV)=PGEMU(JROF)*(_TWO_*ZCOPHI*ZCOPHI-_ONE_)&
         &-ZVT1(JROF,JLEV)*PGSQM2(JROF)*ZSINX
        PCOSCO(JROF,JLEV)=PGSQM2(JROF)*(_TWO_*ZCOPHI*ZCOPHI-_ONE_)&
         &+ZVT1(JROF,JLEV)*PGEMU(JROF)*ZSINX
        PSINCO(JROF,JLEV)=-ZUT1(JROF,JLEV)*ZSINX
        PCOPHI(JROF,JLEV)=_TWO_*ZCOPHI*ZCOPHI-_ONE_
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term at the new origin point.
    CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET &
     &,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,1,ZLON,ZLAT,PQX,PQY)
    IF (L2TLFF) THEN
      CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
       &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
       &,ZLON,ZLAT,PU9,PV9)
!     * add new estimate of advected Coriolis term:
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
           &+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
           &-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ENDIF

ENDIF

!        4.3   ADD RESIDUAL HORIZONTAL ADVECTION FROM 'O' TO 'ON'
!              ('ON'=REFINED POSITION OF 'O').
!              - U,V eqn
!              - T eqn
!              - q,O3,ql,qi,SV if spectral
!              - Pcha,dcha if LNHDYN

IF (LRADVTORO) THEN

! * compute wind for residual advection.
  IF (LRPLANE) THEN
!   ??? Code to be checked by ALADIN staff
!   ??? How to use PGNORDL,PGNORDM,PQX,PQY in this case?
!   ??? Curvature terms to be added in this case (currently not done)?
!   ??? Check set-up calculation for PVMAXTORO (not sure that it is correct
!       for ALADIN).
!   ??? One must have ZUTORO=ZVTORO=0 when RWTORO=0
!   ??? The wind (ZUTORO,ZVTORO) has to be in the same repere as the
!       advective wind of the Eulerian equations.
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZUTORO(JROF,JLEV)=ZUT1(JROF,JLEV)-PUF(JROF,JLEV)
        ZVTORO(JROF,JLEV)=ZVT1(JROF,JLEV)-PVF(JROF,JLEV)
        ZNORMVTORO=SQRT(ZUTORO(JROF,JLEV)*ZUTORO(JROF,JLEV)&
         &+ZVTORO(JROF,JLEV)*ZVTORO(JROF,JLEV))
        ZCOEF=_ONE_/MAX(_ONE_,ZNORMVTORO/PVMAXTORO(JROF))
        ZUTORO(JROF,JLEV)=ZCOEF*ZUTORO(JROF,JLEV)
        ZVTORO(JROF,JLEV)=ZCOEF*ZVTORO(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZUTORO(JROF,JLEV)=&
         &PGNORDM(JROF)*ZUT1(JROF,JLEV)&
         &+PGNORDL(JROF)*ZVT1(JROF,JLEV)&
         &-PUF(JROF,JLEV)
        ZVTORO(JROF,JLEV)=&
         &-PGNORDL(JROF)*ZUT1(JROF,JLEV)&
         &+PGNORDM(JROF)*ZVT1(JROF,JLEV)&
         &-PVF(JROF,JLEV)
        ZNORMVTORO=SQRT(ZUTORO(JROF,JLEV)*ZUTORO(JROF,JLEV)&
         &+ZVTORO(JROF,JLEV)*ZVTORO(JROF,JLEV))
        ZCOEF=_ONE_/MAX(_ONE_,ZNORMVTORO/PVMAXTORO(JROF))
        ZUTORO(JROF,JLEV)=ZCOEF*ZUTORO(JROF,JLEV)
        ZVTORO(JROF,JLEV)=ZCOEF*ZVTORO(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

! * add residual advection.
  PUT1(KSTART:KPROF,1:NFLEVG)=PUT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXUT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXUT0M(KSTART:KPROF,1:NFLEVG))
  PVT1(KSTART:KPROF,1:NFLEVG)=PVT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXVT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXVT0M(KSTART:KPROF,1:NFLEVG))
  PTT1(KSTART:KPROF,1:NFLEVG)=PTT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXTT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXTT0M(KSTART:KPROF,1:NFLEVG))
  IF (LSPQ)&
   &PQT1(KSTART:KPROF,1:NFLEVG)=PQT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXQT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXQT0M(KSTART:KPROF,1:NFLEVG))
  IF (LSPO3)&
   &PO3T1(KSTART:KPROF,1:NFLEVG)=PO3T1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXO3T0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXO3T0M(KSTART:KPROF,1:NFLEVG))
  IF (LADVAMV.AND.LSPL)&
   &PLT1(KSTART:KPROF,1:NFLEVG)=PLT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXLT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXLT0M(KSTART:KPROF,1:NFLEVG))
  IF (LADVAMV.AND.LSPI)&
   &PIT1(KSTART:KPROF,1:NFLEVG)=PIT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXIT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXIT0M(KSTART:KPROF,1:NFLEVG))
  IF (NFPASS > 0) THEN
    DO JVAR=1,NFPASS
      PSVT1(KSTART:KPROF,1:NFLEVG,JVAR)=&
       &PSVT1(KSTART:KPROF,1:NFLEVG,JVAR)-RTDT*(&
       &ZUTORO(KSTART:KPROF,1:NFLEVG)&
       &*PXSVT0L(KSTART:KPROF,1:NFLEVG,JVAR)&
       &+ZVTORO(KSTART:KPROF,1:NFLEVG)&
       &*PXSVT0M(KSTART:KPROF,1:NFLEVG,JVAR))
    ENDDO
  ENDIF
  IF (LNHDYN)&
   &PSPDT1(KSTART:KPROF,1:NFLEVG)=PSPDT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXSPDT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXSPDT0M(KSTART:KPROF,1:NFLEVG))
  IF (LNHDYN)&
   &PSVDT1(KSTART:KPROF,1:NFLEVG)=PSVDT1(KSTART:KPROF,1:NFLEVG)&
   &-RTDT*(&
   &ZUTORO(KSTART:KPROF,1:NFLEVG)*PXSVDT0L(KSTART:KPROF,1:NFLEVG)&
   &+ZVTORO(KSTART:KPROF,1:NFLEVG)*PXSVDT0M(KSTART:KPROF,1:NFLEVG))

ENDIF

!        4.4   ADD ADDITIONAL CONTRIBUTIONS FOR SLNI SCHEME.

IF (LVENIN) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      IF (LVADRES) THEN
        ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))&
         &/SIGN(MAX(1.E-30_JPRB,ABS(PWF(JROF,JLEV))),PWF(JROF,JLEV))
      ELSE
        ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))
      ENDIF
      IF (NWLAG == 1) THEN
        ZRR=PR(JROF,JLEV)*PGNORDM(JROF)-PS(JROF,JLEV)*PGNORDL(JROF)
        ZSS=PS(JROF,JLEV)*PGNORDM(JROF)+PR(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         &+_TWO_*ZDV*(ZRR*ZUZ9(JROF,JLEV)+ZSS*ZVZ9(JROF,JLEV))
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         &+_TWO_*ZDV*(-ZSS*ZUZ9(JROF,JLEV)+ZRR*ZVZ9(JROF,JLEV))
      ELSE
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         &+ZDV*(PUZ0(JROF,JLEV)*ZESGP &
         &+(ZPP*ZUZ9(JROF,JLEV)+ZQQ*ZVZ9(JROF,JLEV))&
         &*ZESGM)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         &+ZDV*(PVZ0(JROF,JLEV)*ZESGP &
         &+(-ZQQ*ZUZ9(JROF,JLEV)+ZPP*ZVZ9(JROF,JLEV))&
         &*ZESGM)
      ENDIF
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      IF (LVADRES) THEN
        ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))&
         &/SIGN(MAX(1.E-30_JPRB,ABS(PWF(JROF,JLEV))),PWF(JROF,JLEV))
      ELSE
        ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))
      ENDIF
      IF (NTLAG == 1) THEN
        PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+_TWO_*ZDV*ZTZ9(JROF,JLEV)
      ELSE
        PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+ZDV*(ZTZ9(JROF,JLEV)&
         &*ZESGM+PTZ0(JROF,JLEV)*ZESGP)
      ENDIF
      IF (NQLAG == 1) THEN
        PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+_TWO_*ZDV*ZQZ9(JROF,JLEV)
      ELSEIF (NQLAG == 2) THEN
        PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+ZDV*(ZQZ9(JROF,JLEV)&
         &*ZESGM+PQZ0(JROF,JLEV)*ZESGP )
      ENDIF
      IF(LLADVO3) THEN
        PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)+ZDV*&
         &(ZO3Z9(JROF,JLEV)*ZESGM+PO3Z0(JROF,JLEV)*ZESGP)
      ENDIF
      IF(LLADVL) THEN
        PLT1(JROF,JLEV)=PLT1(JROF,JLEV)+ZDV*&
         &(ZLZ9(JROF,JLEV)*ZESGM+PLZ0(JROF,JLEV)*ZESGP)
      ENDIF
      IF(LLADVI) THEN
        PIT1(JROF,JLEV)=PIT1(JROF,JLEV)+ZDV*&
         &(ZIZ9(JROF,JLEV)*ZESGM+PIZ0(JROF,JLEV)*ZESGP)
      ENDIF
      IF(LLADVA) THEN
        PAT1(JROF,JLEV)=PAT1(JROF,JLEV)+ZDV*&
         &(ZAZ9(JROF,JLEV)*ZESGM+PAZ0(JROF,JLEV)*ZESGP)
      ENDIF
    ENDDO
  ENDDO

  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        IF (LVADRES) THEN
          ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))&
           &/SIGN(MAX(1.E-30_JPRB,ABS(PWF(JROF,JLEV))),PWF(JROF,JLEV))
        ELSE
          ZDV=_HALF_*(VETAF(JLEV)-PLEV(JROF,JLEV))
        ENDIF
        PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)&
         &+ZDV*(ZSVZ9(JROF,JLEV,JVAR)*ZESGM &
         &+PSVZ0(JROF,JLEV,JVAR)*ZESGP )
      ENDDO
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       5.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              ----------------------------------------------------

!        5.1   ADD INTERPOLATED TERMS.

IF (NVLAG == 1) THEN
  IF(LVERTFE) THEN
    CALL ABOR1(' LVERTFE=.T. NOT COMPATIBLE WITH NVLAG == 1')
  ENDIF

  DO JLEV=1,NFLEVG
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+VDELB(JLEV)*&
     &(PDP9(KSTART:KPROF,JLEV)+PC0(KSTART:KPROF,JLEV))
  ENDDO

ELSEIF (NVLAG == 2) THEN
  IF(LVERTFE) THEN
    CALL ABOR1(' LVERTFE=.T. NOT COMPATIBLE WITH NVLAG == 2')
  ENDIF

  IF (LVENIN) THEN
    PDP9(KSTART:KPROF,1:NFLEVG)=_ZERO_
  ENDIF

  DO JLEV=1,NFLEVG
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
     &+VDELB(JLEV)*(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
  ENDDO

ELSEIF (NVLAG == 3.OR.NVLAG == 4) THEN
  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      ZSPT1(KSTART:KPROF,JLEV)=VDELB(JLEV)/(VETAH(JLEV)-VETAH(JLEV-1))*&
       &(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
    PSPT1(KSTART:KPROF)=(PSPT1(KSTART:KPROF)+ZSPTO(KSTART:KPROF,NFLEVG+1))/&
      &VDELB(NFLEVG+1)
  ELSE
    DO JLEV=1,NFLEVG
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+VDELB(JLEV)*&
       &(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))
      IF (LRDAORG) THEN
        IF (NSTEP > 0) THEN
          PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
           &+VDELB(JLEV)*ZDAC9(KSTART:KPROF,JLEV)
        ENDIF
        PDACT99(KSTART:KPROF,JLEV)=PDACT99(KSTART:KPROF,JLEV) &
         &+ZDAC9(KSTART:KPROF,JLEV)
      ENDIF
    ENDDO
  ENDIF
ENDIF

!        5.2   ADD RESIDUAL HORIZONTAL ADVECTION FROM 'O' TO 'ON'
!              ('ON'=REFINED POSITION OF 'O').

IF (LRADVTORO) THEN
  DO JLEV=1,NFLEVG
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
     &-RTDT*VDELB(JLEV)*(&
     &ZUTORO(KSTART:KPROF,JLEV)*PXSPT0L(KSTART:KPROF)&
     &+ZVTORO(KSTART:KPROF,JLEV)*PXSPT0M(KSTART:KPROF))
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       6.    FINISH
!              ------

! * Deallocation
IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF
IF(LNHDYN) THEN
  IF (ALLOCATED (ZSVD0)) DEALLOCATE (ZSVD0)
  IF (ALLOCATED (ZSPD0)) DEALLOCATE (ZSPD0)
  IF (ALLOCATED (ZSVD9)) DEALLOCATE (ZSVD9)
  IF (ALLOCATED (ZSPD9)) DEALLOCATE (ZSPD9)
  IF (ALLOCATED (ZY9)) DEALLOCATE (ZY9)
ENDIF

RETURN
END SUBROUTINE LAPINEB
