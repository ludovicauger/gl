SUBROUTINE ELARMES(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN &
          &,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KCUD ,KHVI,LDHVSV &
          &,KFPASS,KULOUT,KBUF,KSTABUF,KBUFP &
          &,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG &
          &,KITER,PVMAX1,PVMAX2,LDVENIN,LDPLANE,LDDAORG &
          &,LDSETTLS,LDCUTRA,LDELTRA &
          &,LDNHDYN,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
          &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD,LDQMPD,LDQMHPD &
          &,LDGPO3,LDADVL,LDADVI,LDADVA &
          &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
          &,PUL0,PVL0,PTL0,PQL0,PSVL0,PCL0,PX,PSVDL0,PSPDL0 &
          &,PUZ0,PVZ0,PTZ0,PQZ0,PO3Z0,PLZ0,PIZ0,PAZ0 &
          &,PDUR &
          &,PINDX,PINDY,PGMDTX,PGMDTY &
          &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KINDLAT,PDLLAT,KRLATX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PDTSA,PDTS62,PDTS22,PDT &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PNORDL,PNORDM,PLON,PLAT &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
          &,PR,PS,PDP0,PU0,PV0,PT0,PQ0,PSV0 &
          &,PC0,PSVD0,PSPD0,PUF,PVF,PWF,PZUZ0,PZVZ0,PZTZ0,PZQZ0,PZO3Z0 &
          &,PZLZ0,PZIZ0,PZAZ0)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *ELARMES - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point I of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!      In ELARMES the trajectories are streight lines on the plane.

!**   Interface.
!     ----------
!        *CALL* *ELARMES(...)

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
!          KFPASS  - number of passive scalars.
!          KULOUT  - Output logical unity.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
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
!          LDDAORG - .T./.F.: Doubly spatially averaged orography/no double
!                    spatial averaging of orography.
!          LDSETTLS- .T./.F.: stable/conventional extrapolations and trajectory
!                    research for SL2TL
!          LDCUTRA - switch: .T. = cubic interpolation to find origin point
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDNHDYN - switch: .T. = non-hydrostatic dyn.; .F. = hydrostatic dyn..
!          LDQMX   - Use three-dimensional quasi-monotone interpolation
!                    for field X (Wind,Temp,Pressure,Q, or passive Variables).
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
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
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PGMDTX  - m * DELTA t / DELTA x.
!          PGMDTY  - m * DELTA t / DELTA y.
!          PVETAF  - Values of full-level vertical coordinate
!          PVETAH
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
!          PLON    - x-coordinate of the "true" origin point.
!          PLAT    - y-coordinate of the "true" origin point.
!          PCOSCO  - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO  - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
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
!          PZLZ0   - Interpolated quantity at the medium point for the
!                    cloud liquid water,
!                    containing the vertical derivative.
!          PZIZ0   - Interpolated quantity at the medium point for the
!                    cloud ice,
!                    containing the vertical derivative.
!          PZAZ0   - Interpolated quantity at the medium point for the
!                    cloud fraction,
!                    containing the vertical derivative.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls  LARCIN.
!        Is called by LAPINE (3D model)
!       !Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCIN, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        R. Bubnova after LARMES (by Karim Yessad) and developments
!        by Martin Janousek      CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : JANUARY 1995
!        Modifications:
!        M. EL ABED phasing with cy15t4
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-06-10 by C. Fischer: split for ELARMES2 +
!           remove ILOCV, LDVATRA + add LDSETTLS (Radmila's mod)
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KASLB1
INTEGER_M :: KBUF
INTEGER_M :: KCUD
INTEGER_M :: KDGUN
INTEGER_M :: KDGUX
INTEGER_M :: KDLUN
INTEGER_M :: KDLUX
INTEGER_M :: KFLDN
INTEGER_M :: KFLDX
INTEGER_M :: KFLEV
INTEGER_M :: KFPASS
INTEGER_M :: KGLN
INTEGER_M :: KGLX
INTEGER_M :: KHVI
INTEGER_M :: KITER
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KQLAG
INTEGER_M :: KRLATX
INTEGER_M :: KRLEVX
INTEGER_M :: KSPDLAG
INTEGER_M :: KSTART
INTEGER_M :: KSTTYP
INTEGER_M :: KSVDLAG
INTEGER_M :: KTLAG
INTEGER_M :: KULOUT
INTEGER_M :: KVLAG
INTEGER_M :: KWLAG

!     DUMMY LOGICAL SCALARS
LOGICAL LDADVA
LOGICAL LDADVI
LOGICAL LDADVL
LOGICAL LDCUTRA
LOGICAL LDELTRA
LOGICAL LDGPO3
LOGICAL LDHVSV
LOGICAL LDNHDYN
LOGICAL LDPLANE
LOGICAL,INTENT(IN) ::  LDDAORG
LOGICAL LDQMHP
LOGICAL LDQMHPD
LOGICAL LDQMHQ
LOGICAL LDQMHT
LOGICAL LDQMHV
LOGICAL LDQMHVD
LOGICAL LDQMHW
LOGICAL LDQMP
LOGICAL LDQMPD
LOGICAL LDQMQ
LOGICAL LDQMT
LOGICAL LDQMV
LOGICAL LDQMVD
LOGICAL LDQMW
LOGICAL LDSETTLS
LOGICAL LDVENIN

!     DUMMY REAL SCALARS
REAL_B :: P4JP
REAL_B :: PC2M1
REAL_B :: PC2P1
REAL_B :: PDEPI
REAL_B :: PDSTRET
REAL_B :: PDT
REAL_B :: PDTS22
REAL_B :: PDTS62
REAL_B :: PDTSA
REAL_B :: PI
REAL_B :: PIS2
REAL_B :: PLOCEN
REAL_B :: PMUCEN
REAL_B :: PVMAX1
REAL_B :: PVMAX2
REAL_B :: PVRLEVX



!     INPUT:
INTEGER_M :: KSTABUF(KGLN:KGLX)
INTEGER_M :: KBUFP(KGLN:KGLX)
REAL_B :: PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PURL(KPROMA,KFLEV)
REAL_B :: PVRL(KPROMA,KFLEV)
REAL_B :: PWRL(KPROMA,KFLEV)
REAL_B :: PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PTL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PQL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PSVL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PSVDL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PSPDL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PX   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PUZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PVZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PTZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PQZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PLZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PIZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PAZ0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PO3Z0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PDUR (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B :: PINDX(KPROMA)
REAL_B :: PINDY(KPROMA)
REAL_B :: PGMDTX(KPROMA)
REAL_B :: PGMDTY(KPROMA)
REAL_B :: PVETAF(0:KFLEV+1)
REAL_B :: PVETAH(0:KFLEV)
INTEGER_M :: KVAUTF(0:KRLEVX)
INTEGER_M :: KVAUTN(0:KRLEVX)
REAL_B :: PVCUICO(4,0:KFLEV-1)
INTEGER_M :: KINDLAT(KRLATX)
REAL_B :: PDLLAT(KRLATX)
REAL_B :: PLSDEPI(KGLN:KGLX)
REAL_B :: PLATI(KGLN:KGLX)
REAL_B :: PIPI0(KGLN:KGLX)
REAL_B :: PIPI1(KGLN:KGLX)
REAL_B :: PIPI2(KGLN:KGLX)
REAL_B :: PCUDWM(-3:6,2)
REAL_B :: PCOLON(KPROMA)
REAL_B :: PSILON(KPROMA)
REAL_B :: PGEMU (KPROMA)
REAL_B :: PGSQM2(KPROMA)
REAL_B :: PGECLO(KPROMA)
REAL_B :: PGESLO(KPROMA)
REAL_B :: PNORDL(KPROMA)
REAL_B :: PNORDM(KPROMA)
!     OUTPUT:
REAL_B :: PLON(KPROMA,KFLEV)
REAL_B :: PLAT(KPROMA,KFLEV)
REAL_B :: PCOSCO(KPROMA,KFLEV)
REAL_B :: PSINCO(KPROMA,KFLEV)
REAL_B :: PSINLA(KPROMA,KFLEV)
REAL_B :: PCOPHI(KPROMA,KFLEV)
REAL_B :: PLEV  (KPROMA,KFLEV)
INTEGER_M :: KDLX(KFLEV)
REAL_B :: PR (KPROMA,KFLEV)
REAL_B :: PS (KPROMA,KFLEV)
REAL_B :: PDP0(KPROMA,KFLEV)
REAL_B :: PU0 (KPROMA,KFLEV)
REAL_B :: PV0 (KPROMA,KFLEV)
REAL_B :: PT0 (KPROMA,KFLEV)
REAL_B :: PQ0 (KPROMA,KFLEV)
REAL_B :: PSV0(KPROMA,KFLEV,KFPASS)
REAL_B :: PC0 (KPROMA,KFLEV)
REAL_B :: PSVD0 (KPROMA,KFLEV)
REAL_B :: PSPD0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF(KPROMA,KFLEV)
REAL_B :: PWF(KPROMA,KFLEV)
REAL_B :: PZUZ0 (KPROMA,KFLEV)
REAL_B :: PZVZ0 (KPROMA,KFLEV)
REAL_B :: PZTZ0 (KPROMA,KFLEV)
REAL_B :: PZQZ0 (KPROMA,KFLEV)
REAL_B :: PZLZ0 (KPROMA,KFLEV)
REAL_B :: PZIZ0 (KPROMA,KFLEV)
REAL_B :: PZAZ0 (KPROMA,KFLEV)
REAL_B :: PZO3Z0(KPROMA,KFLEV)
!     LOCAL:
REAL_B :: ZUF(KPROMA,KFLEV)
REAL_B :: ZVF(KPROMA,KFLEV)
REAL_B :: ZINEZV(KPROMA)
INTEGER_M :: IWISA(4)
INTEGER_M :: IXLAG(6)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, ILEVEXP, ILEVM1, ILEVP1, IPTX, IROFEXP,&
             &IROT, ISTESB, ISTEST, IWIS0, JITER, JLEV, &
             &JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2TLFFM

!     LOCAL REAL SCALARS
REAL_B :: ZA0, ZAL0, ZAZ0, ZC0, ZCL0, ZDGUN, ZDGUX,&
          &ZDLUN, ZDLUX, ZDP, ZDP0, ZDUM, ZEW, ZEWX, ZFAC, &
          &ZI0, ZIL0, ZINDX, ZINDY, ZINEZ, ZIZ0, ZL0, &
          &ZLEVB, ZLEVO, ZLEVT, ZLL0, ZLZ0, ZMILI, ZMILS, &
          &ZNOR, ZNORX, ZO30, ZO3L0, ZO3LO, ZO3Z0, ZPU, &
          &ZPV, ZQ0, ZQL0, ZQZ0, ZRAP, ZRAPI, ZRAPS, &
          &ZSPD0, ZSPDL0, ZSV0, ZSVD0, ZSVDL0, ZSVL0, &
          &ZSVZ0, ZT0, ZTL0, ZTXO, ZTYO, ZTZ0, ZU0, &
          &ZUF0, ZUL0, ZURL0, ZUSDLI, ZUSDLS, ZUZ0, &
          &ZV0, ZVF0, ZVL0, ZVMAX1, ZVMAX2, ZVRL0, ZVZ0, &
          &ZWF0, ZWRL0, ZX, ZX0, ZY0, ZYL0, ZZAZ0, ZZIZ0, &
          &ZZLZ0, ZZO3Z0, ZZQZ0, ZZSVZ0, ZZTZ0, ZZUZ0, &
          &ZZVZ0


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*** The displacement matrix PR, PS is set here. It regards
!    possible NWLAG = 1 option, which is not interesting in
!    the case of the plane. If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PP, PQ matrix).

ZNOR=_ZERO_
ZEW=_ZERO_
ZDLUN=REAL(KDLUN,JPRB)
ZDLUX=REAL(KDLUX,JPRB)
ZDGUN=REAL(KDGUN,JPRB)
ZDGUX=REAL(KDGUX,JPRB)
ZVMAX1=PVMAX1*PVMAX1
ZVMAX2=PVMAX2*PVMAX2
DO JROF=KSTART,KPROF
  ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
   &(ZDLUX-PINDX(JROF))))*&
   &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
    ZEW=MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
    PR(JROF,JLEV)=_ONE_
    PS(JROF,JLEV)=_ZERO_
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
  WRITE(KULOUT,*) ' V WIND TOO STRONG, EXPLOSION.'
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

LL2TLFFM=.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "I".


!     computation of the coordinates of the medium point "I".

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZFAC=REAL(KRLEVX,JPRB)/(PVETAF(KFLEV+1)-PVETAF(0))
  ISTEST=0
  ISTESB=0

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF


!           computations on horizontal plans.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

!     Compute the relative coordinates of departure point of trajectory

        PUF(JROF,JLEV)=PURL(JROF,JLEV)
        PVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZTXO = ZINDX-_TWO_*PURL(JROF,JLEV)*PGMDTX(JROF)
        ZTYO = ZINDY-_TWO_*PVRL(JROF,JLEV)*PGMDTY(JROF)
        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(_ONE_-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(_ONE_-ZINEZ)


!     Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)


!    Fill the array elements by coordinates of the middle point
!    Set the middle point to the arrival point if it is left or right
!    out of C+I zone

        IF((LDSETTLS.OR.LDELTRA).AND.(KITER /= 1)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = _HALF_*(ZTXO+ZINDX)*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = _HALF_*(ZTYO+ZINDY)*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ENDIF

!           computations on a vertical.

        ZLEVO=PVETAF(JLEV)-PDT*PWRL(JROF,JLEV)*ZINEZ
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-_HALF_)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-_HALF_)))
        ZLEVO=MIN(ZLEVB,MAX(ZLEVT,ZLEVO))
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER /= 1)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=_HALF_*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO


  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

!     Compute the relative coordinates of departure point of trajectory

        IF(LDSETTLS) THEN
          ZPU=_HALF_*(PUF(JROF,JLEV)+PURL(JROF,JLEV))
          ZPV=_HALF_*(PVF(JROF,JLEV)+PVRL(JROF,JLEV))
          PWF(JROF,JLEV)=_HALF_*(PWF(JROF,JLEV)+PWRL(JROF,JLEV)*ZINEZ)
        ELSE
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ENDIF

        ZTXO = ZINDX-_TWO_*ZPU*PGMDTX(JROF)
        ZTYO = ZINDY-_TWO_*ZPV*PGMDTY(JROF)

        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(_ONE_-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(_ONE_-ZINEZ)


!     Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

!    Fill the array elements by coordinates of the middle point
!    Set the middle point to the arrival point if it is left or right
!    out of C+I zone

        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = _HALF_*(ZTXO+ZINDX)*ZINEZ+ZINDX*(_ONE_-ZINEZ)
          PSINCO(JROF,JLEV) = _HALF_*(ZTYO+ZINDY)*ZINEZ+ZINDY*(_ONE_-ZINEZ)
        ENDIF
        IF(JITER == KITER) THEN
!         * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
!           in plane geometry.
          PUF(JROF,JLEV)=ZPU
          PVF(JROF,JLEV)=ZPV
        ENDIF

!           computations on a vertical.


        ZLEVO=PVETAF(JLEV)-PDT*PWF(JROF,JLEV)*ZINEZ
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
! ADJUSTMENT OF ILEV BY +/-1 IF NECESSARY:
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


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "I".


  IF(JITER /= KITER) THEN

    IWIS0=0
    IWISA(1)=1
    IWISA(2)=3
    IROT=0

!        Warning: ZX,ZX0,ZUL0,ZVL0,ZTL0,ZDUM,ZQL0,
!                 ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,
!                 ZUZ0,ZVZ0,ZTZ0,ZQZ0
!                 ZLZ0,ZIZ0,ZAZ0,ZSVZ0,PDUR,
!                 ZDP,ZDP0,
!                 ZU0,ZV0,ZT0,ZQ0,
!                 ZL0,ZI0,ZA0,ZSV0,ZC0,
!                 ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0,
!                 ZZLZ0,ZZIZ0,ZZAZ0,ZZSVZ0
!                 are not used in this call of LARCIN.

    CALL LARCIN(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KCUD,KHVI,LDHVSV,KFPASS,KBUF,KSTABUF,KBUFP &
     &,IWISA,IXLAG,IROT,LDDAORG,LDPLANE,LDNHDYN &
     &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
     &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD &
     &,LDQMPD,LDQMHPD,LDGPO3,LDADVL,LDADVI,LDADVA,LL2TLFFM &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,KINDLAT,PDLLAT,KRLATX &
     &,PURL0,PVRL0,PWRL0,ZX,ZX0 &
     &,ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZDUM,ZTL0,ZQL0 &
     &,ZO3LO,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,ZDUM &
     &,ZSVDL0,ZSVDL0,ZSPDL0,ZSPDL0,ZYL0 &
     &,ZUZ0,ZVZ0,ZTZ0,ZQZ0 &
     &,ZO3Z0,ZLZ0,ZIZ0,ZAZ0,ZSVZ0,PDUR,IPTX &
     &,PLON,PLAT &
     &,PR,PS &
     &,PUF,PVF,PWF,ZDP,ZDP0 &
     &,ZU0,ZV0,ZT0,ZDUM,ZQ0 &
     &,ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,ZDUM,ZSVD0,ZSPD0,ZY0 &
     &,ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0 &
     &,ZZO3Z0,ZZLZ0,ZZIZ0,ZZAZ0,ZZSVZ0)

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

!        Warning: ZURL0,ZVRL0,ZWRL0,ZX0,ZUL0,ZVL0,ZDUM,ZTL0,
!                 ZLL0,ZIL0,ZAL0,PSVL0,
!                 PLZ0,PIZ0,PAZ0,ZSVZ0,PDUR,
!                 ZUF0,ZVF0,ZWF0,ZDP0,
!                 ZL0,ZI0,ZA0,PSV0,
!                 PZLZ0,PZIZ0,PZAZ0,ZZSVZ0
!                 are not used in this call of LARCIN.

    IF (IWIS0 /= -999) CALL LARCIN(&
     &KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
     &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,KCUD,KHVI,LDHVSV,KFPASS,KBUF,KSTABUF,KBUFP &
     &,IWISA,IXLAG,IROT,LDDAORG,LDPLANE,LDNHDYN &
     &,LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP &
     &,LDQMQ,LDQMHQ,LDQMV,LDQMHV,LDQMVD,LDQMHVD &
     &,LDQMQ,LDQMHQ,LDGPO3,LDADVL,LDADVI,LDADVA,LL2TLFFM &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,KDLX &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,KINDLAT,PDLLAT,KRLATX &
     &,ZURL0,ZVRL0,ZWRL0,PX,ZX0 &
     &,PUL0,PVL0,ZUL0,ZVL0,PTL0,ZDUM,ZTL0,PQL0 &
     &,ZO3L0,ZLL0,ZIL0,ZAL0,PSVL0,PCL0,ZDUM &
     &,PSVDL0,ZSVDL0,PSPDL0,ZSPDL0,ZYL0 &
     &,PUZ0,PVZ0,PTZ0,PQZ0 &
     &,PO3Z0,PLZ0,PIZ0,PAZ0,ZSVZ0,PDUR,IPTX &
     &,PLON,PLAT &
     &,PR,PS &
     &,ZUF0,ZVF0,ZWF0,PDP0,ZDP0 &
     &,PU0,PV0,PT0,ZDUM,PQ0 &
     &,ZO30,ZL0,ZI0,ZA0,PSV0,PC0,ZDUM,PSVD0,PSPD0,ZY0 &
     &,PZUZ0,PZVZ0,PZTZ0,PZQZ0 &
     &,PZO3Z0,PZLZ0,PZIZ0,PZAZ0,ZZSVZ0)

  ENDIF

ENDDO

RETURN
END SUBROUTINE ELARMES
