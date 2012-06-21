SUBROUTINE LAPINEBTL(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX &
                 &,KBUF,LDSLPHY &
                 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PGNORDL,PGNORDM,PINDX,PINDY &
                 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9,PURL,PVRL,PWRL &
                 &,PX0,PX9 &
                 &,PUL9,PVL9,PTL9,PQL9,PO3L9 &
                 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
                 &,PSVL9,PCL9 &
                 &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
                 &,PURL5,PVRL5,PWRL5,PX05,PX95 &
                 &,PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95 &
                 &,PUL0,PVL0,PTL0,PCL0 &
                 &,PUL05,PVL05,PTL05,PCL05 &
                 &,PUT1,PVT1,PTT1,PQT1 &
                 &,PO3T1,PSVT1,PSPT1 &
                 &,PUT15,PVT15 &
                 &,PQX,PQY,PR,PS &
                 &,PDP0,PDP9,PU9,PV9,PT9,PQ9 &
                 &,PO39,PC9,PU0 &
                 &,PV0,PT0,PQ0,PC0,PWF &
                 &,PQX5,PQY5,PR5,PS5 &
                 &,PDP05,PDP95,PU95,PV95,PT95,PQ95,PO395 &
                 &,PU05,PV05,PT05,PQ05,PC05,PWF5 &
                 &,PUP9,PVP9,PTP9,PQP9,PO3P9 &
                 &,KL0,KLH0,PDLO &
                 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
                 &,PDLO5 &
                 &,PDLAT5,PCLA5,PDVER5,PVINTW5 &
                 &,PCOSCO,PSINCO,PCOPHI,PSINLA &
                 &,PLEV &
                 &,PCOSCO5,PSINCO5,PCOPHI5,PSINLA5 &
                 &,PLEV5 &
                 &,KDLX) 

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,&
            &NRLEVX   ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA     ,LSPL     ,LSPI     ,LSPA     ,LSPO3
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LVENIN   ,LNHDYN   ,LRPLANE  ,LCUD
USE YOMDYN   , ONLY : RCUDWM   ,NVLAG    ,NWLAG    ,&
            &NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,&
            &VMAX1    ,VMAX2    ,VESL     ,VETAON   ,&
            &VETAOX   ,LVADRES  ,LADVAMV  ,LADVF    ,LCORAN   ,&
            &LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
            &LQMHP    ,LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,&
            &LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
            &L2TLFF   ,LHVSV    ,LSETTLS  ,LELTRA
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
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS

#ifdef DOC
!**** *LAPINEBTL* - semi-LAgrangian scheme(Interpolation):
!                                          (tangent-linear version)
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
!        *CALL* *LAPINEBTL(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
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
!          PQL9    - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L9   - Quantity to interpolate at the origin point for
!                    ozone mixing ratio (EC).
!          PSVL9   - Quantity to interpolate at the origin point in the
!                    passive scalar equations.
!          PCL9    - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - W-component of the wind, to be interpolated.
!          PURL95  - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL95  - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PWRL5   - W-component of the wind for research of medium point.
!          PX05    - 2D quantity to interpolate at the medium point
!                    in the continuity equation or linearly at the
!                    departure point if NVLAG=3.
!          PX95    - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PTL95   - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PQL95   - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L95  - Quantity to interpolate at the origin point for
!                    ozone mixing ratio (EC).
!          PCL95   - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
! -----------------------------------------------------------------------
!          PUL0    - Quantity to interpolate at the medium point in the
!                    zonal wind equation.
!          PVL0    - Quantity to interpolate at the medium point in the
!                    meridional wind equation.
!          PTL0    - Quantity to interpolate at the medium point in the
!                    temperature equation.
!          PCL0    - 3D quantity to interpolate at the medium point in the
!                    continuity equation.
! ----------------------- trajectory variables --------------------------
!          PUL05   - Quantity to interpolate at the medium point in the
!                    zonal wind equation.
!          PVL05   - Quantity to interpolate at the medium point in the
!                    meridional wind equation.
!          PTL05   - Quantity to interpolate at the medium point in the
!                    temperature equation.
!          PCL05   - 3D quantity to interpolate at the medium point in the
!                    continuity equation.
! -----------------------------------------------------------------------

!        INPUT AND OUTPUT:
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PTT1    - t+dt temperature.
!          PQT1    - t+dt humidity.
!          PO3T1   - t+dt ozone mixing ratio.
!          PSVT1   - t+dt passive scalars.
!          PSPT1   - t+dt ground pressure term ps or ln(ps).
!          PUT15   - t+dt U-wind.  (trajectory)
!          PVT15   - t+dt V-wind.  (trajectory)
!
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
!       TRAJECTORY VARIABLES :
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sinus of the interpolation point geographical latitude.
!          PCOPHI5 - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.

!        WORKSPACE: work arrays put as dummy arguments only to save memory.
!          These quantities are used in 'CALL LARMES/ELARMES' or 'CALL LAINOR',
!          so see comments in these subroutines for meaning.

!          PSINCO    !! PSINCO5 for trajectory, etc.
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
!          PC9
!          PU0
!          PV0
!          PT0
!          PQ0
!          PC0
!          PWF

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LARMESTL - Computes the medium point coordinates then
!     ----------              interpolations at this point.
!                   [ELARMESTL] - idem for plane geometry.
!                   LAINORTL - Computes the origin point coordinates then
!                             interpolations at this point.
!                   LACONETL - Analytical computation of 2*Omega*Vec*r if
!                             LADVF=.T. and LCORAN=.T.
!                   LARCHETL
!                   Called by CALL_SL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/13
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDSLPHY




!     INPUT:
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KBUF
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
REAL_B,INTENT(IN) ::  PQL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3L9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PSVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVRL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PWRL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PX05   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX95   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL95  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL95  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL95  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQL95  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3L95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL95  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PULP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) :: PDLO (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(IN) :: KL0 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(IN) :: KLH0 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(IN) :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(IN) :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVINTW(KPROMA,NFLEVG,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,NFLEVG,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,NFLEVG,2:4)


!     INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) ::  PUT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PO3T1 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVT1 (KPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT) ::  PSPT1 (KPROMA)
REAL_B,INTENT(INOUT) ::  PUT15 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT15 (KPROMA,NFLEVG)

!     WORKSPACE:

!     trigonometric arrays.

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
REAL_B :: PSINCO5(KPROMA,NFLEVG)
REAL_B :: PCOSCO5(KPROMA,NFLEVG)
REAL_B :: PSINLA5(KPROMA,NFLEVG)
REAL_B :: PCOPHI5(KPROMA,NFLEVG)
REAL_B :: PLEV5  (KPROMA,NFLEVG)
REAL_B :: PQX5   (KPROMA,NFLEVG)
REAL_B :: PQY5   (KPROMA,NFLEVG)
REAL_B :: PR5    (KPROMA,NFLEVG)
REAL_B :: PS5    (KPROMA,NFLEVG)

!     interpolated quantities arrays.

REAL_B :: PDP0(KPROMA,NFLEVG)
REAL_B :: PDP9(KPROMA,NFLEVG)
REAL_B :: PU9 (KPROMA,NFLEVG)
REAL_B :: PV9 (KPROMA,NFLEVG)
REAL_B :: PT9 (KPROMA,NFLEVG)
REAL_B :: PQ9 (KPROMA,NFLEVG)
REAL_B :: PO39(KPROMA,NFLEVG)
REAL_B :: PC9 (KPROMA,NFLEVG)
REAL_B :: PU0 (KPROMA,NFLEVG)
REAL_B :: PV0 (KPROMA,NFLEVG)
REAL_B :: PT0 (KPROMA,NFLEVG)
REAL_B :: PQ0 (KPROMA,NFLEVG)
REAL_B :: PC0 (KPROMA,NFLEVG)
REAL_B :: PWF (KPROMA,NFLEVG)
REAL_B :: PDP05(KPROMA,NFLEVG)
REAL_B :: PDP95(KPROMA,NFLEVG)
REAL_B :: PU95 (KPROMA,NFLEVG)
REAL_B :: PV95 (KPROMA,NFLEVG)
REAL_B :: PT95 (KPROMA,NFLEVG)
REAL_B :: PQ95 (KPROMA,NFLEVG)
REAL_B :: PO395(KPROMA,NFLEVG)
REAL_B :: PC95 (KPROMA,NFLEVG)
REAL_B :: PU05 (KPROMA,NFLEVG)
REAL_B :: PV05 (KPROMA,NFLEVG)
REAL_B :: PT05 (KPROMA,NFLEVG)
REAL_B :: PQ05 (KPROMA,NFLEVG)
REAL_B :: PC05 (KPROMA,NFLEVG)
REAL_B :: PWF5 (KPROMA,NFLEVG)

REAL_B :: PUP9 (KPROMA,NFLEVG)
REAL_B :: PVP9 (KPROMA,NFLEVG)
REAL_B :: PTP9 (KPROMA,NFLEVG)
REAL_B :: PQP9 (KPROMA,NFLEVG)
REAL_B :: PO3P9(KPROMA,NFLEVG)

!     LOCAL:

!     interpolated quantities arrays.

REAL_B :: ZUZ9(KPROMA,NFLEVG)
REAL_B :: ZVZ9(KPROMA,NFLEVG)
REAL_B :: ZUZ95(KPROMA,NFLEVG)
REAL_B :: ZVZ95(KPROMA,NFLEVG)

!     geographical parameters.

REAL_B :: ZGMDTX(KPROMA)
REAL_B :: ZGMDTY(KPROMA)
REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)
REAL_B :: ZLON5(KPROMA,NFLEVG)
REAL_B :: ZLAT5(KPROMA,NFLEVG)

INTEGER_M :: IDLX(NFLEVG)
INTEGER_M :: ISTALAT(NDGSAH:NDGENH)

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:
!     interpolated quantities for physics tendencies

REAL_B ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICUDM, ICUDO, IGLGLO, IHVIM, IHVIO, IPTX, JGL, JLEV, JROF, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2TLFFO, LLADVA, LLADVI, LLADVL, LLADVO3, LLCUTRA, LLHVSV,&
           &LLSETTLS

!     LOCAL REAL SCALARS
REAL_B :: ZCOPHI, ZDEPI, ZDGUN, ZDGUX, ZDLUN, ZDLUX,&
          &ZDSTRET, ZDV, ZESGM, ZESGP, ZPHI, ZPIS2, &
          &ZPP, ZPP1, ZPP9, ZQQ, ZQQ1, ZQQ9, ZRR, ZSINX, &
          &ZSS, ZSV0, ZSVL0, ZTXO, ZTYO, ZUT1, ZVT1, ZSV9, &
          &ZCOPHI5, ZPHI5, ZPP5, ZPP95, ZQQ5, ZQQ95, &
          &ZRR5, ZSINX5, ZSS5, ZUT15, ZVT15


!              ---------------------------

ZDEPI  =_TWO_*RPI
ZPIS2  =_HALF_*RPI

ZDSTRET=_TWO_*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
 &MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=_ZERO_
  ZVP9(:,:)=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  IDLX(JLEV)=0
ENDDO

!     Dirty specification of LCUTRA:
LLCUTRA=.FALSE.

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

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
ENDIF

ZESGM=_ONE_-VESL
ZESGP=_ONE_+VESL

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

LLADVO3=LGPO3.OR.LSPO3
LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

CALL LAINORTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN &
           &,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
           &,NFPASS,KBUF,ISTALAT &
           &,NVLAG,NWLAG,NTLAG,LRPLANE &
           &,LDSLPHY,LLADVO3,LL2TLFFO &
           &,PURL9,PVRL9 &
           &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
           &,PO3L9,PSVL9,PCL9,PX9,PX0 &
           &,PURL95,PVRL95 &
           &,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95 &
           &,PO3L95,PCL95,PX95,PX05 &
           &,PINDX,PINDY,VETAF,VETAH,VETAON,VETAOX &
           &,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
           &,ZLON,ZLAT &
           &,PQX,PQY &
           &,PDP9,PDP0,PU9,PV9,PT9,PQ9 &
           &,PO39,ZSV9,PC9 &
           &,ZUZ9,ZVZ9 &
           &,ZLON5,ZLAT5 &
           &,PQX5,PQY5 &
           &,PDP95,PDP05,PU95,PV95,PT95,PQ95 &
           &,PO395,PC95,ZUZ95,ZVZ95 &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
           &,ZUP9,ZVP9,PTP9,PQP9,PO3P9 &
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
           &,PDLO5 &
           &,PDLAT5,PCLA5,PDVER5,PVINTW5)



!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.
!              ----------------------------------------------------

!        4.1   ADD CONTRIBUTIONS COMMON TO SLI AND SLNI SCHEMES.

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP5=PQX5(JROF,JLEV)*PGNORDM(JROF)-PQY5(JROF,JLEV)*PGNORDL(JROF)
    ZQQ5=PQY5(JROF,JLEV)*PGNORDM(JROF)+PQX5(JROF,JLEV)*PGNORDL(JROF)
    ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
    ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
    IF (NWLAG == 1) THEN
      ZRR5=PR5(JROF,JLEV)*PGNORDM(JROF)-PS5(JROF,JLEV)*PGNORDL(JROF)
      ZSS5=PS5(JROF,JLEV)*PGNORDM(JROF)+PR5(JROF,JLEV)*PGNORDL(JROF)
      ZRR=PR(JROF,JLEV)*PGNORDM(JROF)-PS(JROF,JLEV)*PGNORDL(JROF)
      ZSS=PS(JROF,JLEV)*PGNORDM(JROF)+PR(JROF,JLEV)*PGNORDL(JROF)
      IF (LADVF.AND.L2TLFF) THEN
        PUT15(JROF,JLEV)=PUT15(JROF,JLEV)&
         &+ZRR5*PU05(JROF,JLEV)+ZSS5*PV05(JROF,JLEV)&
         &+ZPP5*PU95(JROF,JLEV)+ZQQ5*PV95(JROF,JLEV)
        PVT15(JROF,JLEV)=PVT15(JROF,JLEV)&
         &-ZSS5*PU05(JROF,JLEV)+ZRR5*PV05(JROF,JLEV)&
         &-ZQQ5*PU95(JROF,JLEV)+ZPP5*PV95(JROF,JLEV)
      ENDIF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       &+ZRR*PU05(JROF,JLEV)+ZSS*PV05(JROF,JLEV)&
       &+ZRR5*PU0(JROF,JLEV)+ZSS5*PV0(JROF,JLEV)&
       &+ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
       &+ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       &-ZSS*PU05(JROF,JLEV)+ZRR*PV05(JROF,JLEV)&
       &-ZSS5*PU0(JROF,JLEV)+ZRR5*PV0(JROF,JLEV)&
       &-ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
       &-ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)
    ELSE
      IF (LADVF.AND.L2TLFF) THEN
        PUT15(JROF,JLEV)=PUT15(JROF,JLEV)&
         &+ZPP5*PU95(JROF,JLEV)+ZQQ5*PV95(JROF,JLEV)
        PVT15(JROF,JLEV)=PVT15(JROF,JLEV)&
         &-ZQQ5*PU95(JROF,JLEV)+ZPP5*PV95(JROF,JLEV)
      ENDIF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       &+ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
       &+ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       &-ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
       &-ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)
      IF( LDSLPHY ) THEN   !!! T/L NOT DONE !!!
        PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
        PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
      ENDIF
    ENDIF
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    IF (NTLAG == 1) THEN
      PTT1(JROF,JLEV) =PTT1(JROF,JLEV)+PT9(JROF,JLEV)+PT0(JROF,JLEV)
    ELSE
      PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PT9(JROF,JLEV)
    ENDIF
    PQT1(JROF,JLEV) =PQT1(JROF,JLEV)+PQ9(JROF,JLEV)
    IF(LGPO3.OR.LSPO3) THEN
      PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)+PO39(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

!DO JVAR=1,NFPASS
! DO JLEV=1,NFLEVG
!   DO JROF=KSTART,KPROF
!     PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)+ZSV9(JROF,JLEV,JVAR)
!   ENDDO
! ENDDO
!ENDDO

!        4.2   SPECIAL TREATMENT OF CORIOLIS TERM.

IF (LADVF.AND.LCORAN) THEN

  IF (LRPLANE) THEN    !!! T/L NOT DONE !!!

!*        calculation of LACONE done already in ELARCHE -> results are in
!         zlon, zlat tables.

    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PU9(JROF,JLEV) = ZLON(JROF,JLEV)
        PV9(JROF,JLEV) = ZLAT(JROF,JLEV)
      ENDDO
    ENDDO

  ELSE

    CALL LACONETL(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
     &,ZLON5,ZLAT5,PU95,PV95,ZLON,ZLAT,PU9,PV9)

  ENDIF

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=PQX5(JROF,JLEV)*PGNORDM(JROF)-PQY5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=PQY5(JROF,JLEV)*PGNORDM(JROF)+PQX5(JROF,JLEV)*PGNORDL(JROF)
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      IF (L2TLFF) THEN
        PUT15(JROF,JLEV)=PUT15(JROF,JLEV)&
         &+ZPP5*PU95(JROF,JLEV)+ZQQ5*PV95(JROF,JLEV)
        PVT15(JROF,JLEV)=PVT15(JROF,JLEV)&
         &-ZQQ5*PU95(JROF,JLEV)+ZPP5*PV95(JROF,JLEV)
      ENDIF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       &+ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
       &+ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       &-ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
       &-ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!     Works for the following configurations:
!      - 3TL SLI scheme, LADVF=.T., LCORAN=.T. or
!        2TL SL scheme, LADVF=.T., LCORAN=.T.,
!      - NWLAG=3.

IF (L2TLFF) THEN

  IF (LRPLANE) THEN   !!! T/L NOT DONE !!!

!         * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        ZPP9=PQX(JROF,JLEV)
        ZQQ9=PQY(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
!             * new estimate of trajectory wind:
        ZUT1=_HALF_*(&
         &ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
         &+ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))
        ZVT1=_HALF_*(&
         &-ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
         &-ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))
!             * subtract old estimate of advected Coriolis term:
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
!             * compute new origin point:
        ZTXO=PINDX(JROF)-_TWO_*ZUT1*ZGMDTX(JROF)
        ZTYO=PINDY(JROF)-_TWO_*ZVT1*ZGMDTY(JROF)
        ZLON(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
        ZLAT(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
        ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        PCOSCO(JROF,JLEV)=ZTXO*ZINEZV(JROF)+PINDX(JROF)*(_ONE_-ZINEZV(JROF))
        PSINCO(JROF,JLEV)=ZTYO*ZINEZV(JROF)+PINDY(JROF)*(_ONE_-ZINEZV(JROF))
      ENDDO
    ENDDO
!         * compute rotation matrix and Coriolis term at the new origin point.
    CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG &
     &,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PQX,PQY,ZLON,ZLAT)
    PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
    PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG)
!         * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
      ENDDO
    ENDDO

  ELSE

!         * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=PQX5(JROF,JLEV)*PGNORDM(JROF)-PQY5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=PQY5(JROF,JLEV)*PGNORDM(JROF)+PQX5(JROF,JLEV)*PGNORDL(JROF)
        ZPP95=PQX5(JROF,JLEV)
        ZQQ95=PQY5(JROF,JLEV)
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        ZPP9=PQX(JROF,JLEV)
        ZQQ9=PQY(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
!             * new estimate of trajectory wind:
        ZUT15=_HALF_*(&
         &ZPP1*PUT15(JROF,JLEV)+ZQQ1*PVT15(JROF,JLEV)&
         &+ZPP95*ZUZ95(JROF,JLEV)+ZQQ95*ZVZ95(JROF,JLEV))
        ZVT15=_HALF_*(&
         &-ZQQ1*PUT15(JROF,JLEV)+ZPP1*PVT15(JROF,JLEV)&
         &-ZQQ95*ZUZ95(JROF,JLEV)+ZPP95*ZVZ95(JROF,JLEV))
        ZUT1=_HALF_*(&
         &ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
         &+ZPP9*ZUZ95(JROF,JLEV)+ZQQ9*ZVZ95(JROF,JLEV)&
         &+ZPP95*ZUZ9(JROF,JLEV)+ZQQ95*ZVZ9(JROF,JLEV))
        ZVT1=_HALF_*(&
         &-ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
         &-ZQQ9*ZUZ95(JROF,JLEV)+ZPP9*ZVZ95(JROF,JLEV)&
         &-ZQQ95*ZUZ9(JROF,JLEV)+ZPP95*ZVZ9(JROF,JLEV))
!             * subtract old estimate of advected Coriolis term:
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         &-ZPP*PU95(JROF,JLEV)-ZQQ*PV95(JROF,JLEV)&
         &-ZPP5*PU9(JROF,JLEV)-ZQQ5*PV9(JROF,JLEV)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         &+ZQQ*PU95(JROF,JLEV)-ZPP*PV95(JROF,JLEV)&
         &+ZQQ5*PU9(JROF,JLEV)-ZPP5*PV9(JROF,JLEV)
!             * compute new origin point:
        ZPHI5=_HALF_*RTDT*SQRT(ZUT15*ZUT15+ZVT15*ZVT15)/RA
        ZCOPHI5=_ONE_-_HALF_*ZPHI5*ZPHI5
        ZSINX5=ZCOPHI5*RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)/RA
        PSINLA5(JROF,JLEV)=PGEMU(JROF)*(_TWO_*ZCOPHI5*ZCOPHI5-_ONE_)&
         &-ZVT15*PGSQM2(JROF)*ZSINX5
        PCOSCO5(JROF,JLEV)=PGSQM2(JROF)*(_TWO_*ZCOPHI5*ZCOPHI5-_ONE_)&
         &+ZVT15*PGEMU(JROF)*ZSINX5
        PSINCO5(JROF,JLEV)=-ZUT15*ZSINX5
        PCOPHI5(JROF,JLEV)=_TWO_*ZCOPHI5*ZCOPHI5-_ONE_
        ZPHI=_HALF_*RTDT*(ZUT1*ZUT15+ZVT1*ZVT15)&
         &/(RA*SQRT(ZUT15*ZUT15+ZVT15*ZVT15))
        ZCOPHI=-ZPHI*ZPHI5
        ZSINX=RTDT*(ZCOPHI*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)&
         &-ZCOPHI5*ZPHI*ZPHI5/3.0_JPRB)/RA
        PSINLA(JROF,JLEV)=PGEMU(JROF)*4.0_JPRB*ZCOPHI*ZCOPHI5&
         &-PGSQM2(JROF)*(ZVT1*ZSINX5+ZVT15*ZSINX)
        PCOSCO(JROF,JLEV)=PGSQM2(JROF)*4.0_JPRB*ZCOPHI*ZCOPHI5&
         &+PGEMU(JROF)*(ZVT1*ZSINX5+ZVT15*ZSINX)
        PSINCO(JROF,JLEV)=-ZUT1*ZSINX5-ZUT15*ZSINX
        PCOPHI(JROF,JLEV)=4.0_JPRB*ZCOPHI*ZCOPHI5
      ENDDO
    ENDDO
!         * compute rotation matrix and Coriolis term at the new origin point.
    CALL LARCHETL(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET &
     &,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI&
     &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,1&
     &,ZLON,ZLAT,PQX,PQY,ZLON5,ZLAT5,PQX5,PQY5)
    CALL LACONETL(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
     &,ZLON5,ZLAT5,PU95,PV95,ZLON,ZLAT,PU9,PV9)
!         * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=PQX5(JROF,JLEV)*PGNORDM(JROF)-PQY5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=PQY5(JROF,JLEV)*PGNORDM(JROF)+PQX5(JROF,JLEV)*PGNORDL(JROF)
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         &+ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
         &+ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         &-ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
         &-ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              ----------------------------------------------------

IF (NVLAG == 1) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSPT1(JROF)=PSPT1(JROF)+VDELB(JLEV)*&
       &(PDP9(JROF,JLEV)+PDP0(JROF,JLEV)+PC0(JROF,JLEV))
    ENDDO
  ENDDO

ELSEIF (NVLAG == 2.OR.NVLAG == 3) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSPT1(JROF)=PSPT1(JROF)+VDELB(JLEV)*(PDP9(JROF,JLEV)+PC9(JROF,JLEV))
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       6.    FINISH
!              ------

!     * Deallocation
IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

RETURN
END SUBROUTINE LAPINEBTL
