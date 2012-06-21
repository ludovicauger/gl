SUBROUTINE LAPINEAD(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX &
                 &,KBUF,LDSLPHY &
                 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PGNORDL,PGNORDM,PINDX,PINDY,PSLBUF1 &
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
                 &,PDP05,PDP95,PU95,PV95,PT95,PQ95,PO395 &
                 &,PU05,PV05,PT05,PQ05,PC05 &
                 &,PUP9,PVP9,PTP9,PQP9,PO3P9 &
                 &,PR5,PS5 &
                 &,PUF5,PVF5,PWF5 &
                 &,KL0,KLH0,PDLO &
                 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
                 &,PCOSCO,PSINCO,PCOPHI,PSINLA &
                 &,PLEV &
                 &,PCOSCO5,PSINCO5,PCOPHI5,PSINLA5 &
                 &,PLEV5 &
                 &,PCOSCO6,PSINCO6,PCOPHI6,PSINLA6 &
                 &,PLEV6 &
! === begin of obsolete SLNI3TL scheme ========================================
                 &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
                 &,KLOCK,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
            &NDLUXG   ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,&
            &NRLEVX   ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA     ,LSPL     ,LSPI     ,LSPA     ,LSPO3
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE  ,&
! === begin of obsolete SLNI3TL scheme ========================================
            &LVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,&
            &NTLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,&
            &VMAX1    ,VMAX2    ,VETAON   ,&
            &VETAOX   ,LADVAMV  ,LADVF    ,&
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
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NSLB1
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL

#ifdef DOC
!**** *LAPINEAD* - semi-LAgrangian scheme:(Interpolation)
!                                               (adjoint version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.

!           Remark: AD code matches with an old version of the direct + TL
!           code where "LAPINE" had not yen been splitted into LAPINEA+LAPINEB.
!           Rewriting (using LAPINEAAD+LAPINEBAD) and cleaning (especially
!           comments and declaration of dummy arguments) has to be done
!           in the future.

!**   Interface.
!     ----------
!        *CALL* *LAPINEAD(.....)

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
!          KBUFP   - position of the latitudes in the buffer.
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
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL95  - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL95  - V-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL5   - U-component of the wind for research of SL trajectory.
!          PVRL5   - V-component of the wind for research of SL trajectory.
!          PWRL5   - "etadot"-component of the wind for research of SL traj.
!          PX05    - second 2D quantity to interpolate linearly at 0
!                    in the continuity equation (NVLAG=3).
!          PX95    - 2D quantity to interpolate at O in the continuity equation.
!          PUL95   - Quantity to interpolate at O in the U-wind equation.
!          PVL95   - Quantity to interpolate at O in the V-wind equation.
!          PTL95   - Quantity to interpolate at O in the temperature equation.
!          PQL95   - Quantity to interpolate at O in the humidity equation.
!          PO3L95  - Quantity to interpolate at O in the ozone equation.
!          PCL95   - 3D quantity to interpolate at O in the continuity equation.
! ----------------------- trajectory variables --------------------------
!          PUL05   - second quantity to interpolate linearly at O
!                    in the U-wind equation (NWLAG=3).
!          PVL05   - second quantity to interpolate linearly at O
!                    in the V-wind equation (NWLAG=3).
!          PTL05   - second quantity to interpolate linearly at O
!                    in the temperature equation (NTLAG=3).
!          PCL05   - is used here for optimisations.
! -----------------------------------------------------------------------

!        INPUT AND OUTPUT:
!          PSLBUF1 - semi-Lagrangian buffers for interpolations.
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PTT1    - t+dt temperature.
!          PQT1    - t+dt humidity.
!          PO3T1   - t+dt ozone mixing ratio.
!          PSVT1   - t+dt passive scalars.
!          PSPT1   - t+dt ground pressure term ps or ln(ps).
!          PUT15   - t+dt U-wind.  (trajectory)
!          PVT15   - t+dt V-wind.  (trajectory)
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - "etadot"-component of the wind, to be interpolated.
!          PURL9   - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL9   - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL    - U-component of the wind for research of SL trajectory.
!          PVRL    - V-component of the wind for research of SL trajectory.
!          PWRL    - "etadot"-component of the wind for research of SL traj.
!          PX0     - second 2D quantity to interpolate linearly at 0
!                    in the continuity equation (NVLAG=3).
!          PX9     - 2D quantity to interpolate at O in the continuity equation.
!          PUL9    - Quantity to interpolate at O in the U-wind equation.
!          PVL9    - Quantity to interpolate at O in the V-wind equation.
!          PTL9    - Quantity to interpolate at O in the temperature equation.
!          PQL9    - Quantity to interpolate at O in the humidity equation.
!          PO3L9   - Quantity to interpolate at O in the ozone equation.
!          PSVL9   - Quantity to interpolate at O in the passive scalar eqns.
!          PCL9    - 3D quantity to interpolate at O in the continuity equation.
!          PUL0    - second quantity to interpolate linearly at O
!                    in the U-wind equation (NWLAG=3).
!          PVL0    - second quantity to interpolate linearly at O
!                    in the V-wind equation (NWLAG=3).
!          PTL0    - second quantity to interpolate linearly at O
!                    in the temperature equation (NTLAG=3).
!          PCL0    - is used here for optimisations.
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
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
! === begin of obsolete SLNI3TL scheme ========================================
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
! ===  end  of obsolete SLNI3TL scheme ========================================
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
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.

!        WORKSPACE: work arrays put as dummy arguments only to save memory.
!          These quantities are used in 'CALL LARMES/ELARMES' or 'CALL LAINOR',
!          so see comments in these subroutines for meaning.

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

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LAINOR   - Computes the origin point coordinates then
!     ----------              interpolations at this point.
!                   LARMESAD - Computes the medium point coordinates then
!                             interpolations at this point.
!                   [ELARMESAD] - idem for plane geometry.
!                   LAINORAD - Computes the origin point coordinates then
!                             interpolations at this point.
!                   LACONEAD - Analytical computation of 2*Omega*Vec*r if
!                             LADVF=.T.
!                   LARCHEAD

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/10/15
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-09 by C. Temperton: added PCL0 and PCL05 in call to
!                        LAINORAD (for improved vectorization in LARCINAD)
!                                           - also added NVSEP.
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL. 
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified Oct 2000 by M. Szczech: no LADVAMV test for ozon 
!        Modified Jul 2001 by K. YESSAD: update dummy arguments of LAINOR.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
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
INTEGER_M ::  KBUFP(NDGSAG:NDGENG)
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
REAL_B,INTENT(IN) ::  PUL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL05  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PULP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQLP9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3LP9(KASLB1,KFLDN:KFLDX,KBUF)

REAL_B,INTENT(OUT) :: PDLO (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(OUT) :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVINTW(KPROMA,NFLEVG,2:4)

! === begin of obsolete SLNI3TL scheme ========================================
INTEGER_M :: KDLX(NFLEVG)
! ===  end  of obsolete SLNI3TL scheme ========================================
INTEGER_M :: KLOCK(7)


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
REAL_B,INTENT(INOUT) ::  PSLBUF1(KASLB1,NFLDSLB1,NSLB1)
REAL_B,INTENT(INOUT) ::  PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PWRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PURL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVRL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PURL  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVRL  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PWRL  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PX0   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PX9   (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PQL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PO3L9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PSVL9 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCL0  (KASLB1,KFLDN:KFLDX,KBUF)

!     WORKSPACE:

!     trigonometric arrays.

REAL_B :: PSINCO(KPROMA,NFLEVG)
REAL_B :: PCOSCO(KPROMA,NFLEVG)
REAL_B :: PSINLA(KPROMA,NFLEVG)
REAL_B :: PCOPHI(KPROMA,NFLEVG)
REAL_B :: PLEV  (KPROMA,NFLEVG)
REAL_B :: PQX   (KPROMA,NFLEVG)
REAL_B :: PQY   (KPROMA,NFLEVG)
REAL_B :: PR    (KPROMA,NFLEVG)
REAL_B :: PS    (KPROMA,NFLEVG)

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

REAL_B :: PUP9 (KPROMA,NFLEVG)
REAL_B :: PVP9 (KPROMA,NFLEVG)
REAL_B :: PTP9 (KPROMA,NFLEVG)
REAL_B :: PQP9 (KPROMA,NFLEVG)
REAL_B :: PO3P9(KPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     LOCAL:

REAL_B :: ZDUM(KPROMA,NFLEVG)

!     trigonometric arrays.

REAL_B :: PSINCO5(KPROMA,NFLEVG,NITMP)
REAL_B :: PCOSCO5(KPROMA,NFLEVG,NITMP)
REAL_B :: PSINLA5(KPROMA,NFLEVG,NITMP)
REAL_B :: PCOPHI5(KPROMA,NFLEVG,NITMP)
REAL_B :: PLEV5  (KPROMA,NFLEVG,NITMP)
REAL_B :: ZP5    (KPROMA,NFLEVG)
REAL_B :: ZQ5    (KPROMA,NFLEVG)
REAL_B :: PR5    (KPROMA,NFLEVG,NITMP-1)
REAL_B :: PS5    (KPROMA,NFLEVG,NITMP-1)
REAL_B :: PSINCO6(KPROMA,NFLEVG)
REAL_B :: PCOSCO6(KPROMA,NFLEVG)
REAL_B :: PSINLA6(KPROMA,NFLEVG)
REAL_B :: PCOPHI6(KPROMA,NFLEVG)
REAL_B :: PLEV6  (KPROMA,NFLEVG)
REAL_B :: ZP7    (KPROMA,NFLEVG)
REAL_B :: ZQ7    (KPROMA,NFLEVG)
REAL_B :: ZSINCO7(KPROMA,NFLEVG)
REAL_B :: ZCOSCO7(KPROMA,NFLEVG)
REAL_B :: ZSINLA7(KPROMA,NFLEVG)
REAL_B :: ZCOPHI7(KPROMA,NFLEVG)
REAL_B :: ZLON7  (KPROMA,NFLEVG)
REAL_B :: ZLAT7  (KPROMA,NFLEVG)

!     interpolated quantities arrays.

REAL_B :: PUF5(KPROMA,NFLEVG,NITMP-1)
REAL_B :: PVF5(KPROMA,NFLEVG,NITMP-1)
REAL_B :: PWF5(KPROMA,NFLEVG,NITMP-1)
REAL_B :: ZU95(KPROMA,NFLEVG)
REAL_B :: ZV95(KPROMA,NFLEVG)
REAL_B :: ZU96(KPROMA,NFLEVG)
REAL_B :: ZV96(KPROMA,NFLEVG)
REAL_B :: ZU97(KPROMA,NFLEVG)
REAL_B :: ZV97(KPROMA,NFLEVG)
REAL_B :: ZUT15(KPROMA,NFLEVG)
REAL_B :: ZVT15(KPROMA,NFLEVG)
REAL_B :: ZZUZ9(KPROMA,NFLEVG)          ! to allow L2TLFF option
REAL_B :: ZZVZ9(KPROMA,NFLEVG)          ! to allow L2TLFF option
REAL_B :: ZZUZ95(KPROMA,NFLEVG)
REAL_B :: ZZVZ95(KPROMA,NFLEVG)

!     geographical parameters.

REAL_B :: ZGMDTX(KPROMA)
REAL_B :: ZGMDTY(KPROMA)
REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)
REAL_B :: ZLON5(KPROMA,NFLEVG)
REAL_B :: ZLAT5(KPROMA,NFLEVG)

INTEGER_M :: ISTALAT(NDGSAH:NDGENH)

!     interpolated quantities for physics tendencies

REAL_B ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLGLO, IHVIO,IPROMVC, JGL, JLEV, JROF,&
             &IVSEPC, IVSEPL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2TLFFO, LLADVA, LLADVFW, LLADVI, LLADVL, LLADVO3, LLHVSV,&
           &LLSETTLS, LLADJO, LLVERCOR, LLVSEP, LLHVO3,LLFULLIMP

!     LOCAL REAL SCALARS
REAL_B :: ZCOPH, ZDEPI, ZDGUN, ZDGUX, ZDLUN, ZDLUX,&
          &ZDSTRET, ZPHI, ZPIS2, &
          &ZPP, ZPP1, ZPP9, ZQQ, ZQQ1, ZQQ9, ZSINX, &
          &ZZUT1, ZZVT1, ZSV9, &
          &ZCOPH5, ZPHI5, ZPP5, ZPP95, ZQQ5, ZQQ95, &
          &ZSINX5, ZZUT15, ZZVT15
REAL_B :: ZSLBUF1

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEAD') CALL ABOR1('LAPINEAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:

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

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.TRUE.  ! tells LAINOR it's being called from LAPINEAD

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUNG,JPRB)
  ZDLUX=REAL(NDLUXG,JPRB)
  ZDGUN=REAL(NDGUNG,JPRB)
  ZDGUX=REAL(NDGUXG,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
     &(ZDLUX-PINDX(JROF))))*&
     &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
  ENDDO
ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO
!     ------------------------------------------------------------------

!     Zero local trig arrays:
ZLON(:,:)=_ZERO_
ZLAT(:,:)=_ZERO_

!     Zero input arrays used as work space:
PSINCO(:,:)=_ZERO_
PCOSCO(:,:)=_ZERO_
PSINLA(:,:)=_ZERO_
PCOPHI(:,:)=_ZERO_
PLEV(:,:)=_ZERO_
PQX(:,:)=_ZERO_
PQY(:,:)=_ZERO_
PR(:,:)=_ZERO_
PS(:,:)=_ZERO_

!     Zero interpolated quantities:
PDP0(:,:)=_ZERO_
PDP9(:,:)=_ZERO_
PU9(:,:)=_ZERO_
PV9(:,:)=_ZERO_
PT9(:,:)=_ZERO_
PQ9(:,:)=_ZERO_
IF (LGPO3.OR.LSPO3) THEN
  PO39(:,:)=_ZERO_
ENDIF
PC9(:,:)=_ZERO_
PU0(:,:)=_ZERO_
PV0(:,:)=_ZERO_
PT0(:,:)=_ZERO_
PQ0(:,:)=_ZERO_
PC0(:,:)=_ZERO_
PWF(:,:)=_ZERO_

ZZUZ9(:,:)=_ZERO_
ZZVZ9(:,:)=_ZERO_

IHVIO=0
LLHVSV=.FALSE.
LLADVO3=LGPO3.OR.LSPO3
LLADVL=.FALSE.
LLADVI=.FALSE.
LLADVA=.FALSE.
LLHVO3=.FALSE.
LLVSEP=.FALSE.
LLFULLIMP=.FALSE.
LLVERCOR=.FALSE.
LLADVFW=.FALSE.
IPROMVC=1

CALL LAINOR(LLFULLIMP &
           &,KASLB1,KPROMA,IPROMVC &
           &,KSTART,KPROF,NFLEVG,KFLDN,KFLDX &
           &,IHVIO,LLHVSV,LLHVO3,LLVSEP,LLADJO &
           &,LLVERCOR,LLADVFW &
           &,NFPASS,KBUF &
           &,NVLAG,NWLAG,NTLAG,NSVDLAG,NSPDLAG &
! === begin of obsolete SLNI3TL scheme ========================================
           &,LVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,LRPLANE,LNHDYN &
           &,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,LQMQ,LQMHQ &
           &,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD &
           &,LDSLPHY,LLADVO3,LLADVL,LLADVI,LLADVA,LL2TLFFO &
           &,PURL95,PVRL95 &
           &,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95 &
           &,PO3L95,ZSLBUF1,ZSLBUF1,ZSLBUF1,ZSLBUF1,PCL95,PX95 &
           &,ZSLBUF1,ZSLBUF1,ZSLBUF1,ZSLBUF1,ZSLBUF1 &
           &,ZSLBUF1 &
! === begin of obsolete SLNI3TL scheme ========================================
           &,ZDUM,ZDUM,ZDUM,ZDUM &
           &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,ZDUM,ZDUM,ZDUM &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI &
           &,RLOCEN,RMUCEN &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
! === begin of obsolete SLNI3TL scheme ========================================
           &,KDLX &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,PCOSCO6,PSINCO6,PSINLA6,PCOPHI6 &
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW,ZDUM,ZDUM &
           &,IVSEPC,IVSEPL &
           &,ZLON5,ZLAT5 &
           &,ZP5,ZQ5 &
           &,ZDUM,ZU95,ZV95,ZDUM,ZDUM &
           &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
           &,ZDUM &
           &,ZZUZ95,ZZVZ95 &
! === begin of obsolete SLNI3TL scheme ========================================
           &,ZDUM,ZDUM &
           &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,ZUP9,ZVP9,PTP9,PQP9,PO3P9,ZDUM,ZDUM,ZDUM &
           &,'LAINOR')

IF (L2TLFF) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      ZUT15(JROF,JLEV)=PUT15(JROF,JLEV) &
       &+ZPP5*ZU95(JROF,JLEV)+ZQQ5*ZV95(JROF,JLEV)
      ZVT15(JROF,JLEV)=PVT15(JROF,JLEV) &
       &+ZPP5*ZV95(JROF,JLEV)-ZQQ5*ZU95(JROF,JLEV)
!!    IF( LDSLPHY ) THEN
!!      PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
!!      PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
!!    ENDIF
    ENDDO
  ENDDO
  IF (LADVF) THEN

    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
     &,ZLON5,ZLAT5,ZU96,ZV96)

    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ZUT15(JROF,JLEV)=ZUT15(JROF,JLEV) &
         &+ZPP5*ZU96(JROF,JLEV)+ZQQ5*ZV96(JROF,JLEV)
        ZVT15(JROF,JLEV)=ZVT15(JROF,JLEV) &
         &-ZQQ5*ZU96(JROF,JLEV)+ZPP5*ZV96(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

!         * compute new origin point:
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      ZPP95=ZP5(JROF,JLEV)
      ZQQ95=ZQ5(JROF,JLEV)
      ZPP1=PGNORDM(JROF)
      ZQQ1=-PGNORDL(JROF)
!             * new estimate of trajectory wind:
      ZZUT15=_HALF_*(&
       &ZPP1*ZUT15(JROF,JLEV)+ZQQ1*ZVT15(JROF,JLEV)&
       &+ZPP95*ZZUZ95(JROF,JLEV)+ZQQ95*ZZVZ95(JROF,JLEV))
      ZZVT15=_HALF_*(&
       &-ZQQ1*ZUT15(JROF,JLEV)+ZPP1*ZVT15(JROF,JLEV)&
       &-ZQQ95*ZZUZ95(JROF,JLEV)+ZPP95*ZZVZ95(JROF,JLEV))
!             * compute new origin point:
      ZPHI5=_HALF_*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
      ZCOPH5=_ONE_-_HALF_*ZPHI5*ZPHI5
      ZSINX5=ZCOPH5*RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)/RA
      ZSINLA7(JROF,JLEV)=PGEMU(JROF)*(_TWO_*ZCOPH5*ZCOPH5-_ONE_)&
       &-ZZVT15*PGSQM2(JROF)*ZSINX5
      ZCOSCO7(JROF,JLEV)=PGSQM2(JROF)*(_TWO_*ZCOPH5*ZCOPH5-_ONE_)&
       &+ZZVT15*PGEMU(JROF)*ZSINX5
      ZSINCO7(JROF,JLEV)=-ZZUT15*ZSINX5
      ZCOPHI7(JROF,JLEV)=_TWO_*ZCOPH5*ZCOPH5-_ONE_
    ENDDO
  ENDDO
!         * compute rotation matrix and Coriolis term at the new origin point.
  CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET &
   &,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1,ZLON7,ZLAT7,ZP7,ZQ7)
  CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
   &,ZLON7,ZLAT7,ZU97,ZV97)

ENDIF

!     ------------------------------------------------------------------

!*       5.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              ----------------------------------------------------

IF (NVLAG == 2) THEN   !!! TL/AD not done !!!

ELSEIF (NVLAG == 3) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
       PDP9(JROF,JLEV)=PDP9(JROF,JLEV)+VDELB(JLEV)*PSPT1(JROF)
       PC9(JROF,JLEV)=PC9(JROF,JLEV)+VDELB(JLEV)*PSPT1(JROF)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.
!              ----------------------------------------------------

!     Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!     Works for the following configurations:
!      - 3TL SLI scheme, LADVF=.T. or
!        2TL SL scheme, LADVF=.T.,
!      - NWLAG=3.

IF (L2TLFF) THEN

  IF (LRPLANE) THEN   !!! TL/AD NOT DONE !!!

  ELSE

!         * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP7(JROF,JLEV)*PGNORDM(JROF)-ZQ7(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ7(JROF,JLEV)*PGNORDM(JROF)+ZP7(JROF,JLEV)*PGNORDL(JROF)
        PU9(JROF,JLEV)=PU9(JROF,JLEV)&
         &+ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)
        PV9(JROF,JLEV)=PV9(JROF,JLEV)&
         &+ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)
        ZPP=ZU97(JROF,JLEV)*PUT1(JROF,JLEV)&
         &+ZV97(JROF,JLEV)*PVT1(JROF,JLEV)
        ZQQ=ZV97(JROF,JLEV)*PUT1(JROF,JLEV)&
         &-ZU97(JROF,JLEV)*PVT1(JROF,JLEV)
        PQX(JROF,JLEV)=PQX(JROF,JLEV)&
         &+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
        PQY(JROF,JLEV)=PQY(JROF,JLEV)&
         &+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
      ENDDO
    ENDDO

!         * compute rotation matrix and Coriolis term at the new origin point.
    CALL LACONEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI &
     &,ZLON7,ZLAT7,ZU97,ZV97,ZLON,ZLAT,PU9,PV9)
    CALL LARCHEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET &
     &,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO,PSINCO,PSINLA,PCOPHI&
     &,ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1&
     &,ZLON,ZLAT,PQX,PQY,ZLON7,ZLAT7,ZP7,ZQ7)
    PU9(:,:)=_ZERO_
    PV9(:,:)=_ZERO_

!         * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ZPP95=ZP5(JROF,JLEV)
        ZQQ95=ZQ5(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
!             * new estimate of trajectory wind:
        ZZUT15=_HALF_*(&
         &ZPP1*ZUT15(JROF,JLEV)+ZQQ1*ZVT15(JROF,JLEV)&
         &+ZPP95*ZZUZ95(JROF,JLEV)+ZQQ95*ZZVZ95(JROF,JLEV))
        ZZVT15=_HALF_*(&
         &-ZQQ1*ZUT15(JROF,JLEV)+ZPP1*ZVT15(JROF,JLEV)&
         &-ZQQ95*ZZUZ95(JROF,JLEV)+ZPP95*ZZVZ95(JROF,JLEV))
!         * subtract old estimate of advected Coriolis term:
        ZUT15(JROF,JLEV)=ZUT15(JROF,JLEV)&
         &-ZPP5*ZU95(JROF,JLEV)-ZQQ5*ZV95(JROF,JLEV)
        ZVT15(JROF,JLEV)=ZVT15(JROF,JLEV)&
         &+ZQQ5*ZU95(JROF,JLEV)-ZPP5*ZV95(JROF,JLEV)
!         * compute new origin point:
        ZPHI5=_HALF_*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
        ZCOPH5=_ONE_-_HALF_*ZPHI5*ZPHI5
        ZSINX5=ZCOPH5*RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)/RA

!         * compute new origin point:
        ZCOPH=4.0_JPRB*ZCOPH5*PCOPHI(JROF,JLEV)
        ZZUT1=-ZSINX5*PSINCO(JROF,JLEV)
        ZSINX=-ZZUT15*PSINCO(JROF,JLEV)
        ZCOPH=ZCOPH+PGSQM2(JROF)*4.0_JPRB*ZCOPH5*PCOSCO(JROF,JLEV)
        ZZVT1=PGEMU(JROF)*ZSINX5*PCOSCO(JROF,JLEV)
        ZSINX=ZSINX+PGEMU(JROF)*ZZVT15*PCOSCO(JROF,JLEV)
        ZCOPH=ZCOPH+PGEMU(JROF)*4.0_JPRB*ZCOPH5*PSINLA(JROF,JLEV)
        ZZVT1=ZZVT1-PGSQM2(JROF)*ZSINX5*PSINLA(JROF,JLEV)
        ZSINX=ZSINX-PGSQM2(JROF)*ZZVT15*PSINLA(JROF,JLEV)
        ZCOPH=ZCOPH+RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)*ZSINX/RA
        ZPHI=-RTDT*(ZCOPH5*ZPHI5/3.0_JPRB)*ZSINX/RA
        ZPHI=ZPHI-ZPHI5*ZCOPH
        ZZUT1=ZZUT1+_HALF_*RTDT*ZZUT15*ZPHI/&
         &(RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))
        ZZVT1=ZZVT1+_HALF_*RTDT*ZZVT15*ZPHI/&
         &(RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))
!             * subtract old estimate of advected Coriolis term:
        PU9(JROF,JLEV) = PU9(JROF,JLEV) &
         & -ZPP5*PUT1(JROF,JLEV) +ZQQ5*PVT1(JROF,JLEV)
        PV9(JROF,JLEV) = PV9(JROF,JLEV) &
         & -ZQQ5*PUT1(JROF,JLEV) -ZPP5*PVT1(JROF,JLEV)
        ZPP=-ZU96(JROF,JLEV)*PUT1(JROF,JLEV) &
         & -ZV96(JROF,JLEV)*PVT1(JROF,JLEV)
        ZQQ=-ZV96(JROF,JLEV)*PUT1(JROF,JLEV) &
         & +ZU96(JROF,JLEV)*PVT1(JROF,JLEV)
!             * new estimate of trajectory wind:
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+_HALF_*(ZPP1*ZZUT1-ZQQ1*ZZVT1)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+_HALF_*(ZQQ1*ZZUT1+ZPP1*ZZVT1)
        ZPP9=_HALF_*(ZZUZ95(JROF,JLEV)*ZZUT1+ZZVZ95(JROF,JLEV)*ZZVT1)
        ZQQ9=_HALF_*(ZZVZ95(JROF,JLEV)*ZZUT1-ZZUZ95(JROF,JLEV)*ZZVT1)
        ZZUZ9(JROF,JLEV)=ZZUZ9(JROF,JLEV)&
         &+_HALF_*(ZPP95*ZZUT1-ZQQ95*ZZVT1)
        ZZVZ9(JROF,JLEV)=ZZVZ9(JROF,JLEV)&
         &+_HALF_*(ZQQ95*ZZUT1+ZPP95*ZZVT1)
!         * compute new origin point:
        PQX(JROF,JLEV)=PQX(JROF,JLEV)+ZPP9
        PQY(JROF,JLEV)=PQY(JROF,JLEV)+ZQQ9
        PQX(JROF,JLEV)=PQX(JROF,JLEV)&
         &+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
        PQY(JROF,JLEV)=PQY(JROF,JLEV)&
         &-PGNORDL(JROF)*ZPP+PGNORDM(JROF)*ZQQ
      ENDDO
    ENDDO

    PSINCO(:,:)=_ZERO_
    PCOSCO(:,:)=_ZERO_
    PSINLA(:,:)=_ZERO_
    PCOPHI(:,:)=_ZERO_

  ENDIF

ENDIF

IF (LADVF) THEN     !! LRPLANE version not done !!
!     First run LACONE on trajectory values: (=> ZU96,ZV96)
  CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
   &,RA,RPI,ZLON5,ZLAT5,ZU96,ZV96)
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      PU9(JROF,JLEV)=PU9(JROF,JLEV)&
       &+ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)
      PV9(JROF,JLEV)=PV9(JROF,JLEV)&
       &+ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)
      ZPP=ZU96(JROF,JLEV)*PUT1(JROF,JLEV)&
       &+ZV96(JROF,JLEV)*PVT1(JROF,JLEV)
      ZQQ=ZV96(JROF,JLEV)*PUT1(JROF,JLEV)&
       &-ZU96(JROF,JLEV)*PVT1(JROF,JLEV)
      PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
      PQY(JROF,JLEV)=PQY(JROF,JLEV)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
    ENDDO
  ENDDO
!       N.B. ZU95 and ZV95 are not altered by LACONEAD:
  CALL LACONEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
   &,RA,RPI,ZLON5,ZLAT5,ZU95,ZV95,ZLON,ZLAT,PU9,PV9)
  PU9(:,:)=_ZERO_
  PV9(:,:)=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
    PU9(JROF,JLEV)=PU9(JROF,JLEV)&
     &+ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)
    PV9(JROF,JLEV)=PV9(JROF,JLEV)&
     &+ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)
    ZPP=ZU95(JROF,JLEV)*PUT1(JROF,JLEV)&
     &+ZV95(JROF,JLEV)*PVT1(JROF,JLEV)
    ZQQ=ZV95(JROF,JLEV)*PUT1(JROF,JLEV)&
     &-ZU95(JROF,JLEV)*PVT1(JROF,JLEV)
    PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
    PQY(JROF,JLEV)=PQY(JROF,JLEV)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PT9(JROF,JLEV)=PT9(JROF,JLEV)+PTT1(JROF,JLEV)
    PQ9(JROF,JLEV)=PQ9(JROF,JLEV)+PQT1(JROF,JLEV)
    IF(LGPO3.OR.LSPO3) THEN
      PO39(JROF,JLEV)=PO39(JROF,JLEV)+PO3T1(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------
!      Restore:
PCOSCO6(KSTART:KPROF,:)=PCOSCO5(KSTART:KPROF,:,NITMP)
PSINCO6(KSTART:KPROF,:)=PSINCO5(KSTART:KPROF,:,NITMP)
PSINLA6(KSTART:KPROF,:)=PSINLA5(KSTART:KPROF,:,NITMP)
PCOPHI6(KSTART:KPROF,:)=PCOPHI5(KSTART:KPROF,:,NITMP)
PLEV6  (KSTART:KPROF,:)=PLEV5  (KSTART:KPROF,:,NITMP)

CALL LAINORAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN &
           &,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG &
           &,NFPASS,KBUF,ISTALAT,KBUFP,NVSEPC,NVSEPL &
           &,NVLAG,NWLAG,NTLAG,LRPLANE &
           &,LDSLPHY,LLADVO3,LL2TLFFO &
           &,NFLDSLB1,NSLB1,PSLBUF1 &
           &,PURL9,PVRL9 &
           &,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9 &
           &,PO3L9,PSVL9,PCL9,PCL0,PX9,PX0 &
           &,PURL95,PVRL95 &
           &,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PQL95 &
           &,PO3L95,PCL95,PCL05,PX95,PX05 &
           &,PINDX,PINDY,VETAF,VETAH,VETAON,VETAOX &
           &,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
           &,PCOSCO6,PSINCO6,PSINLA6,PCOPHI6,PLEV6 &
           &,ZLON,ZLAT,PQX,PQY &
           &,PDP9,PDP0,PU9,PV9,PT9,PQ9 &
           &,PO39,ZSV9,PC9 &
           &,ZZUZ9,ZZVZ9 &
           &,ZLON5,ZLAT5 &
           &,ZP5,ZQ5 &
           &,PDP95,PDP05,PU95,PV95,PT95,PQ95 &
           &,PO395,PC95,ZZUZ95,ZZVZ95 &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
           &,ZUP9,ZVP9,PTP9,PQP9,PO3P9 &
           &,KLOCK,'LAINORAD')

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
IF (LRPLANE) THEN    !!! TL/AD NOT DONE !!!

ELSE

  CALL LARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH &
   &,NDGENH,KFLDN,KFLDX &
   &,NDLUNG,NDLUXG,NDGUNG,NDGUXG &
   &,NFPASS,NULOUT,KBUF,ISTALAT,KBUFP,NVSEPC,NVSEPL &
   &,NVLAG,NWLAG,NTLAG &
   &,NITMP,LRPLANE,LLSETTLS,LELTRA,LLADVO3 &
   &,NFLDSLB1,NSLB1,PSLBUF1 &
   &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
   &,PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5 &
   &,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
   &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
   &,RDTSA,RDTS62,RDTS22,RTDT &
   &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
   &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PGNORDL,PGNORDM &
   &,ZLON,ZLAT &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
   &,PR,PS &
   &,PWF &
   &,ZLON5,ZLAT5 &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
   &,PR5,PS5 &
   &,PUF5,PVF5,PWF5 &
   &,KLOCK,'LARMESAD')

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
END SUBROUTINE LAPINEAD
