SUBROUTINE LAPINEAD(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX,&
 & LDSLPHY,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,PSLBUF1,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,PURL,PVRL,PWRL,&
 & PX0,PX9,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PCL9,&
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,&
 & PURL5,PVRL5,PWRL5,PX05,PX95,&
 & PUL95,PVL95,PTL95,PGFLL95,PCL95,&
 & PUL0,PVL0,PTL0,PCL0,&
 & PUL05,PVL05,PTL05,PCL05,&
 & PUT1,PVT1,PTT1,PGFLT1,&
 & PSPT1,&
 & PUT15,PVT15,&
 & PQX,PQY,PR,PS,&
 & PDP9,PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & PWF,&
 & PDP95,PU95,PV95,PT95,PGFL95,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & PR5,PS5,&
 & PUF5,PVF5,PWF5,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,&
 & PCOSCO,PSINCO,PCOPHI,PSINLA,&
 & PLEV,&
 & PCOSCO5,PSINCO5,PCOPHI5,PSINLA5,&
 & PLEV5,&
 & PCOSCO6,PSINCO6,PCOPHI6,PSINLA6,&
 & PLEV6,&
 & KLOCK,CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
 & NDLUXG   ,NFLEVG   ,NDGSAH   ,NDGENH   ,&
 & NRLEVX  
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,&
 & NTLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,VETAON   ,&
 & VETAOX   ,LADVF    ,&
 & LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
 & LQMHP    ,&
 & LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
 & L2TLFF   ,LSETTLS  ,LELTRA  
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VDELB    ,VETAF    ,&
 & VCUICO   ,NVAUTF   ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
 & RC2P1    ,RC2M1    ,VRLEVX   ,VRDETAH  
USE YOMCVER  , ONLY : LVERTFE
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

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
!          PX95    - 2D quantity to interpolate at O in the continuity equation
!          PUL95   - Quantity to interpolate at O in the U-wind equation.
!          PVL95   - Quantity to interpolate at O in the V-wind equation.
!          PTL95   - Quantity to interpolate at O in the temperature equation.
!          PGFLL95 - Quantity to interpolate at O GFL
!          PCL95   - 3D quantity to interpolate at O in the continuity equation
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
!          PGFLT1  - t+dt GFL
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
!          PX9     - 2D quantity to interpolate at O in the continuity equation
!          PUL9    - Quantity to interpolate at O in the U-wind equation.
!          PVL9    - Quantity to interpolate at O in the V-wind equation.
!          PTL9    - Quantity to interpolate at O in the temperature equation.
!          PGFLL9  - Quantity to interpolate at O GFL
!          PCL9    - 3D quantity to interpolate at O in the continuity equation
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
!          PDP9
!          PU9
!          PV9
!          PT9
!          PGFL9
!          PC9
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

! Modifications
! -------------
!   Original : 99/10/15
!   Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                      when NVLAG=3 (contained zero!)
!   Modified 00-02-09 by C. Temperton: added PCL0 and PCL05 in call to
!                   LAINORAD (for improved vectorization in LARCINAD)
!                                      - also added NVSEP.
!   Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL. 
!   Modified August 2000 by Deborah Salmond to split into _traj and _int
!   Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!   Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!   Modified 2000-12  by A. Untch: vertical finite element scheme
!   Modified Oct 2000 by M. Szczech: no LADVAMV test for ozon 
!   Modified Jul 2001 by K. YESSAD: update dummy arguments of LAINOR.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   16-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!------------------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KSTGLO ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1,NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PX0(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PX9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PULP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVLP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTLP9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLLP9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PWRL5(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                 :: PX05(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)   :: PGFLL95(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(KPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL9(KPROMA,NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PC9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFL95(KPROMA,NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)                  :: PUP9(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVP9(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLP9(KPROMA,NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF5(KPROMA,NFLEVG,NITMP-1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,NFLEVG,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO6(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO6(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI6(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA6(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV6(KPROMA,NFLEVG) 
INTEGER(KIND=JPIM)               :: KLOCK(7) ! Argument NOT used
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

!     trigonometric arrays.

REAL(KIND=JPRB) :: ZP5    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQ5    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZP7    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQ7    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSINCO7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCOSCO7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSINLA7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCOPHI7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLON7  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLAT7  (KPROMA,NFLEVG)

!     interpolated quantities arrays.

REAL(KIND=JPRB) :: ZU95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZU96(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV96(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZU97(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV97(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUT15(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVT15(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZZUZ9(KPROMA,NFLEVG)          ! to allow L2TLFF option
REAL(KIND=JPRB) :: ZZVZ9(KPROMA,NFLEVG)          ! to allow L2TLFF option
REAL(KIND=JPRB) :: ZZUZ95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZZVZ95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: Z_PC95 (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUM(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPT1(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPTO(KPROMA,NFLEVG+1)

!     geographical parameters.

REAL(KIND=JPRB) :: ZGMDTX(KPROMA)
REAL(KIND=JPRB) :: ZGMDTY(KPROMA)
REAL(KIND=JPRB) :: ZINEZV(KPROMA)
REAL(KIND=JPRB) :: ZLON(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLAT(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)
REAL(KIND=JPRB) :: ZLON5(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLAT5(KPROMA,NFLEVG)

!     interpolated quantities for physics tendencies

REAL(KIND=JPRB) ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)

!     miscellaneous

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: IGLGLO, IHVIO,IPROMVC, JGL, JLEV, JROF,&
 & IVSEPC, IVSEPL,JGFL  
INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: IXLAG(6)

LOGICAL :: LL2TLFFO,  LLADVFW, &
 & LLSETTLS, LLADJO, LLVERCOR, LLVSEP  

REAL(KIND=JPRB) :: ZCOPH, ZDEPI, ZDGUN, ZDGUX, ZDLUN, ZDLUX,&
 & ZDSTRET, ZPHI, ZPIS2, &
 & ZPP, ZPP1, ZPP9, ZQQ, ZQQ1, ZQQ9, ZSINX, &
 & ZZUT1, ZZVT1, &
 & ZCOPH5, ZPHI5, ZPP5, ZPP95, ZQQ5, ZQQ95, &
 & ZSINX5, ZZUT15, ZZVT15  
REAL(KIND=JPRB) :: ZSLBUF1(1,1)
REAL(KIND=JPRB), ALLOCATABLE :: ZVINTWS(:,:,:),ZVDERW(:,:,:,:),ZHVW(:,:,:)

CHARACTER (LEN = 1) ::  CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lacone.intfb.h"
#include "laconead.intfb.h"
#include "larcin5.intfb.h"
#include "lainorad.intfb.h"
#include "larche.intfb.h"
#include "larchead.intfb.h"
#include "larmesad.intfb.h"
#include "verintad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEAD') CALL ABOR1('LAPINEAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:

ZDEPI  =2.0_JPRB*RPI
ZPIS2  =0.5_JPRB*RPI

ZDSTRET=2.0_JPRB*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=0.0_JPRB
  ZVP9(:,:)=0.0_JPRB
ENDIF

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.TRUE.  ! tells LAINOR it's being called from LAPINEAD

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUNG,JPRB)
  ZDLUX=REAL(NDLUXG,JPRB)
  ZDGUN=REAL(NDGUNG,JPRB)
  ZDGUX=REAL(NDGUXG,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
     & (ZDLUX-PINDX(JROF))))*&
     & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))  
  ENDDO
ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO
!     ------------------------------------------------------------------

!     Zero local trig arrays:
ZLON(:,:)=0.0_JPRB
ZLAT(:,:)=0.0_JPRB

!     Zero input arrays used as work space:
PSINCO(:,:)=0.0_JPRB
PCOSCO(:,:)=0.0_JPRB
PSINLA(:,:)=0.0_JPRB
PCOPHI(:,:)=0.0_JPRB
PLEV(:,:)=0.0_JPRB
PQX(:,:)=0.0_JPRB
PQY(:,:)=0.0_JPRB
PR(:,:)=0.0_JPRB
PS(:,:)=0.0_JPRB

!     Zero interpolated quantities:
PDP9(:,:)=0.0_JPRB
PU9(:,:)=0.0_JPRB
PV9(:,:)=0.0_JPRB
PT9(:,:)=0.0_JPRB
PGFL9(:,:,:)=0.0_JPRB
PC9(:,:)=0.0_JPRB
PWF(:,:)=0.0_JPRB

ZZUZ9(:,:)=0.0_JPRB
ZZVZ9(:,:)=0.0_JPRB

IHVIO=0
ALLOCATE(ZVINTWS(KPROMA,NFLEVG,1:4))
ALLOCATE(ZVDERW(KPROMA,NFLEVG,2*IHVIO,2*IHVIO))
ALLOCATE(ZHVW(KPROMA,NFLEVG,4*IHVIO))

LLVSEP=.FALSE.
LLVERCOR=.FALSE.
LLADVFW=.FALSE.
IPROMVC=1
CLCONF='A'

IWISA=4

IXLAG(1)=NVLAG
IXLAG(2)=NTLAG
IXLAG(4)=NWLAG
IXLAG(5)=NSVDLAG
IXLAG(6)=NSPDLAG

IROT=1

CALL LARCIN5(CLCONF,&
 & KASLB1,KPROMA,IPROMVC,&
 & KSTART,KPROF,NFLEVG,KFLDN,KFLDX,&
 & IHVIO,LLVSEP,&
 & LLVERCOR,LLADVFW,&
 & IWISA,IXLAG,IROT,LRPLANE,LNHDYN,&
 & LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,&
 & LQMVD,LQMHVD,LQMPD,LQMHPD,&
 & LDSLPHY,LL2TLFFO,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI,&
 & RLOCEN,RMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO6,PSINCO6,PSINLA6,PCOPHI6,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,ZVINTWS,ZVDERW,ZHVW,&
 & PURL95,PVRL95,PX95,&
 & PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,&
 & ZSLBUF1,PCL95,&
 & ZSLBUF1,ZSLBUF1,ZSLBUF1,ZSLBUF1,ZSLBUF1,ZSLBUF1,&
 & ZSLBUF1,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & ZSLBUF1,ZSLBUF1,ZSLBUF1,&
 & ZDUM,&
 & IVSEPC,IVSEPL,&
 & ZLON5,ZLAT5,ZP5,ZQ5,&
 & ZDUM,ZU95,ZV95,ZDUM,&
 & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
 & ZDUM,&
 & ZZUZ95,ZZVZ95,&
 & ZUP9,ZVP9,PTP9,PGFLP9,&
 & ZDUM,ZDUM,ZDUM,&
 & 'LARCIN5')  

DEALLOCATE(ZVINTWS)
DEALLOCATE(ZVDERW)
DEALLOCATE(ZHVW)

IF (L2TLFF) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      ZUT15(JROF,JLEV)=PUT15(JROF,JLEV) &
       & +ZPP5*ZU95(JROF,JLEV)+ZQQ5*ZV95(JROF,JLEV)  
      ZVT15(JROF,JLEV)=PVT15(JROF,JLEV) &
       & +ZPP5*ZV95(JROF,JLEV)-ZQQ5*ZU95(JROF,JLEV)  
!!    IF( LDSLPHY ) THEN
!!      PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
!!      PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
!!    ENDIF
    ENDDO
  ENDDO
  IF (LADVF) THEN

    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & ZLON5,ZLAT5,ZU96,ZV96)  

    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ZUT15(JROF,JLEV)=ZUT15(JROF,JLEV) &
         & +ZPP5*ZU96(JROF,JLEV)+ZQQ5*ZV96(JROF,JLEV)  
        ZVT15(JROF,JLEV)=ZVT15(JROF,JLEV) &
         & -ZQQ5*ZU96(JROF,JLEV)+ZPP5*ZV96(JROF,JLEV)  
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
      ZZUT15=0.5_JPRB*(&
       & ZPP1*ZUT15(JROF,JLEV)+ZQQ1*ZVT15(JROF,JLEV)&
       & +ZPP95*ZZUZ95(JROF,JLEV)+ZQQ95*ZZVZ95(JROF,JLEV))  
      ZZVT15=0.5_JPRB*(&
       & -ZQQ1*ZUT15(JROF,JLEV)+ZPP1*ZVT15(JROF,JLEV)&
       & -ZQQ95*ZZUZ95(JROF,JLEV)+ZPP95*ZZVZ95(JROF,JLEV))  
!             * compute new origin point:
      ZPHI5=0.5_JPRB*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
      ZCOPH5=1.0_JPRB-0.5_JPRB*ZPHI5*ZPHI5
      ZSINX5=ZCOPH5*RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)/RA
      ZSINLA7(JROF,JLEV)=PGEMU(JROF)*(2.0_JPRB*ZCOPH5*ZCOPH5-1.0_JPRB)&
       & -ZZVT15*PGSQM2(JROF)*ZSINX5  
      ZCOSCO7(JROF,JLEV)=PGSQM2(JROF)*(2.0_JPRB*ZCOPH5*ZCOPH5-1.0_JPRB)&
       & +ZZVT15*PGEMU(JROF)*ZSINX5  
      ZSINCO7(JROF,JLEV)=-ZZUT15*ZSINX5
      ZCOPHI7(JROF,JLEV)=2.0_JPRB*ZCOPH5*ZCOPH5-1.0_JPRB
    ENDDO
  ENDDO
!         * compute rotation matrix and Coriolis term at the new origin point.
  CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
   & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1,ZLON7,ZLAT7,ZP7,ZQ7)  
  CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
   & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
   & ZLON7,ZLAT7,ZU97,ZV97)  

ENDIF

!     ------------------------------------------------------------------

!*       5.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              ----------------------------------------------------

IF (NVLAG == 2) THEN   !!! TL/AD not done !!!

ELSEIF (NVLAG == 3) THEN

  IF(LVERTFE) THEN
    ZSPTO(KSTART:KPROF,1:NFLEVG)=0.0_JPRB
    ZSPTO(KSTART:KPROF,NFLEVG+1)=PSPT1(KSTART:KPROF)
    CALL VERINTAD(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PC9(JROF,JLEV)=PC9(JROF,JLEV)&
         & +VDELB(JLEV)*VRDETAH(JLEV)*ZSPT1(JROF,JLEV)  
        PDP9(JROF,JLEV)=PDP9(JROF,JLEV)&
         & +VDELB(JLEV)*VRDETAH(JLEV)*ZSPT1(JROF,JLEV)  
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PDP9(JROF,JLEV)=PDP9(JROF,JLEV)+VDELB(JLEV)*PSPT1(JROF)
        PC9(JROF,JLEV)=PC9(JROF,JLEV)+VDELB(JLEV)*PSPT1(JROF)
      ENDDO
    ENDDO
  ENDIF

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
         & +ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
        PV9(JROF,JLEV)=PV9(JROF,JLEV)&
         & +ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
        ZPP=ZU97(JROF,JLEV)*PUT1(JROF,JLEV)&
         & +ZV97(JROF,JLEV)*PVT1(JROF,JLEV)  
        ZQQ=ZV97(JROF,JLEV)*PUT1(JROF,JLEV)&
         & -ZU97(JROF,JLEV)*PVT1(JROF,JLEV)  
        PQX(JROF,JLEV)=PQX(JROF,JLEV)&
         & +PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ  
        PQY(JROF,JLEV)=PQY(JROF,JLEV)&
         & +PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP  
      ENDDO
    ENDDO

!         * compute rotation matrix and Coriolis term at the new origin point.
    CALL LACONEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & ZLON7,ZLAT7,ZU97,ZV97,ZLON,ZLAT,PU9,PV9)  
    CALL LARCHEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
     & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,&
     & ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1,&
     & ZLON,ZLAT,PQX,PQY,ZLON7,ZLAT7,ZP7,ZQ7)  
    PU9(:,:)=0.0_JPRB
    PV9(:,:)=0.0_JPRB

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
        ZZUT15=0.5_JPRB*(&
         & ZPP1*ZUT15(JROF,JLEV)+ZQQ1*ZVT15(JROF,JLEV)&
         & +ZPP95*ZZUZ95(JROF,JLEV)+ZQQ95*ZZVZ95(JROF,JLEV))  
        ZZVT15=0.5_JPRB*(&
         & -ZQQ1*ZUT15(JROF,JLEV)+ZPP1*ZVT15(JROF,JLEV)&
         & -ZQQ95*ZZUZ95(JROF,JLEV)+ZPP95*ZZVZ95(JROF,JLEV))  
!         * subtract old estimate of advected Coriolis term:
        ZUT15(JROF,JLEV)=ZUT15(JROF,JLEV)&
         & -ZPP5*ZU95(JROF,JLEV)-ZQQ5*ZV95(JROF,JLEV)  
        ZVT15(JROF,JLEV)=ZVT15(JROF,JLEV)&
         & +ZQQ5*ZU95(JROF,JLEV)-ZPP5*ZV95(JROF,JLEV)  
!         * compute new origin point:
        ZPHI5=0.5_JPRB*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
        ZCOPH5=1.0_JPRB-0.5_JPRB*ZPHI5*ZPHI5
        ZSINX5=ZCOPH5*RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)/RA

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
        ZCOPH=ZCOPH+RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)*ZSINX/RA
        ZPHI=-RTDT*(ZCOPH5*ZPHI5/3.0_JPRB)*ZSINX/RA
        ZPHI=ZPHI-ZPHI5*ZCOPH
        ZZUT1=ZZUT1+0.5_JPRB*RTDT*ZZUT15*ZPHI/&
         & (RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))  
        ZZVT1=ZZVT1+0.5_JPRB*RTDT*ZZVT15*ZPHI/&
         & (RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))  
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
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+0.5_JPRB*(ZPP1*ZZUT1-ZQQ1*ZZVT1)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+0.5_JPRB*(ZQQ1*ZZUT1+ZPP1*ZZVT1)
        ZPP9=0.5_JPRB*(ZZUZ95(JROF,JLEV)*ZZUT1+ZZVZ95(JROF,JLEV)*ZZVT1)
        ZQQ9=0.5_JPRB*(ZZVZ95(JROF,JLEV)*ZZUT1-ZZUZ95(JROF,JLEV)*ZZVT1)
        ZZUZ9(JROF,JLEV)=ZZUZ9(JROF,JLEV)&
         & +0.5_JPRB*(ZPP95*ZZUT1-ZQQ95*ZZVT1)  
        ZZVZ9(JROF,JLEV)=ZZVZ9(JROF,JLEV)&
         & +0.5_JPRB*(ZQQ95*ZZUT1+ZPP95*ZZVT1)  
!         * compute new origin point:
        PQX(JROF,JLEV)=PQX(JROF,JLEV)+ZPP9
        PQY(JROF,JLEV)=PQY(JROF,JLEV)+ZQQ9
        PQX(JROF,JLEV)=PQX(JROF,JLEV)&
         & +PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ  
        PQY(JROF,JLEV)=PQY(JROF,JLEV)&
         & -PGNORDL(JROF)*ZPP+PGNORDM(JROF)*ZQQ  
        PSINCO(JROF,JLEV)=0.0_JPRB
        PCOSCO(JROF,JLEV)=0.0_JPRB
        PSINLA(JROF,JLEV)=0.0_JPRB
        PCOPHI(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO

  ENDIF

ENDIF

IF (LADVF) THEN     !! LRPLANE version not done !!
!     First run LACONE on trajectory values: (=> ZU96,ZV96)
  CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
   & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,&
   & RA,RPI,ZLON5,ZLAT5,ZU96,ZV96)  
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      PU9(JROF,JLEV)=PU9(JROF,JLEV)&
       & +ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
      PV9(JROF,JLEV)=PV9(JROF,JLEV)&
       & +ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
      ZPP=ZU96(JROF,JLEV)*PUT1(JROF,JLEV)&
       & +ZV96(JROF,JLEV)*PVT1(JROF,JLEV)  
      ZQQ=ZV96(JROF,JLEV)*PUT1(JROF,JLEV)&
       & -ZU96(JROF,JLEV)*PVT1(JROF,JLEV)  
      PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
      PQY(JROF,JLEV)=PQY(JROF,JLEV)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
    ENDDO
  ENDDO
!       N.B. ZU95 and ZV95 are not altered by LACONEAD:
  CALL LACONEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
   & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,&
   & RA,RPI,ZLON5,ZLAT5,ZU95,ZV95,ZLON,ZLAT,PU9,PV9)  
  PU9(:,:)=0.0_JPRB
  PV9(:,:)=0.0_JPRB
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
    PU9(JROF,JLEV)=PU9(JROF,JLEV)&
     & +ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
    PV9(JROF,JLEV)=PV9(JROF,JLEV)&
     & +ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
    ZPP=ZU95(JROF,JLEV)*PUT1(JROF,JLEV)&
     & +ZV95(JROF,JLEV)*PVT1(JROF,JLEV)  
    ZQQ=ZV95(JROF,JLEV)*PUT1(JROF,JLEV)&
     & -ZU95(JROF,JLEV)*PVT1(JROF,JLEV)  
    PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
    PQY(JROF,JLEV)=PQY(JROF,JLEV)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PT9(JROF,JLEV)=PT9(JROF,JLEV)+PTT1(JROF,JLEV)
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFL9(JROF,JLEV,JGFL)=PGFL9(JROF,JLEV,JGFL)+ &
         & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
      ENDDO
    ENDDO
  ENDIF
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

CALL LAINORAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN,&
 & KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & ISTALAT,NVSEPC,NVSEPL,&
 & NVLAG,NWLAG,NTLAG,LRPLANE,&
 & LDSLPHY,LL2TLFFO,&
 & NFLDSLB1,PSLBUF1,&
 & PURL9,PVRL9,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,&
 & PCL9,PCL0,PX9,PX0,&
 & PURL95,PVRL95,&
 & PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,&
 & PCL95,PCL05,PX95,PX05,&
 & PINDX,PINDY,VETAF,VETAH,VETAON,VETAOX,&
 & NVAUTF,VCUICO,NRLEVX,VRLEVX,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
 & RIPI1(NDGSAH),RIPI2(NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO6,PSINCO6,PSINLA6,PCOPHI6,PLEV6,&
 & ZLON,ZLAT,PQX,PQY,&
 & PDP9,PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & ZZUZ9,ZZVZ9,&
 & ZLON5,ZLAT5,&
 & ZP5,ZQ5,&
 & PDP95,PU95,PV95,PT95,PGFL95,&
 & Z_PC95,ZZUZ95,ZZVZ95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & ZUP9,ZVP9,PTP9,PGFLP9,&
 & KLOCK,'LAINORAD')  

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
IF (LRPLANE) THEN    !!! TL/AD NOT DONE !!!

ELSE

  CALL LARMESAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,NFLEVG,NDGSAH,&
   & NDGENH,KFLDN,KFLDX,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,NVSEPC,NVSEPL,&
   & NVLAG,NWLAG,NTLAG,&
   & NITMP,LRPLANE,LLSETTLS,LELTRA,&
   & NFLDSLB1,PSLBUF1,&
   & PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL,&
   & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
   & VETAF,VETAH,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
   & RDTSA,RDTS62,RDTS22,RTDT,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH),&
   & RIPI1(NDGSAH),RIPI2(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PGNORDL,PGNORDM,&
   & ZLON,ZLAT,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
   & PR,PS,&
   & PWF,&
   & ZLON5,ZLAT5,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
   & PR5,PS5,&
   & PUF5,PVF5,PWF5,&
   & KLOCK,'LARMESAD')  

ENDIF

!     ------------------------------------------------------------------

!*       6.    FINISH
!              ------

!     * Deallocation
IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEAD
