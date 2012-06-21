SUBROUTINE LAPINEBTL(KSTART,KPROF,KASLB1,KPROMA,KFLDN,KFLDX,&
 & LDSLPHY,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,&
 & PURL9,PVRL9,&
 & PX9,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PCL9,&
 & PURL95,PVRL95,&
 & PX95,&
 & PUL95,PVL95,PTL95,PGFLL95,PCL95,&
 & PUL0,PVL0,PTL0,&
 & PUL05,PVL05,PTL05,&
 & PUT1,PVT1,PTT1,PGFLT1,&
 & PSPT1,&
 & PUT15,PVT15,&
 & PLON,PLAT,&
 & PQX,PQY,&
 & PDP9,PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & PLON5,PLAT5,&
 & PQX5,PQY5,&
 & PDP95,PU95,PV95,PT95,PGFL95,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,PDVER,PVINTW,&
 & PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & PCOSCO,PSINCO,PCOPHI,PSINLA,&
 & PCOSCO5,PSINCO5,PCOPHI5,PSINLA5,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,&
 & NFLEVG  
USE YOMCT0   , ONLY : LRPLANE
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,NTLAG    ,&
 & LADVF    ,L2TLFF  
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMGEM   , ONLY : VDELB    ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,&
 & RC2P1    ,RC2M1    ,VRDETAH  
USE YOMCVER  , ONLY : LVERTFE
USE YOMRIP   , ONLY : RTDT
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

#ifdef DOC
!**** *LAPINEBTL* - semi-LAgrangian scheme(Interpolation):
!                                          (tangent-linear version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!       Grid point calculations in dynamics.

!       Does the interpolations at the origin point O of the SL-trajectory.
!       Then adds the interpolated quantities of the RHS of equations to
!       yield a provisional value for X(t+dt) for each prognostic variable X.

!**   Interface.
!     ----------
!        *CALL* *LAPINEBTL(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          LDSLPHY - split physics in semi lagrangian mode.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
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
!          PURL9   - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL9   - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PX9     - 2D quantity to interpolate at O in continuity eqn.
!          PUL9    - Quantity to interpolate at O in U-wind eqn.
!          PVL9    - Quantity to interpolate at O in V-wind eqn.
!          PTL9    - Quantity to interpolate at O in temperature eqn.
!          PGFLL9  - Quantity to interpolate at O ,GFL
!          PULP9   - additional quantity in U-wind eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PVLP9   - additional quantity in V-wind eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PTLP9   - additional quantity in T eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PGFL9   - additional quantity in GFL eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PCL9    - 3D quantity to interpolate at O in continuity eqn.
! ----------------------- trajectory variables --------------------------
!          PURL95  - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL95  - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PX95    - 2D quantity to interpolate at O in continuity eqn.
!          PUL95   - Quantity to interpolate at O in U-wind eqn.
!          PVL95   - Quantity to interpolate at O in V-wind eqn.
!          PTL95   - Quantity to interpolate at O in temperature eqn.
!          PGFLL95  - Quantity to interpolate at O in GFL-eqn.
!          PCL95   - 3D quantity to interpolate at O in continuity eqn.
! -----------------------------------------------------------------------
!          PUL0    - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVL0    - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTL0    - Second quantity to interpolate at O
!                    in the temperature equation (if NTLAG=3).
! ----------------------- trajectory variables --------------------------
!          PUL05   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVL05   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTL05   - Second quantity to interpolate at O
!                    in the temperature equation (if NTLAG=3).
! -----------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PTT1    - t+dt temperature.
!          PGFLT1  - t+dt GFL
!          PSPT1   - t+dt ground pressure term ps or ln(ps).
!          PUT15   - t+dt U-wind.  (trajectory)
!          PVT15   - t+dt V-wind.  (trajectory)

!        OUTPUT:
!          PQX     - first element of the wind displacement matrix (pt O).
!          PQY     - second element of the wind displacement matrix (pt O).
!          PDP9    - Interpolated 2D term at O for continuity equation.
!          PU9     - Interpolated quantity at O in the U-wind eqn.
!          PV9     - Interpolated quantity at O in the V-wind eqn.
!          PT9     - Interpolated quantity at O in the temperature eqn.
!          PGFL9   - Interpolated quantity at O in the GFL eqn.
!          PC9     - Interpolated 3D quantity at O in the cont. eqn.
! ----------------------- trajectory variables --------------------------
!          PQX5    - first element of the wind displacement matrix (pt O).
!          PQY5    - second element of the wind displacement matrix (pt O).
!          PDP95   - Interpolated 2D term at O for continuity equation.
!          PU95    - Interpolated quantity at O in the U-wind eqn.
!          PV95    - Interpolated quantity at O in the V-wind eqn.
!          PT95    - Interpolated quantity at O in the temperature eqn.
!          PGFL95  - Interpolated quantity at O in the GFL eqn.
! -----------------------------------------------------------------------
!          PUP9    - Interpolated quantity at O in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVP9    - Interpolated quantity at O in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTP9    - Interpolated quantity at O in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PGFLP9  - Interpolated quantity at O in GFL eqn
!                    for split physics (if LDSLPHY=.T. only).
         
!        ADDITIONAL INPUT (to be re-ordered later like in the direct code):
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
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
! ----------------------- trajectory variables --------------------------
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
! -----------------------------------------------------------------------

!        ADDITIONAL INPUT/OUTPUT (other ones),
!        to be re-ordered later like in the direct code:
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
! ----------------------- trajectory variables --------------------------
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
! -----------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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
!                             LADVF=.T.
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
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        Modified 2000-12  by A. Untch: vertical finite element scheme
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D.Salmond     22-Dec-2003 Karim's Larcin cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)                  :: PGECLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGESLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)                  :: PINDX(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PINDY(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)                  :: PULP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVLP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTLP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLLP9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL95(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL9(KPROMA,NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PC9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFL95(KPROMA,NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PTP9(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLP9(KPROMA,NFLEVG,YGFL%NUMFLDS) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,NFLEVG) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * OUTPUT:
! * ADDITIONAL INPUT:
!   to be re-ordered with the other 'input' ones later;
!   some are declared INOUT to avoid some problems. 
! * ADDITIONAL INPUT/OUTPUT (OTHER ONES):
!   to be re-ordered with the other ones later.
! * INPUT-TEST:
!     ------------------------------------------------------------------

! - interpolated quantities arrays.
REAL(KIND=JPRB) :: ZUZ9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVZ9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUZ95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVZ95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZC95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPT1(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPTO(KPROMA,NFLEVG+1)
! - geographical parameters.
! - interpolated quantities for physics tendencies
REAL(KIND=JPRB) ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)

INTEGER(KIND=JPIM) :: JLEV, JROF,JGFL
INTEGER(KIND=JPIM) :: IXLAG(6)
INTEGER(KIND=JPIM) :: IWISA, IROT

LOGICAL :: LL2TLFFO
LOGICAL :: LLCOMPUTE_OMVAK_O, LLVERCOR, LLADVFW

REAL(KIND=JPRB) :: ZCOPHI, ZDEPI, &
 & ZDSTRET, ZPHI, &
 & ZPP, ZPP1, ZPP9, ZQQ, ZQQ1, ZQQ9, ZSINX, &
 & ZUT1, ZVT1, &
 & ZCOPHI5, ZPHI5, ZPP5, ZPP95, ZQQ5, ZQQ95, &
 & ZSINX5, ZUT15, ZVT15  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "laconetl.intfb.h"
#include "larcinbtl.intfb.h"
#include "larchetl.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LAPINEBTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LAPINEBTL') CALL ABOR1('LAPINEBTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR ALLOCATIONS AND INITIALISATIONS:
!              -------------------------------------------

ZDEPI  =2.0_JPRB*RPI

ZDSTRET=2.0_JPRB*RSTRET

IF( LDSLPHY ) THEN
  ALLOCATE (ZUP9(KPROMA,NFLEVG))
  ALLOCATE (ZVP9(KPROMA,NFLEVG))
  ZUP9(:,:)=0.0_JPRB
  ZVP9(:,:)=0.0_JPRB
ENDIF

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

!     ------------------------------------------------------------------

!*       2.    INTERPOLATIONS AT THE ORIGIN POINT
!              ----------------------------------
IWISA=3

IXLAG(1)=NVLAG
IXLAG(2)=NTLAG
IXLAG(4)=NWLAG

IROT=1

CALL LARCINBTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,KFLDN,KFLDX,&
 & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & IWISA,IXLAG,IROT,LRPLANE,&
 & LDSLPHY,LL2TLFFO,&
 & PURL9,PVRL9,PX9,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,PCL9,&
 & PURL95,PVRL95,PX95,&
 & PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,PCL95,&
 & PLON,PLAT,PQX,PQY,&
 & PDP9,&
 & PU9,PV9,PT9,PGFL9,PC9,&
 & ZUZ9,ZVZ9,&
 & PLON5,PLAT5,PQX5,PQY5,&
 & PDP95,&
 & PU95,PV95,PT95,PGFL95,ZC95,ZUZ95,ZVZ95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & ZUP9,ZVP9,PTP9,PGFLP9,&
 & KL0,KLH0,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & 'LARCINBTL')  

!     ------------------------------------------------------------------

!*       3.    ADD QUANTITIES INTERPOLATED AT THE ORIGIN POINT
!              TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              -----------------------------------------------

IF (NVLAG == 2.OR.NVLAG == 3) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      ZSPT1(KSTART:KPROF,JLEV)=VDELB(JLEV)*VRDETAH(JLEV)&
       & *(PDP9(KSTART:KPROF,JLEV)+PC9(KSTART:KPROF,JLEV))  
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
    PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPTO(KSTART:KPROF,NFLEVG+1)
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSPT1(JROF)=PSPT1(JROF)+VDELB(JLEV)*(PDP9(JROF,JLEV)+PC9(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE ORIGIN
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
    IF (LADVF.AND.L2TLFF) THEN
      PUT15(JROF,JLEV)=PUT15(JROF,JLEV)&
       & +ZPP5*PU95(JROF,JLEV)+ZQQ5*PV95(JROF,JLEV)  
      PVT15(JROF,JLEV)=PVT15(JROF,JLEV)&
       & -ZQQ5*PU95(JROF,JLEV)+ZPP5*PV95(JROF,JLEV)  
    ENDIF
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
     & +ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
     & +ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)  
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
     & -ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
     & -ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)  
    IF( LDSLPHY ) THEN   !!! T/L NOT DONE !!!
      PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
      PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PT9(JROF,JLEV)
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1) =PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)+&
         & PGFL9(JROF,JLEV,JGFL)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!        4.2   SPECIAL TREATMENT OF CORIOLIS TERM.

! * Relaxation of thin layer hypothesis is currently not coded in TL code.
LLVERCOR=.FALSE.
LLADVFW=.FALSE.

LLCOMPUTE_OMVAK_O= &
 & (((.NOT.LLVERCOR).AND.LADVF).OR.(LLVERCOR.AND.(LADVF.OR.LLADVFW)))  

IF (LLCOMPUTE_OMVAK_O) THEN
! * Analytical computation of "2 Omega wedge a k" at "O":
  IF (LRPLANE) THEN    !!! T/L NOT DONE !!!

  ELSE
    CALL LACONETL(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & PLON5,PLAT5,PU95,PV95,PLON,PLAT,PU9,PV9)  
  ENDIF
ENDIF

! * Replace "2 Omega wedge a k" by "2 Omega wedge rs k" or
!   "2 Omega wedge (rs-a) k" according to LADVF:
!   case LVERCOR.AND.LADVFW only ==> TL not yet coded.

IF (LLCOMPUTE_OMVAK_O) THEN
! * Add the content of "pu9,pv9" to "put1,pvt1" (+ trajectory):
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=PQX5(JROF,JLEV)*PGNORDM(JROF)-PQY5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=PQY5(JROF,JLEV)*PGNORDM(JROF)+PQX5(JROF,JLEV)*PGNORDL(JROF)
      ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
      ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
      IF (L2TLFF) THEN
        PUT15(JROF,JLEV)=PUT15(JROF,JLEV)&
         & +ZPP5*PU95(JROF,JLEV)+ZQQ5*PV95(JROF,JLEV)  
        PVT15(JROF,JLEV)=PVT15(JROF,JLEV)&
         & -ZQQ5*PU95(JROF,JLEV)+ZPP5*PV95(JROF,JLEV)  
      ENDIF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       & +ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
       & +ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)  
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       & -ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
       & -ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)  
    ENDDO
  ENDDO
ENDIF

!        4.3   ADD CORIOLIS TERM AT "F" WHEN NOT DONE IN ROUTINE "LATTEX"

! * Involves the cases of lvercor=.true. when "rs/a" is needed at t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "rs/a"(t+dt) is not yet available.
!   ==> TL not yet coded.

!        4.4   SPECIAL TREATMENT OF CORIOLIS TERM:
!              CASE "L2TLFF=T".

! * Refined calculation of the origin point.
!   Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!   Works for the following configurations:
!    - LVERCOR=.F.
!    - 3TL SLI scheme, LADVF=.T. or 2TL SL scheme, LADVF=.T.
!    - NWLAG=3.
!    - RW2TLFF=1. (RW2TLFF in ]0,1[ not coded in TL code).

IF (L2TLFF) THEN

  IF (LRPLANE) THEN   !!! T/L NOT DONE !!!

  ELSE

!   * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
!       * old rotation and vector deplacement:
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
!       * new estimate of trajectory wind:
        ZUT15=0.5_JPRB*(&
         & ZPP1*PUT15(JROF,JLEV)+ZQQ1*PVT15(JROF,JLEV)&
         & +ZPP95*ZUZ95(JROF,JLEV)+ZQQ95*ZVZ95(JROF,JLEV))  
        ZVT15=0.5_JPRB*(&
         & -ZQQ1*PUT15(JROF,JLEV)+ZPP1*PVT15(JROF,JLEV)&
         & -ZQQ95*ZUZ95(JROF,JLEV)+ZPP95*ZVZ95(JROF,JLEV))  
        ZUT1=0.5_JPRB*(&
         & ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)&
         & +ZPP9*ZUZ95(JROF,JLEV)+ZQQ9*ZVZ95(JROF,JLEV)&
         & +ZPP95*ZUZ9(JROF,JLEV)+ZQQ95*ZVZ9(JROF,JLEV))  
        ZVT1=0.5_JPRB*(&
         & -ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)&
         & -ZQQ9*ZUZ95(JROF,JLEV)+ZPP9*ZVZ95(JROF,JLEV)&
         & -ZQQ95*ZUZ9(JROF,JLEV)+ZPP95*ZVZ9(JROF,JLEV))  
!       * subtract old estimate of advected Coriolis term:
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         & -ZPP*PU95(JROF,JLEV)-ZQQ*PV95(JROF,JLEV)&
         & -ZPP5*PU9(JROF,JLEV)-ZQQ5*PV9(JROF,JLEV)  
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         & +ZQQ*PU95(JROF,JLEV)-ZPP*PV95(JROF,JLEV)&
         & +ZQQ5*PU9(JROF,JLEV)-ZPP5*PV9(JROF,JLEV)  
!       * compute new origin point:
        ZPHI5=0.5_JPRB*RTDT*SQRT(ZUT15*ZUT15+ZVT15*ZVT15)/RA
        ZCOPHI5=1.0_JPRB-0.5_JPRB*ZPHI5*ZPHI5
        ZSINX5=ZCOPHI5*RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)/RA
        PSINLA5(JROF,JLEV)=PGEMU(JROF)*(2.0_JPRB*ZCOPHI5*ZCOPHI5-1.0_JPRB)&
         & -ZVT15*PGSQM2(JROF)*ZSINX5  
        PCOSCO5(JROF,JLEV)=PGSQM2(JROF)*(2.0_JPRB*ZCOPHI5*ZCOPHI5-1.0_JPRB)&
         & +ZVT15*PGEMU(JROF)*ZSINX5  
        PSINCO5(JROF,JLEV)=-ZUT15*ZSINX5
        PCOPHI5(JROF,JLEV)=2.0_JPRB*ZCOPHI5*ZCOPHI5-1.0_JPRB
        ZPHI=0.5_JPRB*RTDT*(ZUT1*ZUT15+ZVT1*ZVT15)&
         & /(RA*SQRT(ZUT15*ZUT15+ZVT15*ZVT15))  
        ZCOPHI=-ZPHI*ZPHI5
        ZSINX=RTDT*(ZCOPHI*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)&
         & -ZCOPHI5*ZPHI*ZPHI5/3.0_JPRB)/RA  
        PSINLA(JROF,JLEV)=PGEMU(JROF)*4.0_JPRB*ZCOPHI*ZCOPHI5&
         & -PGSQM2(JROF)*(ZVT1*ZSINX5+ZVT15*ZSINX)  
        PCOSCO(JROF,JLEV)=PGSQM2(JROF)*4.0_JPRB*ZCOPHI*ZCOPHI5&
         & +PGEMU(JROF)*(ZVT1*ZSINX5+ZVT15*ZSINX)  
        PSINCO(JROF,JLEV)=-ZUT1*ZSINX5-ZUT15*ZSINX
        PCOPHI(JROF,JLEV)=4.0_JPRB*ZCOPHI*ZCOPHI5
      ENDDO
    ENDDO
!   * compute rotation matrix and Coriolis term at the new origin point.
    CALL LARCHETL(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
     & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,&
     & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,1,&
     & PLON,PLAT,PQX,PQY,PLON5,PLAT5,PQX5,PQY5)  
    CALL LACONETL(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & PLON5,PLAT5,PU95,PV95,PLON,PLAT,PU9,PV9)  
!   * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=PQX5(JROF,JLEV)*PGNORDM(JROF)-PQY5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=PQY5(JROF,JLEV)*PGNORDM(JROF)+PQX5(JROF,JLEV)*PGNORDL(JROF)
        ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
        ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
         & +ZPP*PU95(JROF,JLEV)+ZQQ*PV95(JROF,JLEV)&
         & +ZPP5*PU9(JROF,JLEV)+ZQQ5*PV9(JROF,JLEV)  
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
         & -ZQQ*PU95(JROF,JLEV)+ZPP*PV95(JROF,JLEV)&
         & -ZQQ5*PU9(JROF,JLEV)+ZPP5*PV9(JROF,JLEV)  
      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    DEALLOCATIONS
!              -------------

IF( LDSLPHY ) THEN
  IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
  IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEBTL',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEBTL
