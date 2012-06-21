SUBROUTINE GNHDYNTL(CDCONF,&
 & KPROMA,KSTART,KPROF  ,PDT,&
 & PUT0  ,PVT0  ,PTT0   ,PGFL   ,PVORT0 ,PDIVT0,&
 & PUT0L ,PVT0L ,PTT0L  ,PSPT0L ,POROGL ,POROGM,&
 & PTT0M ,PSPT0M,POROGLL,POROGMM,POROGLM,&
 & PSPDT0,PSVDT0,PRRED0 ,PLHU0  ,PLHV0,&
 & PSPDT0L,PSPDT0M,PSVDT0L ,PSVDT0M,&
 & PUT9  ,PVT9  ,PDIVT9 ,PTT9   ,PSPDT9 ,PSVDT9 ,PLHU9  ,PLHV9,&
 & PTT9L ,PSPT9L,PSPDT9L,PSVDT9L,PTT9M  ,PSPT9M ,PSPDT9M,PSVDT9M,&
 & PRCORI,PGM   ,PRATATH,PRATATX,PSDVBC0,PKENE  ,PEVEL  ,PVVEL,&
 & PSGRTL,PSGRTM,PGPHL  ,PGPHM  ,PGRAWL ,PGRAWM,&
 & PRES0 ,PRES0F,PRDELP ,PLNPR0 ,PLNPR9 ,PALPH0 ,PRTR0  ,PKAP,&
 & PUT1  ,PVT1  ,PTT1   ,PGFLT1 ,PSPDT1 ,PSVDT1 ,PSPT1,&
 & PD3Y0 ,PUSIC ,PVSIC  ,PTSIC  ,PSPSIC ,PSPDSIC,PSVDSIC,&
 & PUT5  ,PVT5  ,PTT5   ,PGFL5 ,PVORT5 ,PDIVT5,&
 & PUT5L ,PVT5L ,PTT5L,&
 & PTT5M,&
 & PSPDT5,PSVDT5,PRRED5 ,PLHU5  ,PLHV5,&
 & PSPDT5L,PSPDT5M,PSVDT5L ,PSVDT5M,&
 & PUT95 ,PVT95 ,PDIVT95,PTT95  ,PSPDT95,PSVDT95,PLHU95 ,PLHV95,&
 & PSDVBC5,PEVEL5,PVVEL5,PGPHL5 ,PGPHM5 ,PGRAWL5,PGRAWM5,&
 & PRES5 ,PRES5F,PRDELP5,PLNPR5 ,PLNPR95,PALPH5 ,PRTR5  ,PKAP5,&
 & PD3Y5)  

!**** *GNHDYNTL* - dynamic grid point calculations in nonhydrostatic
!                  for the tangent linear model

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space in the
!           case of nonhydrostatic equations ( Laprise vertical
!           coordinate ).  Tangent linear model.

!**   Interface.
!     ----------
!        *CALL* *GNHDYNTL()

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - "stepo" configuration for grid-point calculations.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PGFL    - GFL
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PUT0L   - zonal derivative of U-wind at t.
!          PVT0L   - zonal derivative of V-wind at t.
!          PTT0L   - zonal derivative of T at t.
!          PSPT0L  - zonal derivative of ps/ln(ps) at t.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.
!          PTT0M   - meridian derivative of T at t.
!          PSPT0M  - meridian derivative of ps/ln(ps) at t.
!          POROGLL - second order zonal derivative of the orography.
!          POROGMM - second order meridional derivative of the orography.
!          POROGLM - second order crossed derivative of the orography.
!          PSPDT0  - pressure departure at t.
!          PSVDT0  - vertical divergence at t.
!          PRRED0  - reduced gas constant by (1.+Prond) in nh at t.
!          PLHU0   - half-level u-wind at t.
!          PLHV0   - half-level v-wind at t.
!          PSPDT0L - zonal derivative of Pcha at t.
!          PSPDT0M - meridian derivative of Pcha at t.
!          PSVDT0L - zonal derivative of dcha at t.
!          PSVDT0M - meridian derivative of dcha at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PTT9    - temperature at t-dt.
!          PSPDT9  - pressure departure at t-dt.
!          PSVDT9  - vertical divergence at t-dt.
!          PLHU9   - half-level u-wind at t-dt.
!          PLHV9   - half-level v-wind at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPDT9L - zonal derivative of the t-dt pressure departure.
!          PSVDT9L - zonal derivative of dcha at t-dt.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPDT9M - meridional derivative of the t-dt pressure departure.
!          PSVDT9M - zonal derivative of dcha at t-dt.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          PGM     - mapping factor.
!          PRATATH - curvature term Cy = dm/dy (used when plane).
!          PRATATX - curvature term Cx = dm/dx (used when plane).
!          PSDVBC0 - vertical integral of divergence which appears in the RHS
!                    on continuity equation, including the "lrubc" and 
!                    "delta m=1" contribution of (ETADOT DP/DETA).
!          PKENE   - cinetic energy.
!          PEVEL   - ETADOT dP/dETA at t.
!          PVVEL   - omega/P a t.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PGPHL   - half-level zonal geopotential gradient.
!          PGPHM   - half-level meridional geopotential gradient.
!          PGRAWL  - half-level g* zonal gradient of vertical velocity w.
!          PGRAWM  - half-level g* meridional gradient of vertical velocity w.
!          PRES0   - pressure on an interlayer at t.
!          PRES0F  - pressure on a layer at t.
!          PRDELP  - 1/(pressure depth of layers) at t.
!          PLNPR0  - logarithmic pressure depth of layers at t.
!          PLNPR9  - logarithmic pressure depth of layers at t-dt.
!          PALPH0  - logarithmic pressure depth of half-layers at t.
!          PRTR0   - R*T at t.
!          PKAP    - R/CP at t.

!        INPUT - TRAJECTORY:

!          PUT5    - U-component of the wind at t.
!          PVT5    - V-component of the wind at t.
!          PTT5    - temperature at t.
!          PGFL5   - GFL
!          PVORT5  - vorticity at t.
!          PDIVT5  - divergence at t.
!          PUT5L   - zonal derivative of U-wind at t.
!          PVT5L   - zonal derivative of V-wind at t.
!          PTT5L   - zonal derivative of T at t.
!          PTT5M   - meridian derivative of T at t.
!          PSPDT5  - pressure departure at t.
!          PSVDT5  - vertical divergence at t.
!          PRRED5  - reduced gas constant by (1.+Prond) in nh at t.
!          PLHU5   - half-level u-wind at t.
!          PLHV5   - half-level v-wind at t.
!          PSPDT5L - zonal derivative of Pcha at t.
!          PSPDT5M - meridian derivative of Pcha at t.
!          PSVDT5L - zonal derivative of dcha at t.
!          PSVDT5M - meridian derivative of dcha at t.
!          PUT95   - U-component of the wind at t-dt.
!          PVT95   - V-component of the wind at t-dt.
!          PDIVT95 - divergence at t-dt.
!          PTT95   - temperature at t-dt.
!          PSPDT95 - pressure departure at t-dt.
!          PSVDT95 - vertical divergence at t-dt.
!          PLHU95  - half-level u-wind at t-dt.
!          PLHV95  - half-level v-wind at t-dt.
!          PSDVBC5 - vertical integral of divergence which appears in the RHS
!                    on continuity equation, including the "lrubc" and 
!                    "delta m=1" contribution of (ETADOT DP/DETA).
!          PEVEL5  - ETADOT dP/dETA at t.
!          PVVEL5  - omega/P a t.
!          PGPHL5  - half-level zonal geopotential gradient.
!          PGPHM5  - half-level meridional geopotential gradient.
!          PGRAWL5 - half-level g* zonal gradient of vertical velocity w.
!          PGRAWM5 - half-level g* meridional gradient of vertical velocity w.
!          PRES5   - pressure on an interlayer at t.
!          PRES5F  - pressure on a layer at t.
!          PRDELP5 - 1/(pressure depth of layers) at t.
!          PLNPR5  - logarithmic pressure depth of layers at t.
!          PLNPR95 - logarithmic pressure depth of layers at t-dt.
!          PALPH5  - logarithmic pressure depth of half-layers at t.
!          PRTR5   - R*T at t.
!          PKAP5   - R/CP at t.
!          PD3Y5   - term 'Y' at t.

!        INPUT/OUTPUT:
!          PUT1    - t+dt term for the U-wind equation.
!                    (as input contains the non lagged physics).
!          PVT1    - t+dt term for the V-wind equation.
!                    (as input contains the non lagged physics).
!          PTT1    - t+dt term for the temperature equation.
!                    (as input contains the non lagged physics).
!          PGFLT1  - t+dt term for GFL
!                    (as input contains the non lagged physics).
!          PSPDT1  - t+dt term for the pressure departure equation.
!                    (as input contains the non lagged physics).
!          PSVDT1  - t+dt term for the vertical divergence equation.
!                    (as input contains the non lagged physics).
!          PSPT1   - t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).

!        OUTPUT:
!          PD3Y0   - term 'Y' at t.
!          PUSIC   - SI correction for U-wind equation.
!          PVSIC   - SI correction for V-wind equation.
!          PTSIC   - SI correction for temperature equation.
!          PSPSIC  - SI correction for continuity equation.
!          PSPDSIC - SI correction for "Pcha" equation.
!          PSVDSIC - SI correction for "dcha" equation.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Martin Charron CNRM/GMAP - visiteur

! Modifications
! -------------
!   Original : September 1998
!   99-11-15 C. Fischer: clean and call gnhpdvdtl
!   R. El Khatib : 01-08-07 Pruning options
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LVSLWBC)
!   02-Dec-2004 Y. Seity Add 3 dummy arguments to GPRCP-TL
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RG       ,RD       
USE YOMCT0   , ONLY : LRPLANE
USE YOMDIM   , ONLY : NFLEVG 
USE YOMDYN   , ONLY : SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,&
 &                    BETADT   ,SITR  
USE YOMGEM   , ONLY : RSTRET
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU9(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV9(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PSVDT9L(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PSVDT9M(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWM(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0F(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(KPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT5M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU95(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV95(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWL5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWM5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES5F(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y5(KPROMA,NFLEVG) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSIT  (KPROMA,NFLEVG), ZSID  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSID5 (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (KPROMA,NFLEVG), ZSIDL (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (KPROMA,NFLEVG), ZSIDM (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (KPROMA      )
REAL(KIND=JPRB) :: ZSISPL(KPROMA      ), ZSISPM(KPROMA       )
REAL(KIND=JPRB) :: ZSIPR (KPROMA,NFLEVG), ZSIPR9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPR95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPRL(KPROMA,NFLEVG), ZSIVD (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIVD5(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPRM(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZFLAG (KPROMA      )
REAL(KIND=JPRB) :: ZFLAG5(KPROMA      )
REAL(KIND=JPRB) :: ZTT0L (KPROMA,NFLEVG), ZTT0M (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT5L (KPROMA,NFLEVG), ZTT5M (KPROMA,NFLEVG)

REAL(KIND=JPRB) :: Z3DIVG(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: Z3DIVG5(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZD3Y9 (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZD3Y95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTNDPD(KPROMA,NFLEVG), ZTNDVD(KPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF, JGFL

LOGICAL :: LLSLAG, LLTWOTL

REAL(KIND=JPRB) :: ZBDT, ZCPCV, ZCPCV5, ZDIM, ZED, ZED5, ZRCV, ZRCV5,&
 & ZDELF5, ZDELF95, ZLVG5, ZLVG95  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gnhpdvdtl.intfb.h"
#include "seve.intfb.h"
#include "sidd.intfb.h"
#include "siptp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHDYNTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.2   Prepare 3 Dimensional Divergence and iteration terms X, Y

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    ZDELF5 = PLNPR5(JROF,JLEV)*PRTR5(JROF,JLEV)
    ZDELF95= PLNPR95(JROF,JLEV)*PTT95(JROF,JLEV)*PRRED5(JROF,JLEV)

!* term X at time levels 0 and 9:

    ZLVG5 = ((PLHU5(JROF,JLEV)-PUT5(JROF,JLEV))*PGPHL5(JROF,JLEV)&
     & +(PLHV5(JROF,JLEV)-PVT5(JROF,JLEV))*PGPHM5(JROF,JLEV)&
     & +(PUT5(JROF,JLEV)-PLHU5(JROF,JLEV-1))*PGPHL5(JROF,JLEV-1)&
     & +(PVT5(JROF,JLEV)-PLHV5(JROF,JLEV-1))*PGPHM5(JROF,JLEV-1))&
     & /ZDELF5  
    
    ZLVG95=((PLHU95(JROF,JLEV)-PUT95(JROF,JLEV))*PGPHL5(JROF,JLEV)&
     & +(PLHV95(JROF,JLEV)-PVT95(JROF,JLEV))*PGPHM5(JROF,JLEV)&
     & +(PUT95(JROF,JLEV)-PLHU95(JROF,JLEV-1))*PGPHL5(JROF,JLEV-1)&
     & +(PVT95(JROF,JLEV)-PLHV95(JROF,JLEV-1))*PGPHM5(JROF,JLEV-1))&
     & /ZDELF95  

!* term Y at the time levels 0 and 9

    PD3Y5(JROF,JLEV)=PSVDT5(JROF,JLEV)*(SIDPHI(JLEV)/ZDELF5-1.0_JPRB)+ZLVG5
    ZD3Y95(JROF,JLEV)=PSVDT95(JROF,JLEV)*(SIDPHI(JLEV)/ZDELF95-1.0_JPRB)+ZLVG95

!* D3 divergence term

    Z3DIVG5(JROF,JLEV) = PDIVT5(JROF,JLEV) + PSVDT5(JROF,JLEV)&
     & + PD3Y5 (JROF,JLEV)  

  ENDDO
ENDDO

!*       0.3   Pressure gradient and energy conversion
!              case LSPRT not yet coded

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZTT5L(JROF,JLEV)=PTT5L(JROF,JLEV)
    ZTT5M(JROF,JLEV)=PTT5M(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

LLSLAG=.FALSE.
LLTWOTL=.FALSE.
CALL GNHPDVDTL(KPROMA,KPROMA,KSTART,KPROF,NFLEVG,&
 & LLSLAG,LLTWOTL,LRPLANE,&
 & RG,SIDPHI,SITLAF,SIDELP,SIRDEL,&
 & PRCORI,PRATATX,PRATATH,&
 & POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
 & PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9,&
 & PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,PRES0F,&
 & PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSVDT9,&
 & PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
 & PVORT0,PUT0L,PVT0L,&
 & PALPH0,&
 & ZTNDPD,ZTNDVD,Z3DIVG,PD3Y0,ZD3Y9,&
 & PUT5,PVT5,PLHU5,PLHV5,PUT95,PVT95,PLHU95,PLHV95,&
 & PDIVT5,PEVEL5,PVVEL5,PRDELP5,PLNPR5,PLNPR95,PRES5F,&
 & PRTR5,PRRED5,PSPDT5,PSVDT5,PTT95,PSVDT95,&
 & PKAP5,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5,&
 & PVORT5,PUT5L,PVT5L,&
 & PALPH5,&
 & Z3DIVG5,PD3Y5,ZD3Y95)  

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,GFL

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED5=PDT*0.5_JPRB*PEVEL5(JROF,JLEV)
    ZED =PDT*0.5_JPRB*PEVEL(JROF,JLEV)
    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     & ( PUT0(JROF,JLEV)-PUT0(JROF,JLEV+1) )&
     & *ZED5*PRDELP5(JROF,JLEV) +&
     & ( PUT5(JROF,JLEV)-PUT5(JROF,JLEV+1) )&
     & *ZED*PRDELP5(JROF,JLEV) +&
     & ( PUT5(JROF,JLEV)-PUT5(JROF,JLEV+1) )&
     & *ZED5*PRDELP(JROF,JLEV)  

    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1) +&
     & (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV+1) +&
     & (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV+1)  

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  ) +&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  ) +&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  

    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1) +&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV+1) +&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV+1)  

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  ) +&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  ) +&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  

    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1) +&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV+1) +&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV+1)  

    PSPDT1(JROF,JLEV  )=PSPDT1(JROF,JLEV  )+&
     & (PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  ) +&
     & (PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  ) +&
     & (PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  

    PSPDT1(JROF,JLEV+1)=PSPDT1(JROF,JLEV+1)+&
     & (PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1) +&
     & (PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV+1) +&
     & (PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV+1)  

    PSVDT1(JROF,JLEV  )=PSVDT1(JROF,JLEV  )+&
     & (PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  ) +&
     & (PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  ) +&
     & (PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  

    PSVDT1(JROF,JLEV+1)=PSVDT1(JROF,JLEV+1)+&
     & (PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1) +&
     & (PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV+1) +&
     & (PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV+1)  

  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG-1
      DO JROF=KSTART,KPROF
        ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
        ZED5=PDT*0.5_JPRB*PEVEL5(JROF,JLEV)
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1 )=PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP )-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED5*PRDELP5(JROF,JLEV)+(&
         & PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5)&
         & )*ZED*PRDELP5(JROF,JLEV  )+(&
         & PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5)&
         & )*ZED5*PRDELP(JROF,JLEV  )  
        PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)=&
         & PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP  )-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED5*PRDELP5(JROF,JLEV+1)+(&
         & PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5)&
         & )*ZED *PRDELP5(JROF,JLEV+1)+(&
         & PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5)&
         & )*ZED5*PRDELP (JROF,JLEV+1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       3.    PRESSURE GRADIENT AND ENERGY CONVERSION.
!              ----------------------------------------
!              CASE "LSPRT" NOT YET CODED.

!     Convert gradients of 'TV' to gradients of T if necessary.
!     If no gradient of Q approximate (for EUL NMI)
!     IF (LSPRT) THEN
!       CALL GPRCP(KPROMA,KSTART,KPROF,NFLEVG,PQT5,ZDUM,ZDUM,
!    &   ZDUM,ZDUM,ZDUM,ZDUM,ZR5,ZDUM)
!       CALL GPRCPTL(KPROMA,KSTART,KPROF,NFLEVG,PQT0,ZDUM,ZDUM,
!    &   ZDUM,ZDUM,ZDUM,ZDUM,ZR0,ZSITM,ZDUM,ZR5)
!        (ZSITL and ZSITM used as scratch space)
!       DO JLEV=1,NFLEVG
!         IF(LGRAQ) THEN
!           DO JROF=KSTART,KPROF
!             ZTT5L(JROF,JLEV)=RD*(PTT5L(JROF,JLEV)-RETV*PTT5(JROF,JLEV)
!    &         *PQT5L(JROF,JLEV))/ZR5(JROF,JLEV)
!             ZTT0L(JROF,JLEV)=1./ZR5(JROF,JLEV)**2 *RD*(
!    &             ( PTT0L(JROF,JLEV)-RETV*PTT5(JROF,JLEV)*
!    &                     PQT0L(JROF,JLEV)
!    &                    -RETV*PTT0(JROF,JLEV)*PQT5L(JROF,JLEV) )
!    &               *ZR5(JROF,JLEV) -
!    &                ( PTT5L(JROF,JLEV)-RETV*PTT5(JROF,JLEV)*
!    &                     PQT5L(JROF,JLEV) )
!    &               *ZR0(JROF,JLEV) )

!             ZTT5M(JROF,JLEV)=RD*(PTT5M(JROF,JLEV)-RETV*PTT5(JROF,JLEV)
!    &         *PQT5M(JROF,JLEV))/ZR5(JROF,JLEV)
!             ZTT0M(JROF,JLEV)=1./ZR5(JROF,JLEV)**2 *RD*(
!    &             ( PTT0M(JROF,JLEV)-RETV*PTT5(JROF,JLEV)*
!    &                     PQT0M(JROF,JLEV)
!    &                    -RETV*PTT0(JROF,JLEV)*PQT5M(JROF,JLEV) )
!    &               *ZR5(JROF,JLEV) -
!    &                ( PTT5M(JROF,JLEV)-RETV*PTT5(JROF,JLEV)*
!    &                     PQT5M(JROF,JLEV) )
!    &               *ZR0(JROF,JLEV) )
!           ENDDO
!         ELSE
!           DO JROF=KSTART,KPROF
!             ZTT5L(JROF,JLEV)=RD*PTT5L(JROF,JLEV)/ZR5(JROF,JLEV)
!             ZTT0L(JROF,JLEV)=RD/ZR5(JROF,JLEV)**2 * (
!    &              PTT0L(JROF,JLEV)*ZR5(JROF,JLEV) -
!    &              PTT5L(JROF,JLEV)*ZR0(JROF,JLEV) )
!             ZTT5M(JROF,JLEV)=RD*PTT5M(JROF,JLEV)/ZR5(JROF,JLEV)
!             ZTT0M(JROF,JLEV)=RD/ZR5(JROF,JLEV)**2 * (
!    &              PTT0M(JROF,JLEV)*ZR5(JROF,JLEV) -
!    &              PTT5M(JROF,JLEV)*ZR0(JROF,JLEV) )
!           ENDDO
!         ENDIF
!       ENDDO
!     ELSE
DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
    ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
  ENDDO
ENDDO
!     ENDIF

!     ------------------------------------------------------------------

!*       4.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZCPCV5= 1.0_JPRB/(1.0_JPRB-PKAP5(JROF,JLEV))
    ZCPCV = PKAP(JROF,JLEV) / (1.0_JPRB-PKAP5(JROF,JLEV))**2
    ZRCV5 = ZCPCV5- 1.0_JPRB
    ZRCV  = ZCPCV
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV) -PDT*PSGRTL(JROF,JLEV)

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV) -PDT*PSGRTM(JROF,JLEV)

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV) -PDT*ZRCV5*PTT5(JROF,JLEV)*&
     & Z3DIVG(JROF,JLEV) -PDT*ZRCV5*PTT0(JROF,JLEV)*&
     & Z3DIVG5(JROF,JLEV) - PDT*ZRCV*PTT5(JROF,JLEV)*&
     & Z3DIVG5(JROF,JLEV)  

    PSPDT1(JROF,JLEV) = PSPDT1(JROF,JLEV)+PDT*ZTNDPD(JROF,JLEV)
    
    PSVDT1(JROF,JLEV) = PSVDT1(JROF,JLEV)+PDT*ZTNDVD(JROF,JLEV)
  ENDDO
ENDDO

!* tendency of surface pressure

DO JROF=KSTART,KPROF
  ZFLAG5(JROF)=1.0_JPRB/PRES5(JROF,NFLEVG)
  ZFLAG(JROF)=-PRES0(JROF,NFLEVG)/(PRES5(JROF,NFLEVG))**2
  PSPT1 (JROF)=PSPT1 (JROF)-PDT*PSDVBC0(JROF,NFLEVG)*ZFLAG5(JROF)&
   & -PDT*PSDVBC5(JROF,NFLEVG)*ZFLAG(JROF)  
ENDDO

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL ADVECTION.
!              ---------------------

! * U,V,T,GFL

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV) + PDT* (&
     & ( PVORT0(JROF,JLEV)              )*PVT5(JROF,JLEV)&
     & +( PVORT5(JROF,JLEV)+PRCORI(JROF) )*PVT0(JROF,JLEV)&
     & -PVT0(JROF,JLEV)*PVT5L(JROF,JLEV)&
     & -PVT5(JROF,JLEV)*PVT0L(JROF,JLEV)&
     & -PUT0(JROF,JLEV)*PUT5L(JROF,JLEV)&
     & -PUT5(JROF,JLEV)*PUT0L(JROF,JLEV)&
     & +PKENE(JROF,JLEV)*PRATATX(JROF)  )  

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV) + PDT* (&
     & -PDIVT5(JROF,JLEV)*PVT0(JROF,JLEV)&
     & -PDIVT0(JROF,JLEV)*PVT5(JROF,JLEV)&
     & -PRCORI(JROF)     *PUT0(JROF,JLEV)&
     & -PUT5(JROF,JLEV)  *PVT0L(JROF,JLEV)&
     & -PUT0(JROF,JLEV)  *PVT5L(JROF,JLEV)&
     & +PVT5(JROF,JLEV)  *PUT0L(JROF,JLEV)&
     & +PVT0(JROF,JLEV)  *PUT5L(JROF,JLEV)&
     & -PKENE(JROF,JLEV) *PRATATH(JROF)      )  

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV) - PDT*(&
     & ZTT5L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +ZTT0L(JROF,JLEV)*PUT5(JROF,JLEV)&
     & +ZTT5M(JROF,JLEV)*PVT0(JROF,JLEV)&
     & +ZTT0M(JROF,JLEV)*PVT5(JROF,JLEV)    )  

    PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV) - PDT*(&
     & PSPDT5L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +PSPDT0L(JROF,JLEV)*PUT5(JROF,JLEV)&
     & +PSPDT5M(JROF,JLEV)*PVT0(JROF,JLEV)&
     & +PSPDT0M(JROF,JLEV)*PVT5(JROF,JLEV)     )  

    PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV) - PDT*(&
     & PSVDT5L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +PSVDT0L(JROF,JLEV)*PUT5(JROF,JLEV)&
     & +PSVDT5M(JROF,JLEV)*PVT0(JROF,JLEV)&
     & +PSVDT0M(JROF,JLEV)*PVT5(JROF,JLEV)     )  

  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
         & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-PDT* &
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*PUT5(JROF,JLEV)&
         & +PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5L)*PUT0(JROF,JLEV)&
         & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*PVT5(JROF,JLEV)&
         & +PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5M)*PVT0(JROF,JLEV))  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT.
!              --------------

! NO SEMI-IMPLICIT NOR DELTA-M TERM IF ADIABATIC NNMI ITERATION

ZBDT=0.0_JPRB
IF (CDCONF == 'A') THEN
  ZBDT=BETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F'.OR.CDCONF == 'M') THEN
  ZBDT=0.0_JPRB
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZSID5(JROF,JLEV)=(PDIVT95(JROF,JLEV)-2.0_JPRB*PDIVT5(JROF,JLEV)&
     & ) * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))  
    ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV)&
     & ) * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))  
    ZSIPR95(JROF,JLEV)=PSPDT95(JROF,JLEV)-2.0_JPRB*PSPDT5(JROF,JLEV)
    ZSIPR9(JROF,JLEV)=PSPDT9(JROF,JLEV)-2.0_JPRB*PSPDT0(JROF,JLEV)

    ZSIVD5(JROF,JLEV)= PSVDT95(JROF,JLEV)-2.0_JPRB*PSVDT5(JROF,JLEV)
    ZSIVD(JROF,JLEV)= PSVDT9(JROF,JLEV)-2.0_JPRB*PSVDT0(JROF,JLEV)

    ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2.0_JPRB*PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2.0_JPRB*PTT0M(JROF,JLEV)
    ZSIPRL(JROF,JLEV)=PSPDT9L(JROF,JLEV)-2.0_JPRB*PSPDT0L(JROF,JLEV)
    ZSIPRM(JROF,JLEV)=PSPDT9M(JROF,JLEV)-2.0_JPRB*PSPDT0M(JROF,JLEV)

!* Y term combination: Y+ first guess to enter iterations

    PD3Y5(JROF,JLEV)=2.0_JPRB*PD3Y5(JROF,JLEV)-ZD3Y95(JROF,JLEV)
    PD3Y0(JROF,JLEV)=2.0_JPRB*PD3Y0(JROF,JLEV)-ZD3Y9(JROF,JLEV)

  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZSISPL(JROF)=PSPT9L(JROF)-2.0_JPRB*PSPT0L(JROF)
  ZSISPM(JROF)=PSPT9M(JROF)-2.0_JPRB*PSPT0M(JROF)
ENDDO

IPROFS=KPROF-KSTART+1
CALL SIPTP(KPROMA,1,ZSID(KSTART,1),ZSIVD(KSTART,1),&
 & ZSIPR(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)  

CALL SIDD (KPROMA,1,ZSIDL(KSTART,1),ZSIVD(KSTART,1),&
 & ZSIPRL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)  

CALL SIDD (KPROMA,1,ZSIDM(KSTART,1),ZSIVD(KSTART,1),&
 & ZSIPRM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)  

CALL SEVE (KPROMA,1,ZSIPR9(KSTART,1),ZSIVD(KSTART,1),IPROFS)

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZDIM = RG*RG/(RD*SITR)
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*0.5_JPRB
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*0.5_JPRB
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*0.5_JPRB
    PSPDSIC(JROF,JLEV)= -ZBDT*ZSIPR(JROF,JLEV)*PDT*0.5_JPRB
    PSVDSIC(JROF,JLEV)= -ZBDT*ZDIM*ZSIVD(JROF,JLEV)*PDT*0.5_JPRB
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*0.5_JPRB
ENDDO

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd
!         OPTION LSPRT NOT YET CODED

!IF (LSPRT) THEN
!  DO JLEV=1,NFLEVG
!    DO JROF=KSTART,KPROF
!      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR0(JROF,JLEV)
!    ENDDO
!  ENDDO
!ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHDYNTL',1,ZHOOK_HANDLE)
END SUBROUTINE GNHDYNTL
