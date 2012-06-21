SUBROUTINE GNHDYNAD(CDCONF &
    &,KPROMA,KSTART,KPROF  ,KFPASS ,PDT &
    &,PUT0  ,PVT0  ,PTT0   ,PQT0   ,PVORT0 ,PDIVT0 ,PSVT0 &
    &,PUT0L ,PVT0L ,PTT0L  ,PQT0L  ,PSPT0L ,PSVT0L ,POROGL ,POROGM &
    &,PTT0M ,PQT0M ,PSPT0M ,PSVT0M ,POROGLL,POROGMM,POROGLM &
    &,PSPDT0,PSVDT0,PRRED0 ,PLHU0  ,PLHV0 &
    &,PSPDT0L,PSPDT0M,PSVDT0L ,PSVDT0M &
    &,PUT9  ,PVT9  ,PDIVT9 ,PTT9   ,PSPDT9 ,PSVDT9 ,PLHU9  ,PLHV9 &
    &,PTT9L ,PSPT9L,PSPDT9L,PSVDT9L,PTT9M  ,PSPT9M ,PSPDT9M,PSVDT9M &
    &,PRCORI,PGM   ,PRATATH,PRATATX,PSDVBC0,PKENE  ,PEVEL  ,PVVEL &
    &,PSGRTL,PSGRTM,PGPHL  ,PGPHM  ,PGRAWL ,PGRAWM &
    &,PRES0 ,PRES0F,PRDELP ,PLNPR0 ,PLNPR9 ,PALPH0 ,PRTR0  ,PKAP &
    &,PUT1  ,PVT1  ,PTT1   ,PQT1   ,PSPDT1 ,PSVDT1 ,PSPT1  ,PSVT1 &
    &,PD3Y0 ,PUSIC ,PVSIC  ,PTSIC  ,PSPSIC ,PSPDSIC,PSVDSIC &
    &,PUT5  ,PVT5  ,PTT5   ,PQT5   ,PVORT5 ,PDIVT5 ,PSVT5 &
    &,PUT5L ,PVT5L ,PTT5L  ,PQT5L  ,PSVT5L &
    &,PTT5M ,PQT5M ,PSVT5M &
    &,PSPDT5,PSVDT5,PRRED5 ,PLHU5  ,PLHV5 &
    &,PSPDT5L,PSPDT5M,PSVDT5L ,PSVDT5M &
    &,PUT95 ,PVT95 ,PDIVT95,PTT95  ,PSPDT95,PSVDT95,PLHU95 ,PLHV95 &
    &,PSDVBC5,PEVEL5,PVVEL5,PGPHL5 ,PGPHM5 ,PGRAWL5,PGRAWM5 &
    &,PRES5 ,PRES5F,PRDELP5,PLNPR5 ,PLNPR95,PALPH5 ,PRTR5  ,PKAP5 &
    &,PD3Y5)

!**** *GNHDYNAD* - dynamic grid point calculations in nonhydrostatic
!                  for the adjoint model

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space in the
!           case of nonhydrostatic equations ( Laprise vertical
!           coordinate ).  Adjoint model.

!**   Interface.
!     ----------
!        *CALL* *GNHDYNAD()

!        Explicit arguments :
!        --------------------

!        INPUT/OUTPUT:
!          CDCONF  - "stepo" configuration for grid-point calculations.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars.
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PSVT0   - passive scalars at t.
!          PUT0L   - zonal derivative of U-wind at t.
!          PVT0L   - zonal derivative of V-wind at t.
!          PTT0L   - zonal derivative of T at t.
!          PQT0L   - zonal derivative of q at t.
!          PSPT0L  - zonal derivative of ps/ln(ps) at t.
!          PSVT0L  - zonal derivative of passive scalars at t.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.
!          PTT0M   - meridian derivative of T at t.
!          PQT0M   - meridian derivative of q at t.
!          PSPT0M  - meridian derivative of ps/ln(ps) at t.
!          PSVT0M  - meridian derivative of passive scalars at t.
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
!          PQT5    - humidity at t.
!          PVORT5  - vorticity at t.
!          PDIVT5  - divergence at t.
!          PSVT5   - passive scalars at t.
!          PUT5L   - zonal derivative of U-wind at t.
!          PVT5L   - zonal derivative of V-wind at t.
!          PTT5L   - zonal derivative of T at t.
!          PQT5L   - zonal derivative of q at t.
!          PSVT5L  - zonal derivative of passive scalars at t.
!          PTT5M   - meridian derivative of T at t.
!          PQT5M   - meridian derivative of q at t.
!          PSVT5M  - meridian derivative of passive scalars at t.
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
!          PQT1    - t+dt term for the humidity equation.
!                    (as input contains the non lagged physics).
!          PSPDT1  - t+dt term for the pressure departure equation.
!                    (as input contains the non lagged physics).
!          PSVDT1  - t+dt term for the vertical divergence equation.
!                    (as input contains the non lagged physics).
!          PSPT1   - t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).
!          PSVT1   - t+dt term for the passive scalars equation.
!                    (as input contains the non lagged physics).

!        INPUT/OUTPUT:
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

!     Modifications.
!     --------------
!        Original : September 1998
!        99-11-24 C. Fischer: clean and call gnhpdvdad
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,LGRAQ    ,LGPL     ,LGPI     ,LSPL     ,LSPI
USE YOMCST   , ONLY : RG       ,RD       ,RV       ,RCPV     ,&
            &RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,&
            &RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,&
            &RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOMCT0   , ONLY : LSPRT    ,LRPLANE  ,LVSLWBC
USE YOMDYN   , ONLY : SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,&
            &NLOSP    ,BETADT   ,SITR     ,LADVAMV
USE YOMGEM   , ONLY : RSTRET


IMPLICIT NONE

!     DUMMY CHARACTER

CHARACTER*1,INTENT(IN) :: CDCONF

!     DUMMY INTEGER SCALARS

INTEGER_M,INTENT(IN)  :: KFPASS
INTEGER_M,INTENT(IN)  :: KPROF
INTEGER_M,INTENT(IN)  :: KPROMA
INTEGER_M,INTENT(IN)  :: KSTART

!     DUMMY REAL SCALARS

REAL_B,INTENT(IN)  :: PDT

!     DUMMY REAL ARRAYS

REAL_B,INTENT(INOUT) :: PUT1  (KPROMA,NFLEVG), PVT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PTT1  (KPROMA,NFLEVG), PQT1  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSPDT1 (KPROMA,NFLEVG), PSVDT1 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSPT1 (KPROMA      ), PSVT1 (KPROMA,NFLEVG,KFPASS)

REAL_B,INTENT(INOUT)  :: PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PUT5  (KPROMA,NFLEVG), PVT5  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0  (KPROMA,NFLEVG), PQT0  (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PTT5  (KPROMA,NFLEVG), PQT5  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT0 (KPROMA,NFLEVG), PSVDT0 (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PSPDT5 (KPROMA,NFLEVG), PSVDT5 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVORT0(KPROMA,NFLEVG), PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PVORT5(KPROMA,NFLEVG), PDIVT5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVT0 (KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)  :: PSVT5 (KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT)  :: PUT0L (KPROMA,NFLEVG), PVT0L (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PUT5L (KPROMA,NFLEVG), PVT5L (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0L (KPROMA,NFLEVG), PQT0L (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PTT5L (KPROMA,NFLEVG), PQT5L (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT0L(KPROMA,NFLEVG), PSVDT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PSPDT5L(KPROMA,NFLEVG), PSVDT5L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPT0L (KPROMA      ), PSVT0L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)  :: PSVT5L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT)  :: PTT0M (KPROMA,NFLEVG), PQT0M (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PTT5M (KPROMA,NFLEVG), PQT5M (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT0M(KPROMA,NFLEVG), PSVDT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PSPDT5M(KPROMA,NFLEVG), PSVDT5M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPT0M (KPROMA       ), PSVT0M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)  :: PSVT5M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT)  :: PSDVBC0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)  :: PSDVBC5(KPROMA,0:NFLEVG)

REAL_B,INTENT(IN)  :: POROGL (KPROMA     ), POROGM (KPROMA )
REAL_B,INTENT(IN)  :: POROGLL(KPROMA     ), POROGMM(KPROMA )
REAL_B,INTENT(IN)  :: POROGLM(KPROMA     )

REAL_B,INTENT(INOUT)  :: PUT9  (KPROMA,NFLEVG), PVT9  (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PUT95 (KPROMA,NFLEVG), PVT95 (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PDIVT9(KPROMA,NFLEVG), PSPDT9 (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PDIVT95(KPROMA,NFLEVG),PSPDT95(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT9  (KPROMA,NFLEVG), PSVDT9 (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PTT95 (KPROMA,NFLEVG), PSVDT95(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT9L (KPROMA,NFLEVG), PSPT9L (KPROMA      )
REAL_B,INTENT(INOUT)  :: PTT9M (KPROMA,NFLEVG), PSPT9M (KPROMA      )
REAL_B,INTENT(INOUT)  :: PSPDT9L(KPROMA,NFLEVG), PSVDT9L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT9M(KPROMA,NFLEVG), PSVDT9M(KPROMA,NFLEVG)

REAL_B,INTENT(IN)  :: PRCORI(KPROMA      ), PGM   (KPROMA      )
REAL_B,INTENT(IN)  :: PRATATH(KPROMA     ), PRATATX(KPROMA     )
REAL_B,INTENT(INOUT)  :: PKENE (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PEVEL (KPROMA,0:NFLEVG),PVVEL (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PEVEL5(KPROMA,0:NFLEVG),PVVEL5(KPROMA,NFLEVG)

REAL_B,INTENT(INOUT)  :: PSGRTL(KPROMA,NFLEVG)  , PSGRTM(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PGPHL (KPROMA,0:NFLEVG), PGPHM (KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)  :: PGPHL5(KPROMA,0:NFLEVG), PGPHM5(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PGRAWL(KPROMA,0:NFLEVG), PGRAWM(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)  :: PGRAWL5(KPROMA,0:NFLEVG), PGRAWM5(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PLHU0 (KPROMA,0:NFLEVG), PLHV0 (KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)  :: PLHU5 (KPROMA,0:NFLEVG), PLHV5 (KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PLHU9 (KPROMA,0:NFLEVG), PLHV9 (KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)  :: PLHU95(KPROMA,0:NFLEVG), PLHV95(KPROMA,0:NFLEVG)

REAL_B,INTENT(INOUT)  :: PRRED0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PRRED5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLNPR9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PLNPR95(KPROMA,NFLEVG)

REAL_B,INTENT(INOUT)  :: PRES0(KPROMA,0:NFLEVG), PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PRES5(KPROMA,0:NFLEVG),PRDELP5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PRES0F (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PRES5F (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLNPR0 (KPROMA,NFLEVG), PALPH0 (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PLNPR5(KPROMA,NFLEVG), PALPH5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PRTR0  (KPROMA,NFLEVG), PKAP  (KPROMA,NFLEVG)
REAL_B,INTENT(IN)  :: PRTR5  (KPROMA,NFLEVG), PKAP5 (KPROMA,NFLEVG)

REAL_B,INTENT(INOUT) :: PUSIC (KPROMA,NFLEVG) , PVSIC  (KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PTSIC (KPROMA,NFLEVG) , PSPSIC (KPROMA)
REAL_B,INTENT(INOUT) :: PSPDSIC(KPROMA,NFLEVG), PSVDSIC(KPROMA,NFLEVG)

REAL_B,INTENT(INOUT) :: PD3Y0 (KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PD3Y5 (KPROMA,NFLEVG)

REAL_B :: ZSIT  (KPROMA,NFLEVG), ZSID  (KPROMA,NFLEVG)
REAL_B :: ZSIT5 (KPROMA,NFLEVG), ZSID5 (KPROMA,NFLEVG)
REAL_B :: ZSITL (KPROMA,NFLEVG), ZSIDL (KPROMA,NFLEVG)
REAL_B :: ZSIDL5(KPROMA,NFLEVG)
REAL_B :: ZSITM (KPROMA,NFLEVG), ZSIDM (KPROMA,NFLEVG)
REAL_B :: ZSIDM5(KPROMA,NFLEVG)
REAL_B :: ZSISP (KPROMA      )
REAL_B :: ZSISP5(KPROMA      )
REAL_B :: ZSISPL(KPROMA      ), ZSISPM(KPROMA       )
REAL_B :: ZSIPR (KPROMA,NFLEVG), ZSIPR9(KPROMA,NFLEVG)
REAL_B :: ZSIPR5(KPROMA,NFLEVG), ZSIPR95(KPROMA,NFLEVG)
REAL_B :: ZSIPRL(KPROMA,NFLEVG), ZSIVD (KPROMA,NFLEVG)
REAL_B :: ZSIVD5(KPROMA,NFLEVG)
REAL_B :: ZSIPRM(KPROMA,NFLEVG)
REAL_B :: ZFLAG (KPROMA      )
REAL_B :: ZFLAG5(KPROMA      )
REAL_B :: ZR0   (KPROMA,NFLEVG)
REAL_B :: ZR5   (KPROMA,NFLEVG)
REAL_B :: ZTT0L (KPROMA,NFLEVG), ZTT0M (KPROMA,NFLEVG)
REAL_B :: ZTT5L (KPROMA,NFLEVG), ZTT5M (KPROMA,NFLEVG)

REAL_B :: Z3DIVG(KPROMA,NFLEVG)
REAL_B :: Z3DIVG5(KPROMA,NFLEVG)
REAL_B :: ZD3Y9 (KPROMA,NFLEVG)
REAL_B :: ZD3Y95(KPROMA,NFLEVG)
REAL_B :: ZTNDPD(KPROMA,NFLEVG), ZTNDVD(KPROMA,NFLEVG)

REAL_B :: ZDUM(KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPROFS, JLEV, JROF, JVAR

!     LOCAL LOGICAL:
LOGICAL :: LLSLAG, LLTWOTL

!     LOCAL REAL SCALARS
REAL_B :: ZBDT, ZCPCV, ZCPCV5, ZDIM, ZED, ZED5, ZRCV, ZRCV5,&
         &ZDELF5, ZDELF95, ZLVG5, ZLVG95


!     ------------------------------------------------------------------

!*         0.1 Set local variables to zero

ZSIT    = _ZERO_  
ZSID    = _ZERO_  
ZSITL   = _ZERO_  
ZSIDL   = _ZERO_  
ZSITM   = _ZERO_  
ZSIDM   = _ZERO_  
ZSISP   = _ZERO_  
ZSISPL  = _ZERO_  
ZSISPM  = _ZERO_  
ZSIPR   = _ZERO_  
ZSIPR9  = _ZERO_  
ZSIPRL  = _ZERO_  
ZSIVD   = _ZERO_  
ZSIPRM  = _ZERO_  
ZFLAG   = _ZERO_  
ZR0     = _ZERO_  
ZTT0L   = _ZERO_  
ZTT0M   = _ZERO_  

Z3DIVG  = _ZERO_  
ZD3Y9   = _ZERO_  
ZTNDPD  = _ZERO_  
ZTNDVD  = _ZERO_  

ZDUM    = _ZERO_  

ZBDT    = _ZERO_  
ZCPCV   = _ZERO_  
ZDIM    = _ZERO_  
ZED     = _ZERO_  
ZRCV    = _ZERO_  


!*       0.2   Prepare 3 Dimensional Divergence and iteration terms X, Y


DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    ZDELF5 = PLNPR5(JROF,JLEV)*PRTR5(JROF,JLEV)
    ZDELF95= PLNPR95(JROF,JLEV)*PTT95(JROF,JLEV)*PRRED5(JROF,JLEV)

!* term X at time levels 0 and 9:

    ZLVG5 = ((PLHU5(JROF,JLEV)-PUT5(JROF,JLEV))*PGPHL5(JROF,JLEV)&
     &+(PLHV5(JROF,JLEV)-PVT5(JROF,JLEV))*PGPHM5(JROF,JLEV)&
     &+(PUT5(JROF,JLEV)-PLHU5(JROF,JLEV-1))*PGPHL5(JROF,JLEV-1)&
     &+(PVT5(JROF,JLEV)-PLHV5(JROF,JLEV-1))*PGPHM5(JROF,JLEV-1))&
     &/ZDELF5
    
    ZLVG95=((PLHU95(JROF,JLEV)-PUT95(JROF,JLEV))*PGPHL5(JROF,JLEV)&
     &+(PLHV95(JROF,JLEV)-PVT95(JROF,JLEV))*PGPHM5(JROF,JLEV)&
     &+(PUT95(JROF,JLEV)-PLHU95(JROF,JLEV-1))*PGPHL5(JROF,JLEV-1)&
     &+(PVT95(JROF,JLEV)-PLHV95(JROF,JLEV-1))*PGPHM5(JROF,JLEV-1))&
     &/ZDELF95

!* term Y at the time levels 0 and 9

    PD3Y5(JROF,JLEV) = PSVDT5(JROF,JLEV)*(SIDPHI(JLEV)/ZDELF5 - _ONE_)+ ZLVG5

    ZD3Y95(JROF,JLEV)=PSVDT95(JROF,JLEV)*(SIDPHI(JLEV)/ZDELF95-_ONE_)+ ZLVG95

!* D3 divergence term

    Z3DIVG5(JROF,JLEV) = PDIVT5(JROF,JLEV) + PSVDT5(JROF,JLEV)&
     &+ PD3Y5 (JROF,JLEV)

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

!*       6.    SEMI-IMPLICIT.
!              --------------

! NO SEMI-IMPLICIT NOR DELTA-M TERM IF ADIABATIC NNMI ITERATION

ZBDT=_ZERO_
IF (CDCONF == 'A') THEN
  ZBDT=BETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F'.OR.CDCONF == 'M') THEN
  ZBDT=_ZERO_
ENDIF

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

DO JROF=KPROF,KSTART,-1
  ZSISP(JROF) = ZSISP(JROF) - ZBDT*PDT*_HALF_ *PSPSIC(JROF)
  PSPSIC(JROF) = _ZERO_
ENDDO

DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    ZDIM = RG*RG/(RD*SITR)
    ZSIDL(JROF,JLEV) = ZSIDL(JROF,JLEV) - ZBDT*PDT*_HALF_ *PUSIC(JROF,JLEV)
    PUSIC(JROF,JLEV) = _ZERO_
    ZSIDM(JROF,JLEV) = ZSIDM(JROF,JLEV) - ZBDT*PDT*_HALF_ *PVSIC(JROF,JLEV)
    PVSIC(JROF,JLEV) = _ZERO_
    ZSIT(JROF,JLEV) = ZSIT(JROF,JLEV) - ZBDT*PDT*_HALF_ *PTSIC(JROF,JLEV)
    PTSIC(JROF,JLEV) = _ZERO_
    ZSIPR(JROF,JLEV) = ZSIPR(JROF,JLEV) - ZBDT*PDT*_HALF_ *PSPDSIC(JROF,JLEV)
    PSPDSIC(JROF,JLEV) = _ZERO_
    ZSIVD(JROF,JLEV) = ZSIVD(JROF,JLEV) - ZBDT*ZDIM*PDT*_HALF_ *PSVDSIC(JROF,JLEV)
    PSVDSIC(JROF,JLEV) = _ZERO_
  ENDDO
ENDDO

IPROFS=KPROF-KSTART+1
CALL SEVEAD (KPROMA,1,ZSIPR9(KSTART,1),ZSIVD(KSTART,1),IPROFS)

CALL SIDDAD (KPROMA,1,ZSIDM(KSTART,1),ZSIVD(KSTART,1),&
 & ZSIPRM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

CALL SIDDAD (KPROMA,1,ZSIDL(KSTART,1),ZSIVD(KSTART,1),&
 & ZSIPRL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
 
CALL SIPTPAD(KPROMA,1,ZSID(KSTART,1),ZSIVD(KSTART,1),&
 & ZSIPR(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)

DO JROF=KPROF,KSTART,-1
  PSPT9L(JROF) = PSPT9L(JROF) + ZSISPL(JROF)
  PSPT0L(JROF) = PSPT0L(JROF) - _TWO_ *ZSISPL(JROF)
  ZSISPL(JROF) = _ZERO_
  PSPT9M(JROF) = PSPT9M(JROF) + ZSISPM(JROF)
  PSPT0M(JROF) = PSPT0M(JROF) - _TWO_ *ZSISPM(JROF)
  ZSISPM(JROF) = _ZERO_
ENDDO

DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    ZSID5(JROF,JLEV)=(PDIVT95(JROF,JLEV)-_TWO_*PDIVT5(JROF,JLEV)&
     &) * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
    ZSIPR95(JROF,JLEV)=PSPDT95(JROF,JLEV)-_TWO_*PSPDT5(JROF,JLEV)
    ZSIVD5(JROF,JLEV)= PSVDT95(JROF,JLEV)-_TWO_*PSVDT5(JROF,JLEV)

!* Y term combination: Y+ first guess to enter iterations

    PD3Y5(JROF,JLEV)=_TWO_*PD3Y5(JROF,JLEV)-ZD3Y95(JROF,JLEV)

!* adjoint

    ZD3Y9(JROF,JLEV) = ZD3Y9(JROF,JLEV) - PD3Y0(JROF,JLEV)
    PD3Y0(JROF,JLEV) = _TWO_ *PD3Y0(JROF,JLEV)
    
    PSPDT9M(JROF,JLEV) = PSPDT9M(JROF,JLEV) + ZSIPRM(JROF,JLEV)
    PSPDT0M(JROF,JLEV) = PSPDT0M(JROF,JLEV) - _TWO_ *ZSIPRM(JROF,JLEV)
    ZSIPRM(JROF,JLEV) = _ZERO_
    PSPDT9L(JROF,JLEV) = PSPDT9L(JROF,JLEV) + ZSIPRL(JROF,JLEV)
    PSPDT0L(JROF,JLEV) = PSPDT0L(JROF,JLEV) - _TWO_ *ZSIPRL(JROF,JLEV)
    ZSIPRL(JROF,JLEV) = _ZERO_
    PTT9M(JROF,JLEV) = PTT9M(JROF,JLEV) + ZSITM(JROF,JLEV)
    PTT0M(JROF,JLEV) = PTT0M(JROF,JLEV) - _TWO_ *ZSITM(JROF,JLEV)
    ZSITM(JROF,JLEV) = _ZERO_
    PTT9L(JROF,JLEV) = PTT9L(JROF,JLEV) + ZSITL(JROF,JLEV)
    PTT0L(JROF,JLEV) = PTT0L(JROF,JLEV) - _TWO_ *ZSITL(JROF,JLEV)
    ZSITL(JROF,JLEV) = _ZERO_
    
    PSVDT9(JROF,JLEV) = PSVDT9(JROF,JLEV) + ZSIVD(JROF,JLEV)
    PSVDT0(JROF,JLEV) = PSVDT0(JROF,JLEV) - _TWO_ *ZSIVD(JROF,JLEV)
    ZSIVD(JROF,JLEV) = _ZERO_
    
    PSPDT9(JROF,JLEV) = PSPDT9(JROF,JLEV) + ZSIPR9(JROF,JLEV)
    PSPDT0(JROF,JLEV) = PSPDT0(JROF,JLEV) - _TWO_ *ZSIPR9(JROF,JLEV)
    ZSIPR9(JROF,JLEV) = _ZERO_
    
    PDIVT9(JROF,JLEV) = PDIVT9(JROF,JLEV) + &
     &RSTRET * RSTRET /(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)
    PDIVT0(JROF,JLEV) = PDIVT0(JROF,JLEV) - _TWO_ * &
     &RSTRET * RSTRET /(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)
    ZSID(JROF,JLEV) = _ZERO_
    
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL ADVECTION.
!              ---------------------

! * U,V,T,q,ql,qi,Pcha,dcha:
!   (O3 not yet coded for NH)

DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    PVORT0(JROF,JLEV) = PVORT0(JROF,JLEV) + PDT * &
     &PVT5(JROF,JLEV) *PUT1(JROF,JLEV)
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) + PDT * &
     &( PVORT5(JROF,JLEV)+PRCORI(JROF) ) *PUT1(JROF,JLEV)
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
     &PVT5L(JROF,JLEV) *PUT1(JROF,JLEV)
    PVT0L(JROF,JLEV) = PVT0L(JROF,JLEV) - PDT * &
     &PVT5(JROF,JLEV) *PUT1(JROF,JLEV)
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
     &PUT5L(JROF,JLEV) *PUT1(JROF,JLEV)
    PUT0L(JROF,JLEV) = PUT0L(JROF,JLEV) - PDT * &
     &PUT5(JROF,JLEV) *PUT1(JROF,JLEV)
    PKENE(JROF,JLEV) = PKENE(JROF,JLEV) + PDT * &
     &PRATATX(JROF) *PUT1(JROF,JLEV)
     
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
     &PDIVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PDIVT0(JROF,JLEV) = PDIVT0(JROF,JLEV) - PDT * &
     &PVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
     &PRCORI(JROF) *PVT1(JROF,JLEV)
    PVT0L(JROF,JLEV) = PVT0L(JROF,JLEV) - PDT * &
     &PUT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
     &PVT5L(JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0L(JROF,JLEV) = PUT0L(JROF,JLEV) + PDT * &
     &PVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) + PDT * &
     &PUT5L(JROF,JLEV) *PVT1(JROF,JLEV)
    PKENE(JROF,JLEV) = PKENE(JROF,JLEV) - PDT * &
     &PRATATH(JROF) *PVT1(JROF,JLEV)
    
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
     &ZTT5L(JROF,JLEV) *PTT1(JROF,JLEV)
    ZTT0L(JROF,JLEV) = ZTT0L(JROF,JLEV) - PDT * &
     &PUT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
     &ZTT5M(JROF,JLEV) *PTT1(JROF,JLEV)
    ZTT0M(JROF,JLEV) = ZTT0M(JROF,JLEV) - PDT * &
     &PVT5(JROF,JLEV) *PTT1(JROF,JLEV)
    
    IF(LGRAQ) THEN
      PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
       &PQT5L(JROF,JLEV) *PQT1(JROF,JLEV)
      PQT0L(JROF,JLEV) = PQT0L(JROF,JLEV) - PDT * &
       &PUT5(JROF,JLEV) *PQT1(JROF,JLEV)
      PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
       &PQT5M(JROF,JLEV) *PQT1(JROF,JLEV)
      PQT0M(JROF,JLEV) = PQT0M(JROF,JLEV) - PDT * &
       &PVT5(JROF,JLEV) *PQT1(JROF,JLEV)
    ENDIF
    
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
     &PSPDT5L(JROF,JLEV) *PSPDT1(JROF,JLEV)
    PSPDT0L(JROF,JLEV) = PSPDT0L(JROF,JLEV) - PDT * &
     &PUT5(JROF,JLEV) *PSPDT1(JROF,JLEV)
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
     &PSPDT5M(JROF,JLEV) *PSPDT1(JROF,JLEV)
    PSPDT0M(JROF,JLEV) = PSPDT0M(JROF,JLEV) - PDT * &
     &PVT5(JROF,JLEV) *PSPDT1(JROF,JLEV)
    
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
     &PSVDT5L(JROF,JLEV) *PSVDT1(JROF,JLEV)
    PSVDT0L(JROF,JLEV) = PSVDT0L(JROF,JLEV) - PDT * &
     &PUT5(JROF,JLEV) *PSVDT1(JROF,JLEV)
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
     &PSVDT5M(JROF,JLEV) *PSVDT1(JROF,JLEV)
    PSVDT0M(JROF,JLEV) = PSVDT0M(JROF,JLEV) - PDT * &
     &PVT5(JROF,JLEV) *PSVDT1(JROF,JLEV)
  
  ENDDO
ENDDO

!* Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=NFLEVG,1,-1
    DO JROF=KPROF,KSTART,-1
      PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - PDT * &
       &PSVT5L(JROF,JLEV,JVAR) *PSVT1(JROF,JLEV,JVAR)
      PSVT0L(JROF,JLEV,JVAR) = PSVT0L(JROF,JLEV,JVAR) - PDT * &
       &PUT5(JROF,JLEV) *PSVT1(JROF,JLEV,JVAR)
      PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - PDT * &
       &PSVT5M(JROF,JLEV,JVAR) *PSVT1(JROF,JLEV,JVAR)
      PSVT0M(JROF,JLEV,JVAR) = PSVT0M(JROF,JLEV,JVAR) - PDT * &
       &PVT5(JROF,JLEV) *PSVT1(JROF,JLEV,JVAR)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       4.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

!* tendency of surface pressure
!

DO JROF=KPROF,KSTART,-1
  IF(NLOSP == 0)THEN
    ZFLAG5(JROF)=_ONE_/PRES5(JROF,NFLEVG)
  ELSEIF(NLOSP == 1)THEN
    ZFLAG5(JROF)=_ONE_
  ENDIF
  PSDVBC0(JROF,NFLEVG) = PSDVBC0(JROF,NFLEVG) - PDT*ZFLAG5(JROF) *PSPT1(JROF)
  ZFLAG(JROF) = ZFLAG(JROF) - PDT*PSDVBC5(JROF,NFLEVG) *PSPT1(JROF)
  IF(NLOSP == 0)THEN
    PRES0(JROF,NFLEVG) = PRES0(JROF,NFLEVG) - &
     &_ONE_/(PRES5(JROF,NFLEVG))**2 *ZFLAG(JROF)
    ZFLAG(JROF) = _ZERO_
  ELSEIF(NLOSP == 1)THEN
    ZFLAG(JROF) = _ZERO_
  ENDIF
ENDDO

DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    ZCPCV5= _ONE_/(_ONE_-PKAP5(JROF,JLEV))
    ZRCV5 = ZCPCV5- _ONE_
    
    PSGRTL(JROF,JLEV) = PSGRTL(JROF,JLEV) - PDT *PUT1(JROF,JLEV)
    
    PSGRTM(JROF,JLEV) = PSGRTM(JROF,JLEV) - PDT *PVT1(JROF,JLEV)
    
    Z3DIVG(JROF,JLEV) = Z3DIVG(JROF,JLEV) - &
     &PDT*ZRCV5*PTT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PTT0(JROF,JLEV) = PTT0(JROF,JLEV) - &
     &PDT*ZRCV5*Z3DIVG5(JROF,JLEV) *PTT1(JROF,JLEV)
    ZRCV = ZRCV - PDT*PTT5(JROF,JLEV)*Z3DIVG5(JROF,JLEV) *PTT1(JROF,JLEV)
    
    ZTNDPD(JROF,JLEV) = ZTNDPD(JROF,JLEV) + PDT *PSPDT1(JROF,JLEV)
    
    ZTNDVD(JROF,JLEV) = ZTNDVD(JROF,JLEV) + PDT *PSVDT1(JROF,JLEV)
    
    ZCPCV = ZCPCV + ZRCV
    ZRCV = _ZERO_
    PKAP(JROF,JLEV) = PKAP(JROF,JLEV) + &
     &_ONE_/(_ONE_-PKAP5(JROF,JLEV))**2 *ZCPCV
    ZCPCV = _ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    PRESSURE GRADIENT AND ENERGY CONVERSION.
!              ----------------------------------------
!              CASE "LSPRT" NOT YET CODED.


!     Convert gradients of 'TV' to gradients of T if necessary.
!     If no gradient of Q approximate (for EUL NMI)
!     IF (LSPRT) THEN
!       CALL GPRCP(KPROMA,KSTART,KPROF,NFLEVG,PQT5,ZDUM,ZDUM,
!    &   ZDUM,ZR5,ZDUM)
!       CALL GPRCPTL(KPROMA,KSTART,KPROF,NFLEVG,PQT0,ZDUM,ZDUM,
!    &   ZDUM,ZR0,ZSITM,ZDUM,ZR5)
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
DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    PTT0L(JROF,JLEV) = PTT0L(JROF,JLEV) + ZTT0L(JROF,JLEV)
    ZTT0L(JROF,JLEV) = _ZERO_
    PTT0M(JROF,JLEV) = PTT0M(JROF,JLEV) + ZTT0M(JROF,JLEV)
    ZTT0M(JROF,JLEV) = _ZERO_
  ENDDO
ENDDO
!     ENDIF

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,q,ql,qi,Pcha,dcha:
!   (O3 not yet coded for NH)

DO JLEV=NFLEVG-1,1,-1
  DO JROF=KPROF,KSTART,-1
    ZED5=PDT*_HALF_*PEVEL5(JROF,JLEV)
    
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) + &
     &ZED5*PRDELP5(JROF,JLEV) *PUT1(JROF,JLEV  )
    PUT0(JROF,JLEV+1) = PUT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV) *PUT1(JROF,JLEV  )
    ZED = ZED + &
     &( PUT5(JROF,JLEV)-PUT5(JROF,JLEV+1) )*PRDELP5(JROF,JLEV) *PUT1(JROF,JLEV  )
    PRDELP(JROF,JLEV) = PRDELP(JROF,JLEV) + &
     &( PUT5(JROF,JLEV)-PUT5(JROF,JLEV+1) )*ZED5 *PUT1(JROF,JLEV  )
    
    PUT0(JROF,JLEV  ) = PUT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV+1) *PUT1(JROF,JLEV+1)
    PUT0(JROF,JLEV+1) = PUT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV+1) *PUT1(JROF,JLEV+1)
    ZED = ZED + &
     &(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV+1) *PUT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
     &(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))*ZED5 *PUT1(JROF,JLEV+1)
    
    PVT0(JROF,JLEV  ) = PVT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV  ) *PVT1(JROF,JLEV  )
    PVT0(JROF,JLEV+1) = PVT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV  ) *PVT1(JROF,JLEV  )
    ZED = ZED + &
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV  ) *PVT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  ) = PRDELP(JROF,JLEV  ) + &
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))*ZED5 *PVT1(JROF,JLEV  )
    
    PVT0(JROF,JLEV  ) = PVT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV+1) *PVT1(JROF,JLEV+1)
    PVT0(JROF,JLEV+1) = PVT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV+1) *PVT1(JROF,JLEV+1)
    ZED = ZED + &
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV+1) *PVT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))*ZED5 *PVT1(JROF,JLEV+1)
    
    PTT0(JROF,JLEV  ) = PTT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV  ) *PTT1(JROF,JLEV  )
    PTT0(JROF,JLEV+1) = PTT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV  ) *PTT1(JROF,JLEV  )
    ZED = ZED + &
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV  ) *PTT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  ) = PRDELP(JROF,JLEV  ) + &
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))*ZED5 *PTT1(JROF,JLEV  )
    
    PTT0(JROF,JLEV  ) = PTT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV+1) *PTT1(JROF,JLEV+1)
    PTT0(JROF,JLEV+1) = PTT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV+1) *PTT1(JROF,JLEV+1)
    ZED = ZED + &
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV+1) *PTT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))*ZED5 *PTT1(JROF,JLEV+1)
    
    PQT0(JROF,JLEV  ) = PQT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV  ) *PQT1(JROF,JLEV  )
    PQT0(JROF,JLEV+1) = PQT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV  ) *PQT1(JROF,JLEV  )
    ZED = ZED + &
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV  ) *PQT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  ) = PRDELP(JROF,JLEV  ) + &
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))*ZED5 *PQT1(JROF,JLEV  )
    
    PQT0(JROF,JLEV  ) = PQT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV+1) *PQT1(JROF,JLEV+1)
    PQT0(JROF,JLEV+1) = PQT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV+1) *PQT1(JROF,JLEV+1)
    ZED = ZED + &
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV+1) *PQT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))*ZED5 *PQT1(JROF,JLEV+1)
    
    PSPDT0(JROF,JLEV  ) = PSPDT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV  ) *PSPDT1(JROF,JLEV  )
    PSPDT0(JROF,JLEV+1) = PSPDT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV  ) *PSPDT1(JROF,JLEV  )
    ZED = ZED + &
     &(PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV  ) *PSPDT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  ) = PRDELP(JROF,JLEV  ) + &
     &(PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))*ZED5 *PSPDT1(JROF,JLEV  )
    
    PSPDT0(JROF,JLEV  ) = PSPDT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV+1) *PSPDT1(JROF,JLEV+1)
    PSPDT0(JROF,JLEV+1) = PSPDT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV+1) *PSPDT1(JROF,JLEV+1)
    ZED = ZED + &
     &(PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV+1) *PSPDT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
     &(PSPDT5(JROF,JLEV  )-PSPDT5(JROF,JLEV+1))*ZED5 *PSPDT1(JROF,JLEV+1)
    
    PSVDT0(JROF,JLEV  ) = PSVDT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV  ) *PSVDT1(JROF,JLEV  )
    PSVDT0(JROF,JLEV+1) = PSVDT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV  ) *PSVDT1(JROF,JLEV  )
    ZED = ZED + &
     &(PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV  ) *PSVDT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  ) = PRDELP(JROF,JLEV  ) + &
     &(PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))*ZED5 *PSVDT1(JROF,JLEV  )
    
    PSVDT0(JROF,JLEV  ) = PSVDT0(JROF,JLEV  ) + &
     &ZED5*PRDELP5(JROF,JLEV+1) *PSVDT1(JROF,JLEV+1)
    PSVDT0(JROF,JLEV+1) = PSVDT0(JROF,JLEV+1) - &
     &ZED5*PRDELP5(JROF,JLEV+1) *PSVDT1(JROF,JLEV+1)
    ZED = ZED + &
     &(PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))*PRDELP5(JROF,JLEV+1) *PSVDT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
     &(PSVDT5(JROF,JLEV  )-PSVDT5(JROF,JLEV+1))*ZED5 *PSVDT1(JROF,JLEV+1)
    
    PEVEL(JROF,JLEV) = PEVEL(JROF,JLEV) + PDT*_HALF_ *ZED
    ZED = _ZERO_
    
  ENDDO
ENDDO

!* Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=NFLEVG-1,1,-1
    DO JROF=KPROF,KSTART,-1
      ZED5=PDT*_HALF_*PEVEL5(JROF,JLEV)
      
      PSVT0(JROF,JLEV  ,JVAR) = PSVT0(JROF,JLEV  ,JVAR) + &
       &ZED5*PRDELP5(JROF,JLEV  ) *PSVT1(JROF,JLEV  ,JVAR)
      PSVT0(JROF,JLEV+1,JVAR) = PSVT0(JROF,JLEV+1,JVAR) - &
       &ZED5*PRDELP5(JROF,JLEV  ) *PSVT1(JROF,JLEV  ,JVAR)
      ZED = ZED + &
       &(PSVT5(JROF,JLEV  ,JVAR)-PSVT5(JROF,JLEV+1,JVAR))*PRDELP5(JROF,JLEV  ) &
       &*PSVT1(JROF,JLEV  ,JVAR)
      PRDELP(JROF,JLEV  ) = PRDELP(JROF,JLEV  ) + &
       &(PSVT5(JROF,JLEV  ,JVAR)-PSVT5(JROF,JLEV+1,JVAR))*ZED5 &
       &*PSVT1(JROF,JLEV  ,JVAR)
      
      PSVT0(JROF,JLEV  ,JVAR) = PSVT0(JROF,JLEV  ,JVAR) + &
       &ZED5*PRDELP5(JROF,JLEV+1) *PSVT1(JROF,JLEV+1,JVAR)
      PSVT0(JROF,JLEV+1,JVAR) = PSVT0(JROF,JLEV+1,JVAR) - &
       &ZED5*PRDELP5(JROF,JLEV+1) *PSVT1(JROF,JLEV+1,JVAR)
      ZED = ZED + &
       &(PSVT5(JROF,JLEV  ,JVAR)-PSVT5(JROF,JLEV+1,JVAR))*PRDELP5(JROF,JLEV+1) &
       &*PSVT1(JROF,JLEV+1,JVAR)
      PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + &
       &(PSVT5(JROF,JLEV  ,JVAR)-PSVT5(JROF,JLEV+1,JVAR))*ZED5 &
       &*PSVT1(JROF,JLEV+1,JVAR)
      
      PEVEL(JROF,JLEV) = PEVEL(JROF,JLEV) + PDT*_HALF_ *ZED
      ZED = _ZERO_
    
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------
! Dummy argument pd3y5 is added for consistency but not used in gnhpdvdad.
! If used, it should be passed with those values computed in paragraph 0.2
! and NOT as presently assumed with those after paragraph 6.

LLSLAG=.FALSE.
LLTWOTL=.FALSE.
CALL GNHPDVDAD(KPROMA,KPROMA,KSTART,KPROF,NFLEVG &
 &,LLSLAG,LLTWOTL,LRPLANE,LVSLWBC &
 &,RG,SIDPHI,SITLAF,SIDELP,SIRDEL &
 &,PRCORI,PRATATX,PRATATH &
 &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
 &,PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9 &
 &,PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,PRES0F &
 &,PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSVDT9 &
 &,PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM &
 &,PVORT0,PUT0L,PVT0L &
 &,PALPH0 &
 &,ZTNDPD,ZTNDVD,Z3DIVG,PD3Y0,ZD3Y9 &
 &,PUT5,PVT5,PLHU5,PLHV5,PUT95,PVT95,PLHU95,PLHV95 &
 &,PDIVT5,PEVEL5,PVVEL5,PRDELP5,PLNPR5,PLNPR95,PRES5F &
 &,PRTR5,PRRED5,PSPDT5,PSVDT5,PTT95,PSVDT95 &
 &,PKAP5,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5 &
 &,PVORT5,PUT5L,PVT5L &
 &,PALPH5 &
 &,Z3DIVG5,PD3Y5,ZD3Y95)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GNHDYNAD
