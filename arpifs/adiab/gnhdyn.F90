SUBROUTINE GNHDYN( &
 ! --- INPUT ------------------------------------------------------------------
 & CDCONF &
 &,KPROMA,KSTART,KPROF,KFPASS,PDT &
 &,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0,PTSOL,PQSOL &
 &,PUT0L,PVT0L,PTT0L,PQT0L,PSPT0L,PSVT0L,POROGL,POROGM &
 &,PTT0M,PQT0M,PSPT0M,PSVT0M,POROGLL,POROGMM,POROGLM &
 &,PSPDT0,PSVDT0,PSVDAUXT0,PRRED0,PLHU0,PLHV0 &
 &,PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M &
 &,PLT0L,PLT0M,PIT0L,PIT0M &
 &,PUT9,PVT9,PDIVT9,PTT9,PRES9F,PSPDT9,PSVDT9,PSVDAUXT9,PLHU9,PLHV9 &
 &,PTT9L,PSPT9L,PSPDT9L,PTT9M,PSPT9M,PSPDT9M &
 &,PRCORI,PGM,PRATATH,PRATATX,PSDVBC,PKENE,PEVEL,PVVEL &
 &,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM &
 &,PRES0,PRES0F,PRDELP,PLNPR0,PLNPR9,PALPH0,PRTR0,PKAP &
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 &,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPDT1,PSVDT1,PSVDAUXT1,PSPT1,PSVT1 &
 ! --- OUTPUT -----------------------------------------------------------------
 &,PD3Y0,PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PSVDSIC &
 ! --- INPUT-TEST -------------------------------------------------------------
 &,CDLOCK)

!**** *GNHDYN* - dynamic grid point calculations in nonhydrostatic

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space in the case
!           of nonhydrostatic equations ( Laprise vertical coordinate ).

!**   Interface.
!     ----------
!        *CALL* *GNHDYN(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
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
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PSVT0   - passive scalars at t.
!          PTSOL   - surface temperature.
!                    (currently unused, useful for delta m=1).
!          PQSOL   - surface specific humidity.
!                    (currently unused, useful for delta m=1).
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
!          PSVDAUXT0 - auxiliary variable for vert.div. at t (NVDVAR=4).
!          PRRED0  - reduced gas constant by (1.+Prond) in nh at t.
!          PLHU0   - half-level u-wind at t.
!          PLHV0   - half-level v-wind at t.
!          PSPDT0L - zonal derivative of Pcha at t.
!          PSPDT0M - meridian derivative of Pcha at t.
!          PSVDT0L - zonal derivative of dcha at t.
!          PSVDT0M - meridian derivative of dcha at t.
!          PLT0L   - zonal derivative of liquid water at t.
!          PLT0M   - meridian derivative of liquid water at t.
!          PIT0L   - zonal derivative of ice at t.
!          PIT0M   - meridian derivative of ice at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PTT9    - temperature at t-dt.
!          PRES9F  - pressure on a layer at t-dt.
!          PSPDT9  - pressure departure at t-dt.
!          PSVDT9  - vertical divergence at t-dt.
!          PSVDAUXT9 - auxiliary var. for vert.div. at t-dt (NVDVAR=4).
!          PLHU9   - half-level u-wind at t-dt.
!          PLHV9   - half-level v-wind at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPDT9L - zonal derivative of the t-dt pressure departure.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPDT9M - meridional derivative of the t-dt pressure departure.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          PGM     - mapping factor.
!          PRATATH - curvature term Cy = dm/dy (used when plane).
!          PRATATX - curvature term Cx = dm/dx (used when plane).
!          PSDVBC  - vertical integral of divergence which appears in the RHS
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

!        INPUT/OUTPUT:
!          PUT1    - t+dt term for the U-wind equation.
!                    (as input contains the non lagged physics).
!          PVT1    - t+dt term for the V-wind equation.
!                    (as input contains the non lagged physics).
!          PTT1    - t+dt term for the temperature equation.
!                    (as input contains the non lagged physics).
!          PQT1    - t+dt term for the humidity equation.
!                    (as input contains the non lagged physics).
!          PLT1    - t+dt term for the liquid water equation.
!                    (as input contains the non lagged physics).
!          PIT1    - t+dt term for the ice equation.
!                    (as input contains the non lagged physics).
!          PSPDT1  - t+dt term for the pressure departure equation.
!                    (as input contains the non lagged physics).
!          PSVDT1  - t+dt term for the vertical divergence equation.
!                    (as input contains the non lagged physics).
!          PSPT1   - t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).
!          PSVT1   - t+dt term for the passive scalars equation.
!                    (as input contains the non lagged physics).

!        OUTPUT:
!          PSVDAUXT1 - t+dt term for auxiliary variable d3 (NVDVAR=4).
!          PD3Y0   - term 'Y' at t.
!          PUSIC   - SI correction for U-wind equation.
!          PVSIC   - SI correction for V-wind equation.
!          PTSIC   - SI correction for temperature equation.
!          PSPSIC  - SI correction for continuity equation.
!          PSPDSIC - SI correction for "Pcha" equation.
!          PSVDSIC - SI correction for "dcha" equation.

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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
!        Radmila Bubnova *GMAP/COMPAS - stage MRE*

!     Modifications.
!     --------------
!        Original : 93-05-05
!        T. Szabo, D. Iorgulescu: 98-10-26 Correction of bugs in the new lbc
!        K. YESSAD: NOV 1999: cleanings.
!         - add missing comments (dummy arguments).
!         - use GNHPDVD to compute equations RHS. 
!         - make variable names consistent with the 'lacdyn' ones.
!         - correct "lrubc" and "delta m=1" cases.
!        R. El Khatib : 01-08-07 Pruning options      
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        P.Smolikova 02-09-30 : variable d4 in NH
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,LGRAQ    ,LGPL     ,LGPI     ,LSPL     ,LSPI
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD     ,RETV
USE YOMCT0   , ONLY : LSPRT    ,LRPLANE  ,LVSLWBC  ,LPC_OLD
USE YOMDYN   , ONLY : SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,&
            &BETADT   ,SITR     ,SITRA   ,LADVAMV
USE YOMGEM   , ONLY : RSTRET
USE YOMDYNA  , ONLY : NVDVAR   ,ND4SYS


IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)   :: KPROMA
INTEGER_M,INTENT(IN)   :: KSTART
INTEGER_M,INTENT(IN)   :: KPROF
INTEGER_M,INTENT(IN)   :: KFPASS
REAL_B,INTENT(IN)      :: PDT
REAL_B,INTENT(IN)      :: PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PIT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVORT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PTSOL(KPROMA)
REAL_B,INTENT(IN)      :: PQSOL(KPROMA)
REAL_B,INTENT(IN)      :: PUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT0L(KPROMA)
REAL_B,INTENT(IN)      :: PSVT0L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: POROGL(KPROMA)
REAL_B,INTENT(IN)      :: POROGM(KPROMA)
REAL_B,INTENT(IN)      :: PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT0M(KPROMA)
REAL_B,INTENT(IN)      :: PSVT0M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: POROGLL(KPROMA)
REAL_B,INTENT(IN)      :: POROGMM(KPROMA)
REAL_B,INTENT(IN)      :: POROGLM(KPROMA)
REAL_B,INTENT(IN)      :: PSPDT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVDT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVDAUXT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRRED0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLHU0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PLHV0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PSPDT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPDT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVDT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVDT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PIT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PIT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PDIVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRES9F(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPDT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVDT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVDAUXT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLHU9(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PLHV9(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PTT9L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT9L(KPROMA)
REAL_B,INTENT(IN)      :: PSPDT9L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT9M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT9M(KPROMA)
REAL_B,INTENT(IN)      :: PSPDT9M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRCORI(KPROMA)
REAL_B,INTENT(IN)      :: PGM(KPROMA)
REAL_B,INTENT(IN)      :: PRATATH(KPROMA)
REAL_B,INTENT(IN)      :: PRATATX(KPROMA)
REAL_B,INTENT(IN)      :: PSDVBC(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PKENE(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PEVEL(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PVVEL(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSGRTL(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSGRTM(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PGPHL(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PGPHM (KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PGRAWL(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PGRAWM(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PRES0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PRES0F(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLNPR0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLNPR9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PALPH0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRTR0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PKAP(KPROMA,NFLEVG)

! * INPUT/OUTOUT:
REAL_B,INTENT(INOUT)   :: PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PLT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PIT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSVDT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSVDAUXT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPT1(KPROMA)
REAL_B,INTENT(INOUT)   :: PSVT1(KPROMA,NFLEVG,KFPASS)

! * OUTPUT:
REAL_B,INTENT(OUT)     :: PD3Y0(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PUSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PVSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PTSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSPSIC(KPROMA)
REAL_B,INTENT(OUT)     :: PSPDSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSVDSIC(KPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZD3Y9 (KPROMA,NFLEVG)
REAL_B :: ZR0   (KPROMA,NFLEVG)
REAL_B :: ZSID  (KPROMA,NFLEVG)
REAL_B :: ZSIDL (KPROMA,NFLEVG)
REAL_B :: ZSIDM (KPROMA,NFLEVG)
REAL_B :: ZSIPR (KPROMA,NFLEVG)
REAL_B :: ZSIPR9(KPROMA,NFLEVG)
REAL_B :: ZSIPRL(KPROMA,NFLEVG)
REAL_B :: ZSIPRM(KPROMA,NFLEVG)
REAL_B :: ZSISP (KPROMA)
REAL_B :: ZSISPL(KPROMA)
REAL_B :: ZSISPM(KPROMA)
REAL_B :: ZSIT  (KPROMA,NFLEVG)
REAL_B :: ZSITL (KPROMA,NFLEVG)
REAL_B :: ZSITM (KPROMA,NFLEVG)
REAL_B :: ZSIVD (KPROMA,NFLEVG)
REAL_B :: ZTNDPD(KPROMA,NFLEVG)
REAL_B :: ZTNDVD(KPROMA,NFLEVG)
REAL_B :: ZTT0L (KPROMA,NFLEVG)
REAL_B :: ZTT0M (KPROMA,NFLEVG)
REAL_B :: Z3DIVG(KPROMA,NFLEVG)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IPROFS, JLEV, JROF, JVAR

! * LOCAL LOGICAL:
LOGICAL :: LLSLAG, LLTWOTL, LLGWADV

! * LOCAL REAL SCALARS:
REAL_B :: ZBDT, ZCPCV, ZDIM, ZED, ZRCV
REAL_B :: ZTNDGW_USELESS

!     ------------------------------------------------------------------

!      CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GNHDYN') CALL ABOR1('GNHDYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

LLSLAG=.FALSE.
LLTWOTL=.FALSE.
LLGWADV=.FALSE.
CALL GNHPDVD(KPROMA,KPROMA,KSTART,KPROF,NFLEVG &
 &,LLSLAG,LLTWOTL,LRPLANE,LVSLWBC &
 &,LLGWADV &
 &,RG,SIDPHI,SITLAF,SIDELP,SIRDEL &
 &,PRCORI,PRATATX,PRATATH &
 &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
 &,PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9 &
 &,PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9 &
 &,PRES0F,PRES9F,PRTR0,PRRED0,PSPDT0 &
 &,PSVDT0,PSVDAUXT0,PTT9,PSPDT9,PSVDT9 &
 &,PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM &
 &,PVORT0,PUT0L,PVT0L &
 &,PALPH0 &
 &,ZTNDPD,ZTNDVD,ZTNDGW_USELESS,Z3DIVG,PD3Y0,ZD3Y9 &
 &,'GNHPDVD')

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,q,ql,qi,Pcha,dcha:
!   (O3 not yet coded for NH)

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED=PDT*_HALF_*PEVEL(JROF,JLEV)
    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     &(PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     &(PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     &(PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     &(PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     &(PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     &(PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PQT1(JROF,JLEV  )=PQT1(JROF,JLEV  )+&
     &(PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PQT1(JROF,JLEV+1)=PQT1(JROF,JLEV+1)+&
     &(PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    IF ((LGPL.OR.LSPL).AND.LADVAMV) THEN
      PLT1(JROF,JLEV  )=PLT1(JROF,JLEV  )+&
       &(PLT0(JROF,JLEV  )-PLT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV  )
      PLT1(JROF,JLEV+1)=PLT1(JROF,JLEV+1)+&
       &(PLT0(JROF,JLEV  )-PLT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV+1)
    ENDIF

    IF ((LGPI.OR.LSPI).AND.LADVAMV) THEN
      PIT1(JROF,JLEV  )=PIT1(JROF,JLEV  )+&
       &(PIT0(JROF,JLEV  )-PIT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV  )
      PIT1(JROF,JLEV+1)=PIT1(JROF,JLEV+1)+&
       &(PIT0(JROF,JLEV  )-PIT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV+1)

    ENDIF

    PSPDT1(JROF,JLEV  )=PSPDT1(JROF,JLEV  )+&
     &(PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PSPDT1(JROF,JLEV+1)=PSPDT1(JROF,JLEV+1)+&
     &(PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PSVDT1(JROF,JLEV  )=PSVDT1(JROF,JLEV  )+&
     &(PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PSVDT1(JROF,JLEV+1)=PSVDT1(JROF,JLEV+1)+&
     &(PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

  ENDDO
ENDDO

! * Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG-1
    DO JROF=KSTART,KPROF
      ZED=PDT*_HALF_*PEVEL(JROF,JLEV)

      PSVT1(JROF,JLEV  ,JVAR)=PSVT1(JROF,JLEV  ,JVAR)+&
       &(PSVT0(JROF,JLEV  ,JVAR)-PSVT0(JROF,JLEV+1,JVAR))&
       &*ZED*PRDELP(JROF,JLEV  )
      PSVT1(JROF,JLEV+1,JVAR)=PSVT1(JROF,JLEV+1,JVAR)+&
       &(PSVT0(JROF,JLEV  ,JVAR)-PSVT0(JROF,JLEV+1,JVAR))&
       &*ZED*PRDELP(JROF,JLEV+1)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * Convert gradients of 'TV' to gradients of T if necessary.
!   If no gradient of Q approximate (for EUL NMI)

IF (LSPRT) THEN
  CALL GPRCP(KPROMA,KSTART,KPROF,NFLEVG,PQT0,PIT0,PLT0,ZSITL,ZR0,ZSITM)
! (ZSITL and ZSITM used as scratch space)
  DO JLEV=1,NFLEVG
    IF(LGRAQ) THEN
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         &*PQT0L(JROF,JLEV))/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         &*PQT0M(JROF,JLEV))/ZR0(JROF,JLEV)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
      ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZCPCV = _ONE_/(_ONE_-PKAP(JROF,JLEV))
    ZRCV  = ZCPCV - _ONE_
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PSGRTL(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PSGRTM(JROF,JLEV)
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)-PDT*ZRCV*PTT0(JROF,JLEV)*&
     &Z3DIVG(JROF,JLEV)
    PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)+PDT*ZTNDPD(JROF,JLEV)
    PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+PDT*ZTNDVD(JROF,JLEV)
  ENDDO
ENDDO

IF (NVDVAR == 4) THEN
! Personal warning:  PDT = 2*TSTEP for leap-frog scheme !!

  IF (ND4SYS == 1) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDAUXT9(JROF,JLEV)-&
         & PSVDT9(JROF,JLEV)-_TWO_*PD3Y0(JROF,JLEV)+&
         & _TWO_*ZD3Y9(JROF,JLEV)
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+_TWO_*(PD3Y0(JROF,JLEV) &
         & -ZD3Y9(JROF,JLEV))
      ENDDO
    ENDDO
  ELSEIF (ND4SYS == 2) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDT9(JROF,JLEV)-&
         & PSVDAUXT9(JROF,JLEV)-_TWO_*PD3Y0(JROF,JLEV)
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+_TWO_*(PD3Y0(JROF,JLEV) &
         & -ZD3Y9(JROF,JLEV))
      ENDDO
    ENDDO
  ELSEIF (ND4SYS == 3) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDT9(JROF,JLEV)-&
         & PSVDAUXT9(JROF,JLEV)-_TWO_*PD3Y0(JROF,JLEV)
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+_TWO_*(PD3Y0(JROF,JLEV) &
         & -PSVDT9(JROF,JLEV)+PSVDAUXT9(JROF,JLEV))
      ENDDO
    ENDDO
  ELSEIF (ND4SYS == 4) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDAUXT9(JROF,JLEV)-&
         & PSVDT9(JROF,JLEV)-_TWO_*PD3Y0(JROF,JLEV)+&
         & _TWO_*ZD3Y9(JROF,JLEV)
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+_TWO_*(PD3Y0(JROF,JLEV) &
         & -ZD3Y9(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF
ENDIF

PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
 & -PDT*PSDVBC(KSTART:KPROF,NFLEVG)/PRES0(KSTART:KPROF,NFLEVG)

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL ADVECTION.
!              ---------------------

! * U,V,T,q,ql,qi,Pcha,dcha:
!   (O3 not yet coded for NH)

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
     &+PDT* ((PVORT0(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)&
     &-PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
     &-PUT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
     &+PKENE(JROF,JLEV)*PRATATX(JROF))

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
     &+PDT* (-PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
     &-PRCORI(JROF)*PUT0(JROF,JLEV)&
     &-PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
     &+PVT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
     &-PKENE(JROF,JLEV)*PRATATH(JROF))

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     &-PDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     &+ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))

    IF(LGRAQ) THEN
      PQT1(JROF,JLEV)=PQT1(JROF,JLEV)&
       &-PDT*(PQT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PQT0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    IF (LSPL.AND.LGRAQ.AND.LADVAMV) THEN
      PLT1(JROF,JLEV)=PLT1(JROF,JLEV)&
       &-PDT*(PLT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PLT0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    IF (LSPI.AND.LGRAQ.AND.LADVAMV) THEN
      PIT1(JROF,JLEV)=PIT1(JROF,JLEV)&
       &-PDT*(PIT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PIT0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)&
     &-PDT*(PSPDT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     &+PSPDT0M(JROF,JLEV)*PVT0(JROF,JLEV))

    PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
     &-PDT*(PSVDT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     &+PSVDT0M(JROF,JLEV)*PVT0(JROF,JLEV))

  ENDDO
ENDDO

! * Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)&
       &-PDT*(PSVT0L(JROF,JLEV,JVAR)*PUT0(JROF,JLEV)&
       &+PSVT0M(JROF,JLEV,JVAR)*PVT0(JROF,JLEV))
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT.
!              --------------

ZBDT=_ZERO_
IF (CDCONF == 'A') THEN
  ZBDT=BETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F'.OR.CDCONF == 'M') THEN
  ZBDT=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-_TWO_*PDIVT0(JROF,JLEV)&
     &) * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
    ZSIPR9(JROF,JLEV)=PSPDT9(JROF,JLEV)-_TWO_*PSPDT0(JROF,JLEV)
    ZSIVD(JROF,JLEV)= PSVDT9(JROF,JLEV)-_TWO_*PSVDT0(JROF,JLEV)
    ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-_TWO_*PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-_TWO_*PTT0M(JROF,JLEV)
    ZSIPRL(JROF,JLEV)=PSPDT9L(JROF,JLEV)-_TWO_*PSPDT0L(JROF,JLEV)
    ZSIPRM(JROF,JLEV)=PSPDT9M(JROF,JLEV)-_TWO_*PSPDT0M(JROF,JLEV)

!   * Y term combination: Y+ first guess to enter iterations

    IF( LPC_OLD )THEN
      PD3Y0(JROF,JLEV)=_TWO_*PD3Y0(JROF,JLEV)-ZD3Y9(JROF,JLEV)
    ENDIF

  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZSISPL(JROF)=PSPT9L(JROF)-2*PSPT0L(JROF)
  ZSISPM(JROF)=PSPT9M(JROF)-2*PSPT0M(JROF)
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
    ZDIM = RG*RG/(RD*SITRA)
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*_HALF_
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*_HALF_
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*_HALF_
    PSPDSIC(JROF,JLEV)= -ZBDT*ZSIPR(JROF,JLEV)*PDT*_HALF_
    PSVDSIC(JROF,JLEV)= -ZBDT*ZDIM*ZSIVD(JROF,JLEV)*PDT*_HALF_
  ENDDO
ENDDO

IF ((NVDVAR==4).AND.(ND4SYS==4)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=PTSIC(JROF,JLEV)-ZBDT*(RD*SITR/RCVD)* &
       & PDT*(PSVDAUXT9(JROF,JLEV)-PSVDT9(JROF,JLEV) &
       & +ZD3Y9(JROF,JLEV))
      PSPDSIC(JROF,JLEV)=PSPDSIC(JROF,JLEV)-ZBDT*(RCPD/RCVD)* &
       & PDT*(PSVDAUXT9(JROF,JLEV)-PSVDT9(JROF,JLEV) &
       & +ZD3Y9(JROF,JLEV))
    ENDDO
  ENDDO
ENDIF

DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*_HALF_
ENDDO

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GNHDYN
