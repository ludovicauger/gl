SUBROUTINE GNHDYN( &
 ! --- INPUT ------------------------------------------------------------------
 & CDCONF,&
 & KPROMA,KSTART,KPROF,PDT,&
 & PUT0,PVT0,PTT0,PGFL,PVORT0,PDIVT0,PTSOL,PQSOL,&
 & PUT0L,PVT0L,PTT0L,PSPT0L,POROGL,POROGM,&
 & PTT0M,PSPT0M,POROGLL,POROGMM,POROGLM,&
 & PSPDT0,PSVDT0,PSVDAUXT0,PRRED0,PLHU0,PLHV0,&
 & PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,&
 & PUT9,PVT9,PDIVT9,PTT9,PRES9F,PSPDT9,PSVDT9,PSVDAUXT9,PLHU9,PLHV9,&
 & PTT9L,PSPT9L,PSPDT9L,PTT9M,PSPT9M,PSPDT9M,&
 & PRCORI,PGM,PRATATH,PRATATX,PSDVBC,PKENE,PEVEL,PVVEL,&
 & PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
 & PRES0,PRES0F,PRDELP,PLNPR0,PLNPR9,PALPH0,PRTR0,PKAP,&
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & PUT1,PVT1,PTT1,PGFLT1,PSPDT1,PSVDT1,PSVDAUXT1,PSPT1,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PD3Y0,PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PSVDSIC,&
 ! --- INPUT-TEST -------------------------------------------------------------
 & CDLOCK)  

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
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PGFL    - GFL variables at t.
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PTSOL   - surface temperature.
!                    (currently unused, useful for delta m=1).
!          PQSOL   - surface specific humidity.
!                    (currently unused, useful for delta m=1).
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
!          PSVDAUXT0 - auxiliary variable for vert.div. at t (NVDVAR=4).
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
!          PGFLT1  - t+dt term for GFL
!                    (as input contains the non lagged physics).
!          PSPDT1  - t+dt term for the pressure departure equation.
!                    (as input contains the non lagged physics).
!          PSVDT1  - t+dt term for the vertical divergence equation.
!                    (as input contains the non lagged physics).
!          PSVDAUXT1- t+dt term for auxiliary variable d3 (NVDVAR=4).
!                    (OUTPUT variable)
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

! Modifications
! -------------
!   Original : 93-05-05
!   T. Szabo, D. Iorgulescu: 98-10-26 Correction of bugs in the new lbc
!   K. YESSAD: NOV 1999: cleanings.
!    - add missing comments (dummy arguments).
!    - use GNHPDVD to compute equations RHS. 
!    - make variable names consistent with the 'lacdyn' ones.
!    - correct "lrubc" and "delta m=1" cases.
!   R. El Khatib : 01-08-07 Pruning options      
!   J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!   P.Smolikova 02-09-30 : variable d4 in NH
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LVSLWBC)
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD     ,RETV
USE YOMCT0   , ONLY : LSPRT    ,LRPLANE  ,LPC_OLD
USE YOMDYN   , ONLY : SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,&
 &                    BETADT   ,SITR     ,SITRA  
USE YOMGEM   , ONLY : RSTRET
USE YOMDYNA  , ONLY : NVDVAR   ,ND4SYS
USE YOMVX    , ONLY : VCFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       , YL      , YI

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PTSOL(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PQSOL(KPROMA) ! Argument NOT used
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0(KPROMA,NFLEVG) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES9F(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU9(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV9(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC(KPROMA,0:NFLEVG) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDAUXT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDSIC(KPROMA,NFLEVG) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZD3Y9 (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZR0   (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSID  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDL (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDM (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPR (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPR9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPRL(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPRM(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (KPROMA)
REAL(KIND=JPRB) :: ZSISPL(KPROMA)
REAL(KIND=JPRB) :: ZSISPM(KPROMA)
REAL(KIND=JPRB) :: ZSIT  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIVD (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTNDPD(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTNDVD(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0L (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0M (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: Z3DIVG(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDPHI (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDBBC (KPROMA)
REAL(KIND=JPRB) :: ZGWS  (KPROMA)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF,JGFL

LOGICAL :: LLSLAG, LLTWOTL, LLGWADV

REAL(KIND=JPRB) :: ZBDT, ZCPCV, ZDIM, ZED, ZRCV
REAL(KIND=JPRB) :: ZTNDGW_USELESS(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhpdvd.intfb.h"
#include "gprcp.intfb.h"
#include "seve.intfb.h"
#include "sidd.intfb.h"
#include "siptp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHDYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!      CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GNHDYN') CALL ABOR1('GNHDYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

LLSLAG=.FALSE.
LLTWOTL=.FALSE.
LLGWADV=.FALSE.
CALL GNHPDVD(KPROMA,KPROMA,KSTART,KPROF,NFLEVG,&
 & LLSLAG,LLTWOTL,LRPLANE,&
 & LLGWADV,&
 & RG,SIDPHI,SITLAF,SIDELP,SIRDEL,&
 & PRCORI,PRATATX,PRATATH,&
 & POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
 & PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9,&
 & PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,&
 & PRES0F,PRES9F,PRTR0,PRRED0,PSPDT0,&
 & PSVDT0,PSVDAUXT0,PTT9,PSPDT9,PSVDT9,&
 & PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
 & PVORT0,PUT0L,PVT0L,&
 & PALPH0,&
 & ZTNDPD,ZTNDVD,ZTNDGW_USELESS,Z3DIVG,PD3Y0,ZD3Y9,&
 & ZDBBC,ZDPHI,ZGWS,&
 & 'GNHPDVD')  

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,Pcha,dcha,GFL:

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
    VCFL(JLEV)=MAX(VCFL(JLEV),ABS(ZED*PRDELP(JROF,JLEV)))
    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

    PSPDT1(JROF,JLEV  )=PSPDT1(JROF,JLEV  )+&
     & (PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PSPDT1(JROF,JLEV+1)=PSPDT1(JROF,JLEV+1)+&
     & (PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

    PSVDT1(JROF,JLEV  )=PSVDT1(JROF,JLEV  )+&
     & (PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV  )  
    PSVDT1(JROF,JLEV+1)=PSVDT1(JROF,JLEV+1)+&
     & (PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
     & *ZED*PRDELP(JROF,JLEV+1)  

  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG-1
      DO JROF=KSTART,KPROF
        ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP)-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED*PRDELP(JROF,JLEV  )  
        PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)=&
         & PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP)-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED*PRDELP(JROF,JLEV+1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * Convert gradients of 'TV' to gradients of T if necessary.
!   If no gradient of Q approximate (for EUL NMI)

IF (LSPRT) THEN
  CALL GPRCP(NPROMA,KSTART,KPROF,NFLEVG,PGFL(1,1,YQ%MP),&
   & PGFL(1,1,YI%MP),PGFL(1,1,YL%MP),ZSITL,ZR0,ZSITM)  
! (ZSITL and ZSITM used as scratch space)
  DO JLEV=1,NFLEVG
    IF(YQ%LCDERS) THEN
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         & *PGFL(JROF,JLEV,YQ%MPL))/ZR0(JROF,JLEV)  
        ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         & *PGFL(JROF,JLEV,YQ%MPM))/ZR0(JROF,JLEV)  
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
    ZCPCV = 1.0_JPRB/(1.0_JPRB-PKAP(JROF,JLEV))
    ZRCV  = ZCPCV - 1.0_JPRB
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PSGRTL(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PSGRTM(JROF,JLEV)
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)-PDT*ZRCV*PTT0(JROF,JLEV)*&
     & Z3DIVG(JROF,JLEV)  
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
         & PSVDT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)+&
         & 2.0_JPRB*ZD3Y9(JROF,JLEV)  
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+2.0_JPRB*(PD3Y0(JROF,JLEV) &
         & -ZD3Y9(JROF,JLEV))  
      ENDDO
    ENDDO
  ELSEIF (ND4SYS == 2) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDT9(JROF,JLEV)-&
         & PSVDAUXT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)  
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+2.0_JPRB*(PD3Y0(JROF,JLEV) &
         & -ZD3Y9(JROF,JLEV))  
      ENDDO
    ENDDO
  ELSEIF (ND4SYS == 3) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDT9(JROF,JLEV)-&
         & PSVDAUXT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)  
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+2.0_JPRB*(PD3Y0(JROF,JLEV) &
         & -PSVDT9(JROF,JLEV)+PSVDAUXT9(JROF,JLEV))  
      ENDDO
    ENDDO
  ELSEIF (ND4SYS == 4) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSVDAUXT1(JROF,JLEV)=PSVDAUXT9(JROF,JLEV)-&
         & PSVDT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)+&
         & 2.0_JPRB*ZD3Y9(JROF,JLEV)  
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+2.0_JPRB*(PD3Y0(JROF,JLEV) &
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
     & +PDT* ((PVORT0(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)&
     & -PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
     & -PUT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
     & +PKENE(JROF,JLEV)*PRATATX(JROF))  

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
     & +PDT* (-PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
     & -PRCORI(JROF)*PUT0(JROF,JLEV)&
     & -PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
     & +PVT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
     & -PKENE(JROF,JLEV)*PRATATH(JROF))  

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     & -PDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))  

    PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)&
     & -PDT*(PSPDT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +PSPDT0M(JROF,JLEV)*PVT0(JROF,JLEV))  

    PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
     & -PDT*(PSVDT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +PSVDT0M(JROF,JLEV)*PVT0(JROF,JLEV))  

  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
         & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-PDT* &
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*PUT0(JROF,JLEV)&
         & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*PVT0(JROF,JLEV))  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT.
!              --------------

ZBDT=0.0_JPRB
IF (CDCONF == 'A') THEN
  ZBDT=BETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F'.OR.CDCONF == 'M') THEN
  ZBDT=0.0_JPRB
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV)&
     & ) * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))  
    ZSIPR9(JROF,JLEV)=PSPDT9(JROF,JLEV)-2.0_JPRB*PSPDT0(JROF,JLEV)
    ZSIVD(JROF,JLEV)= PSVDT9(JROF,JLEV)-2.0_JPRB*PSVDT0(JROF,JLEV)
    ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2.0_JPRB*PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2.0_JPRB*PTT0M(JROF,JLEV)
    ZSIPRL(JROF,JLEV)=PSPDT9L(JROF,JLEV)-2.0_JPRB*PSPDT0L(JROF,JLEV)
    ZSIPRM(JROF,JLEV)=PSPDT9M(JROF,JLEV)-2.0_JPRB*PSPDT0M(JROF,JLEV)

!   * Y term combination: Y+ first guess to enter iterations

    IF( LPC_OLD )THEN
      PD3Y0(JROF,JLEV)=2.0_JPRB*PD3Y0(JROF,JLEV)-ZD3Y9(JROF,JLEV)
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
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*0.5_JPRB
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*0.5_JPRB
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*0.5_JPRB
    PSPDSIC(JROF,JLEV)= -ZBDT*ZSIPR(JROF,JLEV)*PDT*0.5_JPRB
    PSVDSIC(JROF,JLEV)= -ZBDT*ZDIM*ZSIVD(JROF,JLEV)*PDT*0.5_JPRB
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
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*0.5_JPRB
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

IF (LHOOK) CALL DR_HOOK('GNHDYN',1,ZHOOK_HANDLE)
END SUBROUTINE GNHDYN
