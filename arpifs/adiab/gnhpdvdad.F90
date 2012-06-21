SUBROUTINE GNHPDVDAD(KPROMA,KPROMNH,KSTART,KPROF,KFLEV,&
 & LDSLAG,LDTWOTL,LDPLANE,&
 & PRG,PSIDPHI,PSITLAF,PSIDELP,PSIRDEL,&
 & PRCORI,PRATATX,PRATATH,&
 & POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
 & PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9,&
 & PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,PRES0F,&
 & PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSVDT9,&
 & PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
 & PVORT0,PUT0L,PVT0L,&
 & PALPH0,&
 & PTNDPD,PTNDVD,P3DIVG,PD3Y0,PD3Y9,&
 & PUT5,PVT5,PLHU5,PLHV5,PUT95,PVT95,PLHU95,PLHV95,&
 & PDIVT5,PEVEL5,PVVEL5,PRDELP5,PLNPR5,PLNPR95,PRES5F,&
 & PRTR5,PRRED5,PSPDT5,PSVDT5,PTT95,PSVDT95,&
 & PKAP5,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5,&
 & PVORT5,PUT5L,PVT5L,&
 & PALPH5,&
 & P3DIVG5,PD3Y5,PD3Y95)  

#ifdef DOC
!**** *GNHPDVDAD* 
!        Computes tendencies of d and P-hat for non-hydrostatic dynamics.
!        Adjoint version of gnhpdvdtl
!        The code currently present is valid only for the obsolete options
!        NPDVAR=0 and NVDVAR=0.
!        The code for NPDVAR=2 and NVDVAR>=3 has not yet bben provided.

!     Purpose.
!     --------
!        Computes tendencies of d (rescaled "pseudo" vertical divergence)
!        and P-hat (rescaled pressure departure) for non-hydrostatic dynamics.
!        Also computes intermediate quantities for variable Y
!        (non linear part of the 3D divergence)
!        used in the semi-implicit (SI) scheme.
!        Part of these intermediate arrays are also stored under cpgad for
!        the case of NSITER=1 (extra simulation loop in nhs)

!**   Interface.
!     ----------
!        *CALL* *GNHPDVDAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT/OUTPUT:
!          KPROMA   - horizontal dimension.
!          KPROMNH  - horizontal dimension of non-hydrostatic work tables
!                     (KPROMNH= KPROMA if LNHDYN=.TRUE.)
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - nomber of layers.
!          LDSLAG   - .T./.F.: Semi-Lagrangian/Eulerian scheme.
!          LDTWOTL  - .T./.F.: 2TL/3TL semi-Lagrangian scheme.
!          LDPLANE  - .T./.F.: Plane/Spherical geometry.
!          PRG      - constant g (gravitation acceleration).
!          PSIDPHI  - geopotential differences across layers for SI ref state.
!          PSITLAF  - full level pressures (on layers) for SI ref state.
!          PSIDELP  - Pressure differences across layers for SI ref state.
!          PSIRDEL  - 1/PSIDELP. 
!          PRCORI   - Coriolis parameter 2.OMEGA .
!          PRATATX  - curvature term Cx = dm/dx (used when plane).
!          PRATATH  - curvature term Cy = dm/dy (used when plane).
!          POROGL   - zonal component of the orography gradient.
!          POROGM   - meridian component of the orography gradient.
!          POROGLL  - zonal derivative of POROGL.
!          POROGMM  - meridian derivative of POROGM.
!          POROGLM  - meridian derivative of POROGL.
!          PUT0     - U-component of the wind at t on layers.
!          PVT0     - V-component of the wind at t on layers.
!          PLHU0    - U-component of the wind at t on interlayers.
!          PLHV0    - V-component of the wind at t on interlayers.
!          PUT9     - U-component of the wind at t-dt on layers.
!          PVT9     - V-component of the wind at t-dt on layers.
!          PLHU9    - U-component of the wind at t-dt on interlayers.
!          PLHV9    - V-component of the wind at t-dt on interlayers.
!          PDIVT0   - divergence at t.
!          PEVEL    - ETADOT dP/dETA at t.
!          PVVEL    - w/P a t.
!          PRDELP   - 1/(pressure depth of layers at t).
!          PLNPR0   - logarithm of ratio of pressure at t.
!          PLNPR9   - logarithm of ratio of pressure at t-dt.
!          PRES0F   - pressure on a layer at t.
!          PRTR0    - RT/(1 + P-hat) at t (R=air constant).
!          PRRED0   - R/(1 + P-hat) at t.
!          PSPDT0   - rescaled pressure departure "P-hat" at t.
!          PSVDT0   - rescaled "pseudo" vertical divergence "d" at t.
!          PTT9     - temperature at t-dt.
!          PSVDT9   - rescaled "pseudo" vertical divergence "d" at t-dt.
!          PKAP     - R/CP at t.
!          PSGRTL   - zonal component of the pressure force
!                     (grad(phi)+RT grad(p)).
!          PSGRTM   - meridian component of the pressure force.
!          PGPHL    - zonal comp. of geopotential gradient on interlayers.
!          PGPHM    - meridian comp. of geopotential gradient on interlayers.
!          PGRAWL   - zonal comp. of (g*w) gradient on interlayers.
!          PGRAWM   - meridian comp. of (g*w) gradient on interlayers.
!          PVORT0   - vorticity at time t.
!          PUT0L    - zonal derivative of U-wind at time t.
!          PVT0L    - zonal derivative of V-wind at time t.
!          PALPH0   - logarithmic pressure depth of half-layers at t.

!        INPUT (TRAJECTORY):
!          PUT5     - U-component of the wind at t on layers.
!          PVT5     - V-component of the wind at t on layers.
!          PLHU5    - U-component of the wind at t on interlayers.
!          PLHV5    - V-component of the wind at t on interlayers.
!          PUT95    - U-component of the wind at t-dt on layers.
!          PVT95    - V-component of the wind at t-dt on layers.
!          PLHU95   - U-component of the wind at t-dt on interlayers.
!          PLHV95   - V-component of the wind at t-dt on interlayers.
!          PDIVT5   - divergence at t.
!          PEVEL5   - ETADOT dP/dETA at t.
!          PVVEL5   - w/P a t.
!          PRDELP5  - 1/(pressure depth of layers at t).
!          PLNPR5   - logarithm of ratio of pressure at t.
!          PLNPR95  - logarithm of ratio of pressure at t-dt.
!          PRES5F   - pressure on a layer at t.
!          PRTR5    - RT/(1 + P-hat) at t (R=air constant).
!          PRRED5   - R/(1 + P-hat) at t.
!          PSPDT5   - rescaled pressure departure "P-hat" at t.
!          PSVDT5   - rescaled "pseudo" vertical divergence "d" at t.
!          PTT95    - temperature at t-dt.
!          PSVDT95  - rescaled "pseudo" vertical divergence "d" at t-dt.
!          PKAP5    - R/CP at t.
!          PGPHL5   - zonal comp. of geopotential gradient on interlayers.
!          PGPHM5   - meridian comp. of geopotential gradient on interlayers.
!          PGRAWL5  - zonal comp. of (g*w) gradient on interlayers.
!          PGRAWM5  - meridian comp. of (g*w) gradient on interlayers.
!          PVORT5   - vorticity at time t.
!          PUT5L    - zonal derivative of U-wind at time t.
!          PVT5L    - zonal derivative of V-wind at time t.
!          PALPH5   - logarithmic pressure depth of half-layers at t.

!        INPUT/OUTPUT=0.:
!          PTNDPD   - explicit adiabatic contribution in RHS of "P-hat" eqn.
!          PTNDVD   - explicit adiabatic contribution in RHS of "d" eqn.
!          P3DIVG   - true 3D divergence, used in the
!                     explicit adiabatic contribution in RHS of "T" eqn.
!          PD3Y0    - intermediate quantity at t for computation of Y.
!          PD3Y9    - intermediate quantity at t-dt for computation of Y.

!        INPUT (TRAJECTORY): see "0" arrays for description
!          P3DIVG5
!          PD3Y5
!          PD3Y95

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!           None
!           Currently called by GNHDYNTL
!           To be later called by CPGTL for both EUL and SL schemes after
!            call to GPHLUV.

!     Reference.
!     ----------
!             Arpege documentation 

!     Author.
!     -------
!        C. FISCHER after routine GNHPDVD coded by
!            K. YESSAD who himself was inspired by the code introduced
!            by M. JANOUSEK and R. BUBNOVA in GNHDYN and LACDYN.
!   and  M. CHARRON who provided the first version of the TL/nhs code

! Modifications
! -------------
!   Original : 99-11-23
!   Modified : JAN 2001 by Radmila B. and adapted to AD code by C. Fischer:
!              correction of bug and introducing
!              Dirichlet condition for pressure at the top.
!   C. Fischer:01-04-19 somehow adapted to Petra's corrections for cy24t1
!   A. Deckmyn:01-10-19 bug correction for Petra's version
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   03-Jun-2004 J. Masek   NH cleaning (LDVSLWBC)
! End Modifications
!     ------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LNHDYN
!USE YOMDYNA  , ONLY : NVDVAR   ,NPDVAR
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL                          :: LDSLAG ! Argument NOT used
LOGICAL                          :: LDTWOTL ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDPLANE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIDPHI(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSITLAF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIDELP(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIRDEL(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLHU0(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLHV0(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLHU9(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLHV9(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVVEL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLNPR0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLNPR9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRES0F(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRTR0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRRED0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRAWL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRAWM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PALPH0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNDPD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNDVD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P3DIVG(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU5(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV5(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU95(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV95(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES5F(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWM5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DIVG5(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PD3Y5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PD3Y95(KPROMA,KFLEV) ! Argument NOT used

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZRG2, ZAL5, ZAL, ZCL5, ZCL, ZACUGF, ZACVGF&
 & ,ZJACOB, ZDELTU, ZDELTV, ZDIFFU&
 & ,ZDIFFV, ZWSL5, ZWSL, ZDELF5, ZDELF0, ZDELF95&
 & ,ZDELF9, ZLVG0, ZLVG9, ZLVGW, ZED15, ZED1, ZED25&
 & ,ZED2, ZPOMER5, ZPOMER, ZEPN5, ZEPN, ZPOMTP5, ZPOMTP, ZEPNTP5, ZEPNTP&
 & ,ZED35, ZED3, ZED45, ZED4, ZPOMBT5, ZPOMBT, ZEPNBT5, ZEPNBT, ZCPCV5, ZCPCV&
 & ,ZWB15, ZWB1, ZWC15, ZWC1  

REAL(KIND=JPRB) :: ZPTILD(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPTILD5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDPHI (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPDVDAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LNHDYN) THEN
  CALL ABOR1('GNHPDVDAD: NH CASE NOT YET CODED')
ENDIF

!     ------------------------------------------------------------------

!*       0. Set local variables to zero

ZRG2=0.0_JPRB 
ZAL=0.0_JPRB 
ZCL=0.0_JPRB 
ZACUGF=0.0_JPRB 
ZACVGF=0.0_JPRB
ZJACOB=0.0_JPRB 
ZDELTU=0.0_JPRB 
ZDELTV=0.0_JPRB 
ZDIFFU=0.0_JPRB
ZDIFFV=0.0_JPRB 
ZWB1=0.0_JPRB
ZWC1=0.0_JPRB
ZWSL=0.0_JPRB 
ZDELF0=0.0_JPRB 
ZDELF9=0.0_JPRB 
ZLVG0=0.0_JPRB 
ZLVG9=0.0_JPRB 
ZLVGW=0.0_JPRB 
ZED1=0.0_JPRB 
ZED2=0.0_JPRB 
ZPOMER=0.0_JPRB 
ZEPN=0.0_JPRB 
ZPOMTP=0.0_JPRB 
ZEPNTP=0.0_JPRB
ZED3=0.0_JPRB 
ZED4=0.0_JPRB 
ZPOMBT=0.0_JPRB 
ZEPNBT=0.0_JPRB 
ZCPCV=0.0_JPRB
ZPTILD=0.0_JPRB
ZDPHI=0.0_JPRB

!     ------------------------------------------------------------------

ZRG2=PRG*PRG

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!   calculation of p-pi for diff. variables for pressure departure
    ZPTILD5(JROF,JLEV) = PSPDT5(JROF,JLEV) * PSITLAF(JLEV)

!   calculation of part of d (pseudo vert. divergence)
    ZDPHI(JROF,JLEV)=PSIDPHI(JLEV)

  ENDDO
ENDDO

!*       1.4 Add compressibility term to P*

DO JLEV=KFLEV,1,-1
  DO JROF=KPROF,KSTART,-1
    ZCPCV5= 1.0_JPRB/(1.0_JPRB-PKAP5(JROF,JLEV))
    P3DIVG (JROF,JLEV) = P3DIVG (JROF,JLEV) - &
     & ZCPCV5*PSPDT5(JROF,JLEV)*PTNDPD(JROF,JLEV)  
    PSPDT0(JROF,JLEV) = PSPDT0(JROF,JLEV) - &
     & ZCPCV5*P3DIVG5(JROF,JLEV)*PTNDPD(JROF,JLEV)  
    ZCPCV = ZCPCV - &
     & PSPDT5(JROF,JLEV)*P3DIVG5(JROF,JLEV)*PTNDPD(JROF,JLEV)  
    PRES0F(JROF,JLEV) = PRES0F(JROF,JLEV) - &
     & ( ZCPCV5*P3DIVG5(JROF,JLEV)+PVVEL5(JROF,JLEV) )&
     & /PSITLAF(JLEV) *PTNDPD(JROF,JLEV)  
    ZCPCV = ZCPCV - &
     & PRES5F(JROF,JLEV)*P3DIVG5(JROF,JLEV)/PSITLAF(JLEV) *PTNDPD(JROF,JLEV)  
    P3DIVG(JROF,JLEV) = P3DIVG (JROF,JLEV) - &
     & PRES5F(JROF,JLEV)*ZCPCV5/PSITLAF(JLEV) *PTNDPD(JROF,JLEV)  
    PVVEL(JROF,JLEV) = PVVEL(JROF,JLEV) - &
     & PRES5F(JROF,JLEV)/PSITLAF(JLEV) *PTNDPD(JROF,JLEV)  
    PKAP(JROF,JLEV) = PKAP(JROF,JLEV) + &
     & ZCPCV / (1.0_JPRB-PKAP5(JROF,JLEV))**2  
    ZCPCV = 0.0_JPRB
  ENDDO
ENDDO

!*       1.3 Finish Corrective Terms of Small d* and Prond* Evolution

DO JROF=KPROF,KSTART,-1
  ZED15=0.5_JPRB*PSVDT5(JROF,1)*PRDELP5(JROF,1)
  ZED25=0.5_JPRB*PSITLAF(1)*PRDELP5(JROF,1)
  ZPOMTP5= PSIRDEL(1)/PRDELP5(JROF,1)
  ZEPNTP5=-0.5_JPRB*PSPDT5(JROF,1)*PRDELP5(JROF,1)/PSITLAF(1)

  ZED35=0.5_JPRB*PSVDT5(JROF,KFLEV)*PRDELP5(JROF,KFLEV)
  ZED45=0.5_JPRB*PSITLAF(KFLEV)*PRDELP5(JROF,KFLEV)
  ZPOMBT5= PSIRDEL(KFLEV)/PRDELP5(JROF,KFLEV)
  ZEPNBT5=-0.5_JPRB*PSPDT5(JROF,KFLEV)*PRDELP5(JROF,KFLEV)/PSITLAF(KFLEV)

  ZEPNBT = ZEPNBT + &
   & PEVEL5(JROF,KFLEV-1)*(PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*PTNDPD(JROF,KFLEV)
  PEVEL (JROF,KFLEV-1) = PEVEL (JROF,KFLEV-1) + &
   & (PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*ZEPNBT5 *PTNDPD(JROF,KFLEV)  
  PTNDPD(JROF,KFLEV) = 0.0_JPRB

  ZEPNTP = ZEPNTP + &
   & PEVEL5(JROF,1)*( PSITLAF(2)-PSITLAF(1) ) *PTNDPD(JROF,1)  
  PEVEL (JROF,1) = PEVEL (JROF,1) + &
   & ( PSITLAF(2)-PSITLAF(1) ) * ZEPNTP5 *PTNDPD(JROF,1)  
  PTNDPD(JROF,1) = 0.0_JPRB

  ZED3 = ZED3 - &
   & PEVEL5(JROF,KFLEV-1)*( PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB ) &
   & *PTNDVD(JROF,KFLEV)  
  PEVEL(JROF,KFLEV-1) = PEVEL(JROF,KFLEV-1) - &
   & ZED35*( PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB ) *PTNDVD(JROF,KFLEV)  
  ZED4 = ZED4 - &
   & PEVEL5(JROF,KFLEV-1)*PSVDT5(JROF,KFLEV-1)*PTNDVD(JROF,KFLEV)* &
   & (1.0_JPRB-PSIDELP(KFLEV-1)*PRDELP5(JROF,KFLEV-1)*ZPOMBT5)/PSITLAF(KFLEV-1)
  PSVDT0(JROF,KFLEV-1) = PSVDT0(JROF,KFLEV-1) - &
   & PEVEL5(JROF,KFLEV-1)*PTNDVD(JROF,KFLEV)*PTNDVD(JROF,KFLEV)*ZED45* &
   & (1.0_JPRB-PSIDELP(KFLEV-1)*PRDELP5(JROF,KFLEV-1)*ZPOMBT5)/PSITLAF(KFLEV-1)
  PEVEL (JROF,KFLEV-1) = PEVEL (JROF,KFLEV-1) - &
   & PSVDT5(JROF,KFLEV-1)*PTNDVD(JROF,KFLEV)*ZED45* &
   & (1.0_JPRB-PSIDELP(KFLEV-1)*PRDELP5(JROF,KFLEV-1)*ZPOMBT5)/PSITLAF(KFLEV-1)
  ZPOMBT = ZPOMBT + &
   & PEVEL5(JROF,KFLEV-1)*PSVDT5(JROF,KFLEV-1)*ZED45* &
   & PSIDELP(KFLEV-1)*PRDELP5(JROF,KFLEV-1)/PSITLAF(KFLEV-1) &
   & *PTNDVD(JROF,KFLEV)  
  PRDELP (JROF,KFLEV-1) = PRDELP (JROF,KFLEV-1) + &
   & PEVEL5(JROF,KFLEV-1)*PSVDT5(JROF,KFLEV-1)*ZED45* &
   & PSIDELP(KFLEV-1)*ZPOMBT5/PSITLAF(KFLEV-1) &
   & *PTNDVD(JROF,KFLEV)  

  ZED1 = ZED1 + &
   & PEVEL5(JROF,1) * ( PSITLAF(2)/PSITLAF(1)-3._JPRB ) *PTNDVD(JROF,1)  
  PEVEL (JROF,1) = PEVEL (JROF,1) + &
   & ZED15 * ( PSITLAF(2)/PSITLAF(1)-3._JPRB ) *PTNDVD(JROF,1)  
  ZED2 = ZED2 + &
   & PEVEL5(JROF,1) * PSVDT5(JROF,2) * &
   & ( 1.0_JPRB-PSIDELP(2) * PRDELP5(JROF,2) * ZPOMTP5 )/PSITLAF(2) &
   & *PTNDVD(JROF,1)  
  PSVDT0(JROF,2) = PSVDT0(JROF,2) + &
   & PEVEL5(JROF,1) * ZED25 * &
   & ( 1.0_JPRB-PSIDELP(2) * PRDELP5(JROF,2) * ZPOMTP5 )/PSITLAF(2) &
   & *PTNDVD(JROF,1)  
  PEVEL (JROF,1) = PEVEL (JROF,1) + &
   & PSVDT5(JROF,2) * ZED25 * &
   & ( 1.0_JPRB-PSIDELP(2) * PRDELP5(JROF,2) * ZPOMTP5 )/PSITLAF(2) &
   & *PTNDVD(JROF,1)  
  ZPOMTP = ZPOMTP - &
   & PEVEL5(JROF,1) * PSVDT5(JROF,2) * ZED25 * &
   & PSIDELP(2) * PRDELP5(JROF,2) /PSITLAF(2) *PTNDVD(JROF,1)  
  PRDELP (JROF,2) = PRDELP (JROF,2) - &
   & PEVEL5(JROF,1) * PSVDT5(JROF,2) * ZED25 * &
   & PSIDELP(2) * ZPOMTP5 /PSITLAF(2) *PTNDVD(JROF,1)  

  PSPDT0(JROF,KFLEV) = PSPDT0(JROF,KFLEV) -0.5_JPRB/PSITLAF(KFLEV)* &
   & PRDELP5(JROF,KFLEV) *ZEPNBT  
  PRDELP (JROF,KFLEV) = PRDELP (JROF,KFLEV) -0.5_JPRB/PSITLAF(KFLEV)* &
   & PSPDT5(JROF,KFLEV) *ZEPNBT  
  ZEPNBT = 0.0_JPRB
  PRDELP(JROF,KFLEV) = PRDELP(JROF,KFLEV) &
   & -PSIRDEL(KFLEV)/PRDELP5(JROF,KFLEV)**2 *ZPOMBT  
  ZPOMBT = 0.0_JPRB
  PRDELP(JROF,KFLEV) = PRDELP(JROF,KFLEV) + &
   & 0.5_JPRB*PSITLAF(KFLEV) *ZED4  
  ZED4 = 0.0_JPRB
  PSVDT0(JROF,KFLEV) = PSVDT0(JROF,KFLEV) + &
   & 0.5_JPRB*PRDELP5(JROF,KFLEV) *ZED3  
  PRDELP (JROF,KFLEV) = PRDELP (JROF,KFLEV) + &
   & 0.5_JPRB*PSVDT5(JROF,KFLEV) *ZED3  
  ZED3 = 0.0_JPRB

  PRDELP(JROF,1) = PRDELP(JROF,1) -0.5_JPRB/PSITLAF(1)* &
   & PSPDT5(JROF,1) *ZEPNTP  
  PSPDT0(JROF,1) = PSPDT0(JROF,1) -0.5_JPRB/PSITLAF(1)* &
   & PRDELP5(JROF,1) *ZEPNTP  
  ZEPNTP = 0.0_JPRB
  PRDELP(JROF,1) = PRDELP(JROF,1) -PSIRDEL(1)/PRDELP5(JROF,1)**2 *ZPOMTP
  ZPOMTP = 0.0_JPRB
  PRDELP(JROF,1) = PRDELP(JROF,1) +0.5_JPRB*PSITLAF(1) *ZED2
  ZED2 = 0.0_JPRB
  PRDELP (JROF,1) = PRDELP (JROF,1) +0.5_JPRB*PSVDT5(JROF,1) *ZED1
  PSVDT0(JROF,1) = PSVDT0(JROF,1) +0.5_JPRB*PRDELP5(JROF,1) *ZED1
  ZED1 = 0.0_JPRB
ENDDO

DO JLEV=KFLEV-1,2,-1
  DO JROF=KPROF,KSTART,-1
    ZED15=0.5_JPRB*PSVDT5(JROF,JLEV)*PRDELP5(JROF,JLEV)
    ZED25=0.5_JPRB*PSITLAF(JLEV)*PRDELP5(JROF,JLEV)
    ZPOMER5= PSIRDEL(JLEV)/PRDELP5(JROF,JLEV)
    ZEPN5=-0.5_JPRB*PSPDT5(JROF,JLEV)*PRDELP5(JROF,JLEV)/PSITLAF(JLEV)

    PEVEL(JROF,JLEV  ) = PEVEL(JROF,JLEV  ) + &
     & ( PSITLAF(JLEV+1)-PSITLAF(JLEV  ) )*ZEPN5 *PTNDPD(JROF,JLEV)  
    PEVEL(JROF,JLEV-1) = PEVEL(JROF,JLEV-1) + &
     & ( PSITLAF(JLEV  )-PSITLAF(JLEV-1) )*ZEPN5 *PTNDPD(JROF,JLEV)  
    ZEPN = ZEPN + &
     & (&
     & PEVEL5(JROF,JLEV  )*( PSITLAF(JLEV+1)-PSITLAF(JLEV  ) ) +&
     & PEVEL5(JROF,JLEV-1)*( PSITLAF(JLEV  )-PSITLAF(JLEV-1) )&
     & ) *PTNDPD(JROF,JLEV)  
    PTNDPD(JROF,JLEV) = 0.0_JPRB
    
    PEVEL(JROF,JLEV  ) = PEVEL(JROF,JLEV  ) + &
     & (PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB)*ZED15 *PTNDVD(JROF,JLEV)  
    PEVEL(JROF,JLEV-1) = PEVEL(JROF,JLEV-1) - &
     & (PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB)*ZED15 *PTNDVD(JROF,JLEV)  
    ZED1 = ZED1 + &
     & ( PEVEL5(JROF,JLEV  )* (PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB) -&
     & PEVEL5(JROF,JLEV-1)* (PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB)  ) &
     & *PTNDVD(JROF,JLEV)  

    PEVEL(JROF,JLEV) = PEVEL(JROF,JLEV) + ZED25* &
     & PSVDT5(JROF,JLEV+1)*PTNDVD(JROF,JLEV)* &
     & (1.0_JPRB-PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER5)/PSITLAF(JLEV+1)
    PSVDT0(JROF,JLEV+1) = PSVDT0(JROF,JLEV+1) + ZED25* &
     & PEVEL5(JROF,JLEV)*PTNDVD(JROF,JLEV)* &
     & (1.0_JPRB-PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER5)/PSITLAF(JLEV+1)
    PRDELP(JROF,JLEV+1) = PRDELP(JROF,JLEV+1) + ZED25* &
     & PEVEL5(JROF,JLEV)*PSVDT5(JROF,JLEV+1)* &
     & ( -PSIDELP(JLEV+1)*ZPOMER5 )/PSITLAF(JLEV+1) &
     & *PTNDVD(JROF,JLEV)  
    ZPOMER = ZPOMER + ZED25* &
     & PEVEL5(JROF,JLEV)*PSVDT5(JROF,JLEV+1)* &
     & ( -PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1) )/PSITLAF(JLEV+1) &
     & *PTNDVD(JROF,JLEV)  
    PEVEL(JROF,JLEV-1) = PEVEL(JROF,JLEV-1) - ZED25* &
     & PSVDT5(JROF,JLEV-1)*PTNDVD(JROF,JLEV)* &
     & (1.0_JPRB-PSIDELP(JLEV-1)*PRDELP5(JROF,JLEV-1)*ZPOMER5)/PSITLAF(JLEV-1)
    PSVDT0(JROF,JLEV-1) = PSVDT0(JROF,JLEV-1) - ZED25* &
     & PEVEL5(JROF,JLEV-1)*PTNDVD(JROF,JLEV)* &
     & (1.0_JPRB-PSIDELP(JLEV-1)*PRDELP5(JROF,JLEV-1)*ZPOMER5)/PSITLAF(JLEV-1)
    ZPOMER = ZPOMER - ZED25* &
     & PEVEL5(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)* &
     & (-PSIDELP(JLEV-1)*PRDELP5(JROF,JLEV-1))/PSITLAF(JLEV-1) &
     & *PTNDVD(JROF,JLEV)  
    PRDELP(JROF,JLEV-1) = PRDELP(JROF,JLEV-1) - ZED25* &
     & PEVEL5(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)* &
     & (-PSIDELP(JLEV-1)*ZPOMER5)/PSITLAF(JLEV-1) &
     & *PTNDVD(JROF,JLEV)  
    ZED2 = ZED2 + &
     & ( PEVEL5(JROF,JLEV)*PSVDT5(JROF,JLEV+1)&
     & *(1.0_JPRB-PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER5)&
     & /PSITLAF(JLEV+1)           -&
     & PEVEL5(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)*(1.0_JPRB-PSIDELP(JLEV-1)*&
     & PRDELP5(JROF,JLEV-1)*ZPOMER5)/PSITLAF(JLEV-1) ) &
     & *PTNDVD(JROF,JLEV)  

    PRDELP (JROF,JLEV) = PRDELP (JROF,JLEV) -0.5_JPRB/PSITLAF(JLEV) * &
     & PSPDT5(JROF,JLEV) *ZEPN  
    PSPDT0(JROF,JLEV) = PSPDT0(JROF,JLEV) -0.5_JPRB/PSITLAF(JLEV) * &
     & PRDELP5(JROF,JLEV) *ZEPN  
    ZEPN = 0.0_JPRB
    PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)-PSIRDEL(JLEV)/PRDELP5(JROF,JLEV)**2 &
     & *ZPOMER  
    ZPOMER = 0.0_JPRB
    PRDELP(JROF,JLEV) = PRDELP(JROF,JLEV) +0.5_JPRB*PSITLAF(JLEV) *ZED2
    ZED2 = 0.0_JPRB
    PSVDT0(JROF,JLEV) = PSVDT0(JROF,JLEV) +0.5_JPRB * &
     & PRDELP5(JROF,JLEV) *ZED1  
    PRDELP (JROF,JLEV) = PRDELP (JROF,JLEV) +0.5_JPRB * &
     & PSVDT5(JROF,JLEV) *ZED1  
    ZED1 = 0.0_JPRB
  ENDDO
ENDDO

!*       1.2 Prepare 3 Dimensional Divergence and iteration terms X, Y

DO JLEV=KFLEV,1,-1
  DO JROF=KPROF,KSTART,-1

    ZDELF5 = PLNPR5(JROF,JLEV)*PRTR5(JROF,JLEV)
    ZDELF95= PLNPR95(JROF,JLEV)*PTT95(JROF,JLEV)*PRRED5(JROF,JLEV)

!* D3 divergence term

    PDIVT0(JROF,JLEV) = PDIVT0(JROF,JLEV) + P3DIVG(JROF,JLEV)
    PSVDT0(JROF,JLEV) = PSVDT0(JROF,JLEV) + P3DIVG(JROF,JLEV)
    PD3Y0 (JROF,JLEV) = PD3Y0 (JROF,JLEV) + P3DIVG(JROF,JLEV)
    P3DIVG(JROF,JLEV) = 0.0_JPRB

!* term Y at the time levels 0 and 9

    PSVDT0(JROF,JLEV) = PSVDT0(JROF,JLEV) - PD3Y0(JROF,JLEV)
    ZLVG0 = ZLVG0 + PD3Y0(JROF,JLEV)
    PSVDT0(JROF,JLEV) = PSVDT0(JROF,JLEV) + PSIDPHI(JLEV)/ZDELF5**2 *ZDELF5 &
     & *PD3Y0(JROF,JLEV)  
    ZDELF0 = ZDELF0 - PSIDPHI(JLEV)/ZDELF5**2 *PSVDT5(JROF,JLEV) &
     & *PD3Y0(JROF,JLEV)  
    PD3Y0(JROF,JLEV) = 0.0_JPRB
    
    PSVDT9(JROF,JLEV) = PSVDT9(JROF,JLEV) - PD3Y9(JROF,JLEV)
    ZLVG9 = ZLVG9 + PD3Y9(JROF,JLEV)
    PSVDT9(JROF,JLEV) = PSVDT9(JROF,JLEV) + PSIDPHI(JLEV)/ZDELF95**2 *ZDELF95 &
     & *PD3Y9(JROF,JLEV)  
    ZDELF9 = ZDELF9 - PSIDPHI(JLEV)/ZDELF95**2 *PSVDT95(JROF,JLEV) &
     & *PD3Y9(JROF,JLEV)  
    PD3Y9(JROF,JLEV) = 0.0_JPRB

!* term X-type in the small d* equation

    ZLVGW = ZLVGW + PTNDVD(JROF,JLEV)

    PLHU0(JROF,JLEV) = PLHU0(JROF,JLEV) + PGRAWL5(JROF,JLEV)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PUT0 (JROF,JLEV) = PUT0 (JROF,JLEV) - PGRAWL5(JROF,JLEV)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PGRAWL (JROF,JLEV) = PGRAWL (JROF,JLEV) + &
     & ( PLHU5(JROF,JLEV)-PUT5 (JROF,JLEV)   )/PSIDPHI(JLEV) &
     & *ZLVGW  
    PLHV0(JROF,JLEV) = PLHV0(JROF,JLEV) + PGRAWM5(JROF,JLEV)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PVT0 (JROF,JLEV) = PVT0 (JROF,JLEV) - PGRAWM5(JROF,JLEV)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PGRAWM (JROF,JLEV) = PGRAWM (JROF,JLEV) + &
     & ( PLHV5(JROF,JLEV)-PVT5 (JROF,JLEV)   )/PSIDPHI(JLEV) &
     & *ZLVGW  
    PUT0 (JROF,JLEV) = PUT0 (JROF,JLEV) + PGRAWL5(JROF,JLEV-1)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PLHU0(JROF,JLEV-1)=PLHU0(JROF,JLEV-1)-PGRAWL5(JROF,JLEV-1)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PGRAWL (JROF,JLEV-1) = PGRAWL (JROF,JLEV-1) + &
     & ( PUT5 (JROF,JLEV)-PLHU5(JROF,JLEV-1) )/PSIDPHI(JLEV) &
     & *ZLVGW  
    PVT0 (JROF,JLEV) = PVT0 (JROF,JLEV) + PGRAWM5(JROF,JLEV-1)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PLHV0(JROF,JLEV-1)=PLHV0(JROF,JLEV-1)-PGRAWM5(JROF,JLEV-1)/PSIDPHI(JLEV) &
     & *ZLVGW  
    PGRAWM (JROF,JLEV-1) = PGRAWM (JROF,JLEV-1) + &
     & ( PVT5 (JROF,JLEV)-PLHV5(JROF,JLEV-1) )/PSIDPHI(JLEV) &
     & *ZLVGW  
    ZLVGW = 0.0_JPRB

!* term X at time levels 0 and 9:

    PGPHL (JROF,JLEV) = PGPHL (JROF,JLEV) + 1.0_JPRB/ZDELF5 * &
     & ( PLHU5(JROF,JLEV)-PUT5(JROF,JLEV)    ) *ZLVG0  
    PLHU0(JROF,JLEV) = PLHU0(JROF,JLEV) + 1.0_JPRB/ZDELF5 * &
     & PGPHL5(JROF,JLEV) *ZLVG0  
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) - 1.0_JPRB/ZDELF5 * &
     & PGPHL5(JROF,JLEV) *ZLVG0  
    PGPHM (JROF,JLEV) = PGPHM (JROF,JLEV) + 1.0_JPRB/ZDELF5 * &
     & ( PLHV5(JROF,JLEV)-PVT5(JROF,JLEV)    ) *ZLVG0  
    PLHV0(JROF,JLEV) = PLHV0(JROF,JLEV) + 1.0_JPRB/ZDELF5 * &
     & PGPHM5(JROF,JLEV) *ZLVG0  
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) - 1.0_JPRB/ZDELF5 * &
     & PGPHM5(JROF,JLEV) *ZLVG0  
    PGPHL (JROF,JLEV-1) = PGPHL (JROF,JLEV-1) + 1.0_JPRB/ZDELF5 * &
     & ( PUT5(JROF,JLEV) -PLHU5(JROF,JLEV-1) ) *ZLVG0  
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) + 1.0_JPRB/ZDELF5 * &
     & PGPHL5(JROF,JLEV-1) *ZLVG0  
    PLHU0(JROF,JLEV-1) = PLHU0(JROF,JLEV-1) - 1.0_JPRB/ZDELF5 * &
     & PGPHL5(JROF,JLEV-1) *ZLVG0  
    PGPHM (JROF,JLEV-1) = PGPHM (JROF,JLEV-1) + 1.0_JPRB/ZDELF5 * &
     & ( PVT5(JROF,JLEV) -PLHV5(JROF,JLEV-1) ) *ZLVG0  
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) + 1.0_JPRB/ZDELF5 * &
     & PGPHM5(JROF,JLEV-1) *ZLVG0  
    PLHV0(JROF,JLEV-1) = PLHV0(JROF,JLEV-1) - 1.0_JPRB/ZDELF5 * &
     & PGPHM5(JROF,JLEV-1) *ZLVG0  
    ZDELF0 = ZDELF0 - 1.0_JPRB/(ZDELF5)**2 * &
     & (  ( PLHU5(JROF,JLEV)-PUT5(JROF,JLEV)    ) * PGPHL5(JROF,JLEV)&
     & +( PLHV5(JROF,JLEV)-PVT5(JROF,JLEV)    ) * PGPHM5(JROF,JLEV)&
     & +( PUT5(JROF,JLEV) -PLHU5(JROF,JLEV-1) ) * PGPHL5(JROF,JLEV-1)&
     & +( PVT5(JROF,JLEV) -PLHV5(JROF,JLEV-1) ) * PGPHM5(JROF,JLEV-1)&
     & ) *ZLVG0  
    ZLVG0 = 0.0_JPRB
    
    PGPHL (JROF,JLEV) = PGPHL (JROF,JLEV) + 1.0_JPRB/ZDELF95 * &
     & ( PLHU95(JROF,JLEV)-PUT95(JROF,JLEV)    ) *ZLVG9  
    PLHU9 (JROF,JLEV) = PLHU9 (JROF,JLEV) + 1.0_JPRB/ZDELF95 * &
     & PGPHL5(JROF,JLEV) *ZLVG9  
    PUT9 (JROF,JLEV) = PUT9 (JROF,JLEV) - 1.0_JPRB/ZDELF95 * &
     & PGPHL5(JROF,JLEV) *ZLVG9  
    PGPHM (JROF,JLEV) = PGPHM (JROF,JLEV) + 1.0_JPRB/ZDELF95 * &
     & ( PLHV95(JROF,JLEV)-PVT95(JROF,JLEV)    ) *ZLVG9  
    PLHV9 (JROF,JLEV) = PLHV9 (JROF,JLEV) + 1.0_JPRB/ZDELF95 * &
     & PGPHM5(JROF,JLEV) *ZLVG9  
    PVT9 (JROF,JLEV) = PVT9 (JROF,JLEV) - 1.0_JPRB/ZDELF95 * &
     & PGPHM5(JROF,JLEV) *ZLVG9  
    PGPHL (JROF,JLEV-1) = PGPHL (JROF,JLEV-1) + 1.0_JPRB/ZDELF95 * &
     & ( PUT95(JROF,JLEV) -PLHU95(JROF,JLEV-1) ) *ZLVG9  
    PUT9 (JROF,JLEV) = PUT9 (JROF,JLEV) + 1.0_JPRB/ZDELF95 * &
     & PGPHL5(JROF,JLEV-1) *ZLVG9  
    PLHU9 (JROF,JLEV-1) = PLHU9 (JROF,JLEV-1) - 1.0_JPRB/ZDELF95 * &
     & PGPHL5(JROF,JLEV-1) *ZLVG9  
    PGPHM (JROF,JLEV-1) = PGPHM (JROF,JLEV-1) + 1.0_JPRB/ZDELF95 * &
     & ( PVT95(JROF,JLEV) -PLHV95(JROF,JLEV-1) ) *ZLVG9  
    PVT9 (JROF,JLEV) = PVT9 (JROF,JLEV) + 1.0_JPRB/ZDELF95 * &
     & PGPHM5(JROF,JLEV-1) *ZLVG9  
    PLHV9 (JROF,JLEV-1) = PLHV9 (JROF,JLEV-1) - 1.0_JPRB/ZDELF95 * &
     & PGPHM5(JROF,JLEV-1) *ZLVG9  
    ZDELF9 = ZDELF9 - 1.0_JPRB/(ZDELF95)**2 * &
     & (  ( PLHU95(JROF,JLEV)-PUT95(JROF,JLEV)    ) * PGPHL5(JROF,JLEV)&
     & +( PLHV95(JROF,JLEV)-PVT95(JROF,JLEV)    ) * PGPHM5(JROF,JLEV)&
     & +( PUT95(JROF,JLEV) -PLHU95(JROF,JLEV-1) ) * PGPHL5(JROF,JLEV-1)&
     & +( PVT95(JROF,JLEV) -PLHV95(JROF,JLEV-1) ) * PGPHM5(JROF,JLEV-1)&
     & ) * ZLVG9  
    ZLVG9 = 0.0_JPRB

!*

    PLNPR0 (JROF,JLEV) = PLNPR0 (JROF,JLEV) + PRTR5(JROF,JLEV)*ZDELF0
    PRTR0(JROF,JLEV) = PRTR0(JROF,JLEV) + PLNPR5(JROF,JLEV)*ZDELF0
    ZDELF0 = 0.0_JPRB
    PRRED0(JROF,JLEV)=PRRED0(JROF,JLEV)+PLNPR95(JROF,JLEV)*PTT95(JROF,JLEV) &
     & *ZDELF9  
    PTT9(JROF,JLEV)=PTT9(JROF,JLEV)+PLNPR95(JROF,JLEV)*PRRED5(JROF,JLEV) &
     & *ZDELF9  
    PLNPR9(JROF,JLEV)=PLNPR9(JROF,JLEV)+PTT95(JROF,JLEV)*PRRED5(JROF,JLEV) &
     & *ZDELF9  
    ZDELF9 = 0.0_JPRB
  
  ENDDO
ENDDO

!*       1.1 Differences of u,v (free-slip bbc.) and L (P round)

DO JROF=KPROF,KSTART,-1

  ZWB15=-1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))&
   & *PRES5F(JROF,2)/PRES5F(JROF,1)  
  ZWC15= 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))
  ZWSL5=-1.0_JPRB/(PRES5F(JROF,KFLEV)-PRES5F(JROF,KFLEV-1))
    
  ZACUGF = ZACUGF - 1.0_JPRB/ZDPHI(JROF,KFLEV) *PTNDVD(JROF,KFLEV)
  ZACVGF = ZACVGF - 1.0_JPRB/ZDPHI(JROF,KFLEV) *PTNDVD(JROF,KFLEV)
  ZJACOB = ZJACOB - 1.0_JPRB/ZDPHI(JROF,KFLEV) *PTNDVD(JROF,KFLEV)

  ZPTILD(JROF,KFLEV) = ZPTILD(JROF,KFLEV) - ZRG2/ZDPHI(JROF,KFLEV)* &
   & ZWSL5 *PTNDVD(JROF,KFLEV)  
  ZPTILD(JROF,KFLEV-1) = ZPTILD(JROF,KFLEV-1) + &
   & ZRG2/ZDPHI(JROF,KFLEV)* &
   & ZWSL5 *PTNDVD(JROF,KFLEV)  
  ZWSL = ZWSL - ZRG2/ZDPHI(JROF,KFLEV)* &
   & ( ZPTILD5(JROF,KFLEV)-ZPTILD5(JROF,KFLEV-1) ) &
   & *PTNDVD(JROF,KFLEV)  
  PTNDVD(JROF,KFLEV) = 0.0_JPRB
  ZPTILD(JROF,1) = ZPTILD(JROF,1) - ZRG2/ZDPHI(JROF,1)* &
   & ZWB15 *PTNDVD(JROF,1)  
  ZPTILD(JROF,2) = ZPTILD(JROF,2) - ZRG2/ZDPHI(JROF,1)* &
   & ZWC15 *PTNDVD(JROF,1)  
  ZWB1 = ZWB1 - ZRG2/ZDPHI(JROF,1)* &
   & ZPTILD5(JROF,1) *PTNDVD(JROF,1)  
  ZWC1 = ZWC1 - ZRG2/ZDPHI(JROF,1)* &
   & ZPTILD5(JROF,2) *PTNDVD(JROF,1)  
  PTNDVD(JROF,1) = 0.0_JPRB
    
  PRES0F(JROF,KFLEV) = PRES0F(JROF,KFLEV) + &
   & 1.0_JPRB/(PRES5F(JROF,KFLEV)-PRES5F(JROF,KFLEV-1))**2 *ZWSL  
  PRES0F(JROF,KFLEV-1) = PRES0F(JROF,KFLEV-1) - &
   & 1.0_JPRB/(PRES5F(JROF,KFLEV)-PRES5F(JROF,KFLEV-1))**2 *ZWSL  
  ZWSL = 0.0_JPRB
  PRES0F(JROF,2) = PRES0F(JROF,2) - &
   & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *ZWC1  
  PRES0F(JROF,1) = PRES0F(JROF,1) + &
   & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *ZWC1  
  ZWC1 = 0.0_JPRB
  PRES0F(JROF,2) = PRES0F(JROF,2) + &
   & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *&
   & PRES5F(JROF,2)/PRES5F(JROF,1) *ZWB1  
  PRES0F(JROF,1) = PRES0F(JROF,1) - &
   & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *&
   & PRES5F(JROF,2)/PRES5F(JROF,1) *ZWB1  
  PRES0F(JROF,2) = PRES0F(JROF,2) - &
   & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1)) /&
   & PRES5F(JROF,1) *ZWB1  
  PRES0F(JROF,1) = PRES0F(JROF,1) + &
   & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1)) *&
   & PRES5F(JROF,2)/PRES5F(JROF,1)**2 *ZWB1  
  ZWB1 = 0.0_JPRB
    
  PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) + &
   & POROGLL(JROF)*2.0_JPRB*PUT5(JROF,KFLEV) *ZJACOB  
  PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
   & POROGMM(JROF)*2.0_JPRB*PVT5(JROF,KFLEV) *ZJACOB  
  PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
   & POROGLM(JROF)*2.0_JPRB*PUT5(JROF,KFLEV) *ZJACOB  
  PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) + &
   & POROGLM(JROF)*2.0_JPRB*PVT5(JROF,KFLEV) *ZJACOB  
  ZJACOB = 0.0_JPRB

  IF(LDPLANE) THEN
    PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
     & POROGL(JROF)*PRCORI(JROF) *ZACUGF  
    PSGRTL(JROF,KFLEV) = PSGRTL(JROF,KFLEV) - &
     & POROGL(JROF) *ZACUGF  
    PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
     & 0.5_JPRB*POROGL(JROF)*2.0_JPRB*PVT5(JROF,KFLEV)*PRATATX(JROF) *ZACUGF  
    PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) + &
     & 0.5_JPRB*POROGL(JROF)*PVT5(JROF,KFLEV)*PRATATH(JROF) *ZACUGF  
    PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
     & 0.5_JPRB*POROGL(JROF)*PUT5(JROF,KFLEV)*PRATATH(JROF) *ZACUGF  
      
    PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) - &
     & POROGM(JROF)*PRCORI(JROF) *ZACVGF  
    PSGRTM(JROF,KFLEV) = PSGRTM(JROF,KFLEV) - &
     & POROGM(JROF) *ZACVGF  
    PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) + &
     & 0.5_JPRB*POROGM(JROF)*2.0_JPRB*PUT5(JROF,KFLEV)*PRATATH(JROF) *ZACVGF  
    PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
     & 0.5_JPRB*POROGM(JROF)*PUT5(JROF,KFLEV)*PRATATX(JROF) *ZACVGF  
    PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) + &
     & 0.5_JPRB*POROGM(JROF)*PVT5(JROF,KFLEV)*PRATATX(JROF) *ZACVGF  
  ELSE
    PVT0(JROF,KFLEV) = PVT0(JROF,KFLEV) + &
     & POROGL(JROF)*PRCORI(JROF) *ZACUGF  
    PSGRTL(JROF,KFLEV) = PSGRTL(JROF,KFLEV) - &
     & POROGL(JROF) *ZACUGF  
      
    PUT0(JROF,KFLEV) = PUT0(JROF,KFLEV) - &
     & POROGM(JROF)*PRCORI(JROF) *ZACVGF  
    PSGRTM(JROF,KFLEV) = PSGRTM(JROF,KFLEV) - &
     & POROGM(JROF) *ZACVGF  
  ENDIF
  ZACUGF = 0.0_JPRB
  ZACVGF = 0.0_JPRB
    
ENDDO

DO JROF=KPROF,KSTART,-1
  DO JLEV=KFLEV - 1, 2, -1

    ZAL5=1.0_JPRB/(PRES5F(JROF,JLEV)-PRES5F(JROF,JLEV-1))
    ZCL5=1.0_JPRB/(PRES5F(JROF,JLEV+1)-PRES5F(JROF,JLEV))

    ZPTILD(JROF,JLEV-1) = ZPTILD(JROF,JLEV-1) - ZRG2/ZDPHI(JROF,JLEV) * &
     & ZAL5 * PTNDVD(JROF,JLEV)  
    ZAL = ZAL - ZRG2/ZDPHI(JROF,JLEV) * &
     & ZPTILD5(JROF,JLEV-1) * PTNDVD(JROF,JLEV)  
    ZPTILD(JROF,JLEV) = ZPTILD(JROF,JLEV) + ZRG2/ZDPHI(JROF,JLEV) * &
     & (ZAL5+ZCL5) * PTNDVD(JROF,JLEV)  
    ZAL = ZAL + ZRG2/ZDPHI(JROF,JLEV) * &
     & ZPTILD5(JROF,JLEV) * PTNDVD(JROF,JLEV)  
    ZCL = ZCL + ZRG2/ZDPHI(JROF,JLEV) * &
     & ZPTILD5(JROF,JLEV) * PTNDVD(JROF,JLEV)  
    ZPTILD(JROF,JLEV+1) = ZPTILD(JROF,JLEV+1) - ZRG2/ZDPHI(JROF,JLEV) * &
     & ZCL5 * PTNDVD(JROF,JLEV)  
    ZCL = ZCL - ZRG2/ZDPHI(JROF,JLEV) * &
     & ZPTILD5(JROF,JLEV+1) * PTNDVD(JROF,JLEV)  
    PTNDVD(JROF,JLEV) = 0.0_JPRB

    PRES0F(JROF,JLEV+1) = PRES0F(JROF,JLEV+1) - &
     & 1.0_JPRB/(PRES5F(JROF,JLEV+1)-PRES5F(JROF,JLEV))**2 * ZCL  
    PRES0F(JROF,JLEV) = PRES0F(JROF,JLEV) + &
     & 1.0_JPRB/(PRES5F(JROF,JLEV+1)-PRES5F(JROF,JLEV))**2 * ZCL  
    ZCL = 0.0_JPRB

    PRES0F(JROF,JLEV) = PRES0F(JROF,JLEV) - &
     & 1.0_JPRB/(PRES5F(JROF,JLEV)-PRES5F(JROF,JLEV-1))**2 * ZAL  
    PRES0F(JROF,JLEV-1) = PRES0F(JROF,JLEV-1) + &
     & 1.0_JPRB/(PRES5F(JROF,JLEV)-PRES5F(JROF,JLEV-1))**2 * ZAL  
    ZAL = 0.0_JPRB
    
  ENDDO
ENDDO

DO JLEV = KFLEV , 1 , -1
  DO JROF = KPROF , KSTART , -1
    PSPDT0(JROF,JLEV) = PSPDT0(JROF,JLEV) + PSITLAF(JLEV) * ZPTILD(JROF,JLEV)
    ZPTILD(JROF,JLEV) = 0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPDVDAD',1,ZHOOK_HANDLE)
END SUBROUTINE GNHPDVDAD
