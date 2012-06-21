SUBROUTINE GNHPDVDTL(KPROMA,KPROMNH,KSTART,KPROF,KFLEV,&
 & LDSLAG,LDTWOTL,LDPLANE,LDVSLWBC,&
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
!**** *GNHPDVDTL* 
!        Computes tendencies of d and P-hat for non-hydrostatic dynamics.
!        Tangent linear version of gnhpdvd

!     Purpose.
!     --------
!        Computes tendencies of d (rescaled "pseudo" vertical divergence)
!        and P-hat (rescaled pressure departure) for non-hydrostatic dynamics.
!        Also computes intermediate quantities for variable Y
!        (non linear part of the 3D divergence)
!        used in the semi-implicit (SI) scheme.
!        Part of these intermediate arrays are also stored under cpgtl for
!        the case of NSITER=1 (extra simulation loop in nhs)

!**   Interface.
!     ----------
!        *CALL* *GNHPDVDTL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KPROMNH  - horizontal dimension of non-hydrostatic work tables
!                     (KPROMNH= KPROMA if LNHDYN=.TRUE.)
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - nomber of layers.
!          LDSLAG   - .T./.F.: Semi-Lagrangian/Eulerian scheme.
!          LDTWOTL  - .T./.F.: 2TL/3TL semi-Lagrangian scheme.
!          LDPLANE  - .T./.F.: Plane/Spherical geometry.
!          LDVSLWBC - .T./.F.: Refined/Conventional calculation of surface
!                     velocity in the rescaled "pseudo" vertical divergence
!                     equation (lower boundary condition).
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

!        OUTPUT:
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

!     Modifications.
!     --------------
!        Original : 99-11-17
!        Modified : JAN 2001 by Radmila B. and adapted to TL code by C. Fischer:
!                   correction of bug and introducing
!                   Dirichlet condition for pressure at the top.
!        C. Fischer:01-04-19 somehow adapted to Petra's corrections for cy24t1
#endif
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYNA , ONLY : NVDVAR   ,NPDVAR

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL                          :: LDSLAG ! Argument NOT used
LOGICAL                          :: LDTWOTL ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDVSLWBC 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU0(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV0(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU9(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV9(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0F(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDPD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDVD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P3DIVG(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y9(KPROMA,KFLEV) 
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
!     OUTPUT:
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZRG2, ZAL5, ZAL, ZCL5, ZCL, ZACUGF, ZACVGF&
 & ,ZJACOB, ZDELTU5, ZDELTU, ZDELTV5, ZDELTV, ZDIFFU&
 & ,ZDIFFV, ZWSL5, ZWSL, ZDELF5, ZDELF0, ZDELF95&
 & ,ZDELF9, ZLVG0, ZLVG9, ZLVGW, ZED15, ZED1, ZED25&
 & ,ZED2, ZPOMER5, ZPOMER, ZEPN5, ZEPN, ZPOMTP5, ZPOMTP, ZEPNTP5, ZEPNTP&
 & ,ZED35, ZED3, ZED45, ZED4, ZPOMBT5, ZPOMBT, ZEPNBT5, ZEPNBT, ZCPCV5, ZCPCV&
 & ,ZWB15, ZWB1, ZWC15, ZWC1  

REAL(KIND=JPRB) :: ZPTILD(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPTILD5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDPHI (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPDVDTL',0,ZHOOK_HANDLE)
IF (NPDVAR /= 0 .OR. NVDVAR /= 0) THEN
  CALL ABOR1('GNHPDVDTL: NDPVAR AND NVDVAR MUST EQUAL ZERO')
ENDIF

ZRG2=PRG*PRG

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!   calculation of p-pi for diff. variables for pressure departure
    ZPTILD5(JROF,JLEV) = PSPDT5(JROF,JLEV) * PSITLAF(JLEV)
    ZPTILD(JROF,JLEV) = PSPDT0(JROF,JLEV) * PSITLAF(JLEV)

!   calculation of part of d (pseudo vert. divergence)
    ZDPHI(JROF,JLEV)=PSIDPHI(JLEV)

  ENDDO
ENDDO

!*       1.1 Differences of u,v (free-slip bbc.) and L (P round)

DO JROF=KSTART,KPROF
  DO JLEV=2, KFLEV - 1

    ZAL5=1.0_JPRB/(PRES5F(JROF,JLEV)-PRES5F(JROF,JLEV-1))
    ZCL5=1.0_JPRB/(PRES5F(JROF,JLEV+1)-PRES5F(JROF,JLEV))

    ZAL =-(PRES0F(JROF,JLEV)-PRES0F(JROF,JLEV-1))/ &
     & (PRES5F(JROF,JLEV)-PRES5F(JROF,JLEV-1))**2  
    ZCL =-(PRES0F(JROF,JLEV+1)-PRES0F(JROF,JLEV))/ &
     & (PRES5F(JROF,JLEV+1)-PRES5F(JROF,JLEV))**2  

    PTNDVD(JROF,JLEV)=-ZRG2*(&
     & ZAL5 * ZPTILD(JROF,JLEV-1) + ZAL * ZPTILD5(JROF,JLEV-1) &
     & - (ZAL5+ZCL5) * ZPTILD(JROF,JLEV) - (ZAL+ZCL) * ZPTILD5(JROF,JLEV) &
     & + ZCL5 * ZPTILD(JROF,JLEV+1) + ZCL * ZPTILD5(JROF,JLEV+1) &
     & )/ZDPHI(JROF,JLEV)  

  ENDDO
ENDDO

IF (LDVSLWBC) THEN

  DO JROF=KSTART,KPROF
    IF(LDPLANE) THEN
      ZACUGF=( PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
       & + 0.5_JPRB * ( 2.0_JPRB*PVT5(JROF,KFLEV)*PVT0(JROF,KFLEV)*&
       & PRATATX(JROF)&
       & + PVT5(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATATH(JROF)&
       & + PVT0(JROF,KFLEV)*PUT5(JROF,KFLEV)*PRATATH(JROF) )&
       & ) * POROGL(JROF)  
      ZACVGF=( -PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
       & + 0.5_JPRB * ( 2.0_JPRB*PUT5(JROF,KFLEV)*PUT0(JROF,KFLEV)*&
       & PRATATH(JROF)&
       & + PUT5(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATATX(JROF)&
       & + PUT0(JROF,KFLEV)*PVT5(JROF,KFLEV)*PRATATX(JROF) )&
       & ) * POROGM(JROF)  
    ELSE
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))&
       & * POROGL(JROF)  
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))&
       & * POROGM(JROF)  
    ENDIF
    ZJACOB = 2.0_JPRB*POROGLL(JROF)*PUT5(JROF,KFLEV)*PUT0(JROF,KFLEV)&
     & + 2.0_JPRB*POROGMM(JROF)*PVT5(JROF,KFLEV)*PVT0(JROF,KFLEV)&
     & + 2.0_JPRB*POROGLM(JROF)*PUT5(JROF,KFLEV)*PVT0(JROF,KFLEV)&
     & + 2.0_JPRB*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT5(JROF,KFLEV)  
    ZDELTU5= (PALPH5(JROF,KFLEV)*PRTR5(JROF,KFLEV)&
     & /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     & * (2.0_JPRB*POROGL(JROF)*PUT5L(JROF,KFLEV)&
     & +POROGL(JROF)*(PDIVT5(JROF,KFLEV)-PUT5L(JROF,KFLEV))&
     & +POROGM(JROF)*(PVT5L(JROF,KFLEV)-PVORT5(JROF,KFLEV))&
     & +PUT5(JROF,KFLEV)*POROGLL(JROF)&
     & +PVT5(JROF,KFLEV)*POROGLM(JROF))  
    ZDELTU = 1.0_JPRB/(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2) * (&
     & (PALPH5(JROF,KFLEV)*PRTR0(JROF,KFLEV) +&
     & PALPH0 (JROF,KFLEV)*PRTR5(JROF,KFLEV)) *&
     & (2.0_JPRB*POROGL(JROF)*PUT5L(JROF,KFLEV)&
     & +POROGL(JROF)*(PDIVT5(JROF,KFLEV)-PUT5L(JROF,KFLEV))&
     & +POROGM(JROF)*(PVT5L(JROF,KFLEV)-PVORT5(JROF,KFLEV))&
     & +PUT5(JROF,KFLEV)*POROGLL(JROF)&
     & +PVT5(JROF,KFLEV)*POROGLM(JROF)) +&
     & PALPH5(JROF,KFLEV)*PRTR5(JROF,KFLEV) *&
     & (2.0_JPRB*POROGL(JROF)*PUT0L(JROF,KFLEV)&
     & +POROGL(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
     & +POROGM(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))&
     & +PUT0(JROF,KFLEV)*POROGLL(JROF)&
     & +PVT0(JROF,KFLEV)*POROGLM(JROF))   )  
    ZDELTV5= (PALPH5(JROF,KFLEV)*PRTR5(JROF,KFLEV)&
     & /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     & * ( POROGM(JROF)*PUT5L(JROF,KFLEV)+&
     & 2.0_JPRB*POROGM(JROF)*(PDIVT5(JROF,KFLEV)-PUT5L(JROF,KFLEV))&
     & +POROGL(JROF)*PVT5L(JROF,KFLEV)&
     & +PUT5(JROF,KFLEV)*POROGLM(JROF)&
     & +PVT5(JROF,KFLEV)*POROGMM(JROF))  
    ZDELTV = 1.0_JPRB/(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2) * (&
     & (PALPH5(JROF,KFLEV)*PRTR0(JROF,KFLEV) +&
     & PALPH0 (JROF,KFLEV)*PRTR5(JROF,KFLEV)) *&
     & (POROGM(JROF)*PUT5L(JROF,KFLEV) +2.0_JPRB*&
     & POROGM(JROF)*(PDIVT5(JROF,KFLEV)-PUT5L(JROF,KFLEV))&
     & +POROGL(JROF)*PVT5L(JROF,KFLEV)&
     & +PUT5(JROF,KFLEV)*POROGLM(JROF)&
     & +PVT5(JROF,KFLEV)*POROGMM(JROF)) +&
     & PALPH5(JROF,KFLEV)*PRTR5(JROF,KFLEV) *&
     & (POROGM(JROF)*PUT0L(JROF,KFLEV) + 2.0_JPRB*&
     & POROGM(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
     & +POROGL(JROF)*PVT0L(JROF,KFLEV)&
     & +PUT0(JROF,KFLEV)*POROGLM(JROF)&
     & +PVT0(JROF,KFLEV)*POROGMM(JROF))   )  
    ZDIFFU = ZDELTU &
     & * (POROGL(JROF)*PUT5L(JROF,KFLEV)&
     & +POROGM(JROF)*PVT5L(JROF,KFLEV)&
     & +PUT5(JROF,KFLEV)*POROGLL(JROF)&
     & +PVT5(JROF,KFLEV)*POROGLM(JROF))&
     & + ZDELTU5 &
     & * (POROGL(JROF)*PUT0L(JROF,KFLEV)&
     & +POROGM(JROF)*PVT0L(JROF,KFLEV)&
     & +PUT0(JROF,KFLEV)*POROGLL(JROF)&
     & +PVT0(JROF,KFLEV)*POROGLM(JROF))  
    ZDIFFV = ZDELTV &
     & * (POROGL(JROF)*(PVT5L(JROF,KFLEV)-PVORT5(JROF,KFLEV))&
     & +POROGM(JROF)*(PDIVT5(JROF,KFLEV)-PUT5L(JROF,KFLEV))&
     & +PUT5(JROF,KFLEV)*POROGLM(JROF)&
     & +PVT5(JROF,KFLEV)*POROGMM(JROF))&
     & + ZDELTV5 &
     & * (POROGL(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))&
     & +POROGM(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
     & +PUT0(JROF,KFLEV)*POROGLM(JROF)&
     & +PVT0(JROF,KFLEV)*POROGMM(JROF))  
! condition von Neumann
! and then multiply to get condition Dirichlet
    ZWB15=-1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))&
     & *PRES5F(JROF,2)/PRES5F(JROF,1)  
    ZWB1 = 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *&
     & ( PRES0F(JROF,2)-PRES0F(JROF,1) )*PRES5F(JROF,2)/PRES5F(JROF,1) -&
     & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1)) *&
     & PRES0F(JROF,2)/PRES5F(JROF,1) +&
     & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1)) *&
     & PRES5F(JROF,2)*PRES0F(JROF,1)/PRES5F(JROF,1)**2  
    ZWC15= 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))
    ZWC1 =-1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *&
     & ( PRES0F(JROF,2)-PRES0F(JROF,1) )  
    ZWSL5=-1.0_JPRB/(PRES5F(JROF,KFLEV)-PRES5F(JROF,KFLEV-1))
    ZWSL =1.0_JPRB/(PRES5F(JROF,KFLEV)-&
     & PRES5F(JROF,KFLEV-1))**2 *&
     & ( PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1) )  
    PTNDVD(JROF,1)  =  - ZRG2/ZDPHI(JROF,1)* (&
     & ZWB15*ZPTILD(JROF,1)+ZWB1 *ZPTILD5(JROF,1)+&
     & ZWC15*ZPTILD(JROF,2)+ZWC1 *ZPTILD5(JROF,2)  )  
    PTNDVD(JROF,KFLEV)= -ZRG2/ZDPHI(JROF,KFLEV)*(&
     & ZWSL5*&
     & ( ZPTILD(JROF,KFLEV)-ZPTILD(JROF,KFLEV-1) ) + &
     & ZWSL*&
     & ( ZPTILD5(JROF,KFLEV)-ZPTILD5(JROF,KFLEV-1) ) )  
    PTNDVD(JROF,KFLEV)  = PTNDVD(JROF,KFLEV) - &
     & (ZACUGF+ZACVGF+ZJACOB-ZDIFFU-ZDIFFV)/ZDPHI(JROF,KFLEV)  
  ENDDO

ELSE

  DO JROF=KSTART,KPROF

    IF(LDPLANE) THEN
      ZACUGF= ( PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
       & + 0.5_JPRB*(2.0_JPRB*PVT5(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATATX(JROF)&
       & + PVT0(JROF,KFLEV)*PUT5(JROF,KFLEV)*PRATATH(JROF)&
       & + PVT5(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATATH(JROF) ) )&
       & * POROGL(JROF)  
      ZACVGF= (-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
       & + 0.5_JPRB*(2.0_JPRB*PUT5(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATATH(JROF)&
       & + PUT0(JROF,KFLEV)*PVT5(JROF,KFLEV)*PRATATX(JROF)&
       & + PUT5(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATATX(JROF) ) )&
       & * POROGM(JROF)  
    ELSE
      ZACUGF= (PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))* &
       & POROGL(JROF)  
      ZACVGF= (-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))*&
       & POROGM(JROF)  
    ENDIF

    ZJACOB = POROGLL(JROF)*2.0_JPRB*PUT5(JROF,KFLEV)*PUT0(JROF,KFLEV)&
     & +POROGMM(JROF)*2.0_JPRB*PVT5(JROF,KFLEV)*PVT0(JROF,KFLEV)&
     & +POROGLM(JROF)*2.0_JPRB*PUT5(JROF,KFLEV)*PVT0(JROF,KFLEV)&
     & +POROGLM(JROF)*2.0_JPRB*PUT0(JROF,KFLEV)*PVT5(JROF,KFLEV)  

! condition von Neumann
! and then multiply to get condition Dirichlet
    ZWB15=-1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))&
     & *PRES5F(JROF,2)/PRES5F(JROF,1)  
    ZWB1 = 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *&
     & ( PRES0F(JROF,2)-PRES0F(JROF,1) )*PRES5F(JROF,2)/PRES5F(JROF,1) -&
     & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1)) *&
     & PRES0F(JROF,2)/PRES5F(JROF,1) +&
     & 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1)) *&
     & PRES5F(JROF,2)*PRES0F(JROF,1)/PRES5F(JROF,1)**2  
    ZWC15= 1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))
    ZWC1 =-1.0_JPRB/(PRES5F(JROF,2)-PRES5F(JROF,1))**2 *&
     & ( PRES0F(JROF,2)-PRES0F(JROF,1) )  
    ZWSL5=-1.0_JPRB/(PRES5F(JROF,KFLEV)-PRES5F(JROF,KFLEV-1))
    ZWSL =1.0_JPRB/&
     & (PRES5F(JROF,KFLEV)-PRES5F(JROF,KFLEV-1))**2 *&
     & (PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))  

    PTNDVD(JROF,1)  =  - ZRG2/ZDPHI(JROF,1)* (&
     & ZWB15*ZPTILD(JROF,1)+ZWB1 *ZPTILD5(JROF,1)+&
     & ZWC15*ZPTILD(JROF,2)+ZWC1 *ZPTILD5(JROF,2)  )  

    PTNDVD(JROF,KFLEV)= -ZRG2/ZDPHI(JROF,KFLEV)*(&
     & ZWSL5*&
     & ( ZPTILD(JROF,KFLEV)-ZPTILD(JROF,KFLEV-1) ) + &
     & ZWSL*&
     & ( ZPTILD5(JROF,KFLEV)-ZPTILD5(JROF,KFLEV-1) ) )  

    PTNDVD(JROF,KFLEV)  = PTNDVD(JROF,KFLEV) - &
     & (ZACUGF+ZACVGF+ZJACOB)/ZDPHI(JROF,KFLEV)  

  ENDDO

ENDIF

!*       1.2 Prepare 3 Dimensional Divergence and iteration terms X, Y

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZDELF5 = PLNPR5(JROF,JLEV)*PRTR5(JROF,JLEV)
    ZDELF0 = PLNPR0 (JROF,JLEV)*PRTR5(JROF,JLEV) +&
     & PLNPR5(JROF,JLEV)*PRTR0(JROF,JLEV)  
    ZDELF95= PLNPR95(JROF,JLEV)*PTT95(JROF,JLEV)*PRRED5(JROF,JLEV)
    ZDELF9 = PLNPR95(JROF,JLEV)*PTT95(JROF,JLEV)*PRRED0(JROF,JLEV)&
     & + PLNPR95(JROF,JLEV)*PTT9 (JROF,JLEV)*PRRED5(JROF,JLEV)&
     & + PLNPR9 (JROF,JLEV)*PTT95(JROF,JLEV)*PRRED5(JROF,JLEV)  

!* term X at time levels 0 and 9:

    ZLVG0 = 1.0_JPRB/(ZDELF5)**2 * (&
     & (  ( PLHU5(JROF,JLEV)-PUT5(JROF,JLEV)    ) * PGPHL (JROF,JLEV)&
     & +( PLHU0(JROF,JLEV)-PUT0(JROF,JLEV)    ) * PGPHL5(JROF,JLEV)&
     & +( PLHV5(JROF,JLEV)-PVT5(JROF,JLEV)    ) * PGPHM (JROF,JLEV)&
     & +( PLHV0(JROF,JLEV)-PVT0(JROF,JLEV)    ) * PGPHM5(JROF,JLEV)&
     & +( PUT5(JROF,JLEV) -PLHU5(JROF,JLEV-1) ) * PGPHL (JROF,JLEV-1)&
     & +( PUT0(JROF,JLEV) -PLHU0(JROF,JLEV-1) ) * PGPHL5(JROF,JLEV-1)&
     & +( PVT5(JROF,JLEV) -PLHV5(JROF,JLEV-1) ) * PGPHM (JROF,JLEV-1)&
     & +( PVT0(JROF,JLEV) -PLHV0(JROF,JLEV-1) ) * PGPHM5(JROF,JLEV-1)&
     & ) * ZDELF5 -&
     & (  ( PLHU5(JROF,JLEV)-PUT5(JROF,JLEV)    ) * PGPHL5(JROF,JLEV)&
     & +( PLHV5(JROF,JLEV)-PVT5(JROF,JLEV)    ) * PGPHM5(JROF,JLEV)&
     & +( PUT5(JROF,JLEV) -PLHU5(JROF,JLEV-1) ) * PGPHL5(JROF,JLEV-1)&
     & +( PVT5(JROF,JLEV) -PLHV5(JROF,JLEV-1) ) * PGPHM5(JROF,JLEV-1)&
     & ) * ZDELF0                 )  

    ZLVG9 = 1.0_JPRB/(ZDELF95)**2 * (&
     & (  ( PLHU95(JROF,JLEV)-PUT95(JROF,JLEV)    ) * PGPHL (JROF,JLEV)&
     & +( PLHU9 (JROF,JLEV)-PUT9 (JROF,JLEV)    ) * PGPHL5(JROF,JLEV)&
     & +( PLHV95(JROF,JLEV)-PVT95(JROF,JLEV)    ) * PGPHM (JROF,JLEV)&
     & +( PLHV9 (JROF,JLEV)-PVT9 (JROF,JLEV)    ) * PGPHM5(JROF,JLEV)&
     & +( PUT95(JROF,JLEV) -PLHU95(JROF,JLEV-1) ) * PGPHL (JROF,JLEV-1)&
     & +( PUT9 (JROF,JLEV) -PLHU9 (JROF,JLEV-1) ) * PGPHL5(JROF,JLEV-1)&
     & +( PVT95(JROF,JLEV) -PLHV95(JROF,JLEV-1) ) * PGPHM (JROF,JLEV-1)&
     & +( PVT9 (JROF,JLEV) -PLHV9 (JROF,JLEV-1) ) * PGPHM5(JROF,JLEV-1)&
     & ) * ZDELF95 -&
     & (  ( PLHU95(JROF,JLEV)-PUT95(JROF,JLEV)    ) * PGPHL5(JROF,JLEV)&
     & +( PLHV95(JROF,JLEV)-PVT95(JROF,JLEV)    ) * PGPHM5(JROF,JLEV)&
     & +( PUT95(JROF,JLEV) -PLHU95(JROF,JLEV-1) ) * PGPHL5(JROF,JLEV-1)&
     & +( PVT95(JROF,JLEV) -PLHV95(JROF,JLEV-1) ) * PGPHM5(JROF,JLEV-1)&
     & ) * ZDELF9                 )  

!* term X-type in the small d* equation

    ZLVGW = (&
     & ( PLHU0(JROF,JLEV)-PUT0 (JROF,JLEV)   )*PGRAWL5(JROF,JLEV)&
     & +( PLHU5(JROF,JLEV)-PUT5 (JROF,JLEV)   )*PGRAWL (JROF,JLEV)&
     & +( PLHV0(JROF,JLEV)-PVT0 (JROF,JLEV)   )*PGRAWM5(JROF,JLEV)&
     & +( PLHV5(JROF,JLEV)-PVT5 (JROF,JLEV)   )*PGRAWM (JROF,JLEV)&
     & +( PUT0 (JROF,JLEV)-PLHU0(JROF,JLEV-1) )*PGRAWL5(JROF,JLEV-1)&
     & +( PUT5 (JROF,JLEV)-PLHU5(JROF,JLEV-1) )*PGRAWL (JROF,JLEV-1)&
     & +( PVT0 (JROF,JLEV)-PLHV0(JROF,JLEV-1) )*PGRAWM5(JROF,JLEV-1)&
     & +( PVT5 (JROF,JLEV)-PLHV5(JROF,JLEV-1) )*PGRAWM (JROF,JLEV-1)&
     & )/PSIDPHI(JLEV)  

    PTNDVD(JROF,JLEV)  = PTNDVD(JROF,JLEV)+ZLVGW

!* term Y at the time levels 0 and 9

    PD3Y0(JROF,JLEV) = -PSVDT0(JROF,JLEV) + ZLVG0 &
     & + PSIDPHI(JLEV)/ZDELF5**2 * (&
     & PSVDT0(JROF,JLEV)*ZDELF5 - PSVDT5(JROF,JLEV)*ZDELF0 )  

    PD3Y9(JROF,JLEV) = -PSVDT9(JROF,JLEV) + ZLVG9 &
     & + PSIDPHI(JLEV)/ZDELF95**2 * (&
     & PSVDT9(JROF,JLEV)*ZDELF95 - PSVDT95(JROF,JLEV)*ZDELF9 )  

!* D3 divergence term

    P3DIVG(JROF,JLEV) = PDIVT0(JROF,JLEV) + PSVDT0(JROF,JLEV)&
     & + PD3Y0 (JROF,JLEV)  

  ENDDO
ENDDO

!*       1.3 Finish Corrective Terms of Small d* and Prond* Evolution

DO JLEV=2,KFLEV-1
  DO JROF=KSTART,KPROF
    ZED15=0.5_JPRB*PSVDT5(JROF,JLEV)*PRDELP5(JROF,JLEV)
    ZED1=0.5_JPRB*( PSVDT0(JROF,JLEV)*PRDELP5(JROF,JLEV) +&
     & PSVDT5(JROF,JLEV)*PRDELP (JROF,JLEV) )  
    ZED25=0.5_JPRB*PSITLAF(JLEV)*PRDELP5(JROF,JLEV)
    ZED2=0.5_JPRB*PSITLAF(JLEV)*PRDELP(JROF,JLEV)
    ZPOMER5= PSIRDEL(JLEV)/PRDELP5(JROF,JLEV)
    ZPOMER = -PSIRDEL(JLEV)/PRDELP5(JROF,JLEV)**2 *PRDELP(JROF,JLEV)
    ZEPN5=-0.5_JPRB*PSPDT5(JROF,JLEV)*PRDELP5(JROF,JLEV)/PSITLAF(JLEV)
    ZEPN=-0.5_JPRB/PSITLAF(JLEV) * (&
     & PSPDT5(JROF,JLEV)*PRDELP (JROF,JLEV) +&
     & PSPDT0(JROF,JLEV)*PRDELP5(JROF,JLEV)   )  

    PTNDVD(JROF,JLEV)  = PTNDVD(JROF,JLEV)   +&
     & ( PEVEL(JROF,JLEV  )* (PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB) -&
     & PEVEL(JROF,JLEV-1)* (PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB)&
     & )*ZED15 +&
     & ( PEVEL5(JROF,JLEV  )* (PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB) -&
     & PEVEL5(JROF,JLEV-1)* (PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB)  )&
     & *ZED1 +&
     & ( PEVEL(JROF,JLEV)*PSVDT5(JROF,JLEV+1)*&
     & ( 1.0_JPRB-PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER5 )&
     & /PSITLAF(JLEV+1) +&
     & PEVEL5(JROF,JLEV)*PSVDT0(JROF,JLEV+1)*&
     & ( 1.0_JPRB-PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER5 )&
     & /PSITLAF(JLEV+1) +&
     & PEVEL5(JROF,JLEV)*PSVDT5(JROF,JLEV+1)*&
     & ( -PSIDELP(JLEV+1)*PRDELP(JROF,JLEV+1)*ZPOMER5 )&
     & /PSITLAF(JLEV+1) +&
     & PEVEL5(JROF,JLEV)*PSVDT5(JROF,JLEV+1)*&
     & ( -PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER )&
     & /PSITLAF(JLEV+1) -&
     & PEVEL(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)*&
     & (1.0_JPRB-PSIDELP(JLEV-1)*PRDELP5(JROF,JLEV-1)*ZPOMER5)&
     & /PSITLAF(JLEV-1) -&
     & PEVEL5(JROF,JLEV-1)*PSVDT0(JROF,JLEV-1)*&
     & (1.0_JPRB-PSIDELP(JLEV-1)*PRDELP5(JROF,JLEV-1)*ZPOMER5)&
     & /PSITLAF(JLEV-1) -&
     & PEVEL5(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)*&
     & (-PSIDELP(JLEV-1)*PRDELP5(JROF,JLEV-1)*ZPOMER)&
     & /PSITLAF(JLEV-1) -&
     & PEVEL5(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)*&
     & (-PSIDELP(JLEV-1)*PRDELP(JROF,JLEV-1)*ZPOMER5)&
     & /PSITLAF(JLEV-1)&
     & )*ZED25 +&
     & ( PEVEL5(JROF,JLEV)*PSVDT5(JROF,JLEV+1)&
     & *(1.0_JPRB-PSIDELP(JLEV+1)*PRDELP5(JROF,JLEV+1)*ZPOMER5)&
     & /PSITLAF(JLEV+1)           -&
     & PEVEL5(JROF,JLEV-1)*PSVDT5(JROF,JLEV-1)*(1.0_JPRB-PSIDELP(JLEV-1)*&
     & PRDELP5(JROF,JLEV-1)*ZPOMER5)/PSITLAF(JLEV-1) ) *ZED2  

    PTNDPD(JROF,JLEV)  = (&
     & PEVEL(JROF,JLEV  )*( PSITLAF(JLEV+1)-PSITLAF(JLEV  ) ) +&
     & PEVEL(JROF,JLEV-1)*( PSITLAF(JLEV  )-PSITLAF(JLEV-1) )&
     & )*ZEPN5 +&
     & (&
     & PEVEL5(JROF,JLEV  )*( PSITLAF(JLEV+1)-PSITLAF(JLEV  ) ) +&
     & PEVEL5(JROF,JLEV-1)*( PSITLAF(JLEV  )-PSITLAF(JLEV-1) )&
     & )*ZEPN  

  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZED15=0.5_JPRB*PSVDT5(JROF,1)*PRDELP5(JROF,1)
  ZED1 =0.5_JPRB*(&
   & PSVDT5(JROF,1)*PRDELP (JROF,1)&
   & + PSVDT0(JROF,1)*PRDELP5(JROF,1) )  
  ZED25=0.5_JPRB*PSITLAF(1)*PRDELP5(JROF,1)
  ZED2=0.5_JPRB*PSITLAF(1)*PRDELP(JROF,1)
  ZPOMTP5= PSIRDEL(1)/PRDELP5(JROF,1)
  ZPOMTP = -PSIRDEL(1)/PRDELP5(JROF,1)**2 * PRDELP(JROF,1)
  ZEPNTP5=-0.5_JPRB*PSPDT5(JROF,1)*PRDELP5(JROF,1)/PSITLAF(1)
  ZEPNTP=-0.5_JPRB/PSITLAF(1)*(&
   & PSPDT5(JROF,1)*PRDELP(JROF,1)+PSPDT0(JROF,1)*PRDELP5(JROF,1) )  

  ZED35=0.5_JPRB*PSVDT5(JROF,KFLEV)*PRDELP5(JROF,KFLEV)
  ZED3=0.5_JPRB*(&
   & PSVDT0(JROF,KFLEV)*PRDELP5(JROF,KFLEV) +&
   & PSVDT5(JROF,KFLEV)*PRDELP (JROF,KFLEV)  )  
  ZED45=0.5_JPRB*PSITLAF(KFLEV)*PRDELP5(JROF,KFLEV)
  ZED4=0.5_JPRB*PSITLAF(KFLEV)*PRDELP(JROF,KFLEV)
  ZPOMBT5= PSIRDEL(KFLEV)/PRDELP5(JROF,KFLEV)
  ZPOMBT = -PSIRDEL(KFLEV)/PRDELP5(JROF,KFLEV)**2 *PRDELP(JROF,KFLEV)
  ZEPNBT5=-0.5_JPRB*PSPDT5(JROF,KFLEV)*PRDELP5(JROF,KFLEV)/PSITLAF(KFLEV)
  ZEPNBT =-0.5_JPRB/PSITLAF(KFLEV)* (&
   & PSPDT0(JROF,KFLEV)*PRDELP5(JROF,KFLEV) +&
   & PSPDT5(JROF,KFLEV)*PRDELP (JROF,KFLEV) )  
  PTNDVD(JROF,1)  = PTNDVD(JROF,1)   +&
   & PEVEL5(JROF,1) * ZED1  * ( PSITLAF(2)/PSITLAF(1)-3._JPRB ) +&
   & PEVEL (JROF,1) * ZED15 * ( PSITLAF(2)/PSITLAF(1)-3._JPRB ) +&
   & (PEVEL5(JROF,1) * PSVDT5(JROF,2) * ZED2  +&
   & PEVEL5(JROF,1) * PSVDT0(JROF,2) * ZED25 +&
   & PEVEL (JROF,1) * PSVDT5(JROF,2) * ZED25 &
   & )*( 1.0_JPRB-PSIDELP(2) * PRDELP5(JROF,2) * ZPOMTP5 )/PSITLAF(2) +&
   & PEVEL5(JROF,1) * PSVDT5(JROF,2) * ZED25 *&
   & (-PSIDELP(2) * PRDELP5(JROF,2) * ZPOMTP &
   & -PSIDELP(2) * PRDELP (JROF,2) * ZPOMTP5)/PSITLAF(2)  

  PTNDVD(JROF,KFLEV)  = PTNDVD(JROF,KFLEV)   -&
   & ( PEVEL5(JROF,KFLEV-1)*ZED3 + PEVEL(JROF,KFLEV-1)*ZED35 )*&
   & ( PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB ) -&
   & ( PEVEL5(JROF,KFLEV-1)*PSVDT5(JROF,KFLEV-1)*ZED4  +&
   & PEVEL5(JROF,KFLEV-1)*PSVDT0(JROF,KFLEV-1)*ZED45 +&
   & PEVEL (JROF,KFLEV-1)*PSVDT5(JROF,KFLEV-1)*ZED45 &
   & )*( 1.0_JPRB-PSIDELP(KFLEV-1)*PRDELP5(JROF,KFLEV-1)*ZPOMBT5 )&
   & /PSITLAF(KFLEV-1) -&
   & PEVEL5(JROF,KFLEV-1)*PSVDT5(JROF,KFLEV-1)*ZED45*(&
   & -PSIDELP(KFLEV-1)*PRDELP5(JROF,KFLEV-1)*ZPOMBT &
   & -PSIDELP(KFLEV-1)*PRDELP (JROF,KFLEV-1)*ZPOMBT5 &
   & )/PSITLAF(KFLEV-1)  

  PTNDPD(JROF,1)  = &
   & PEVEL5(JROF,1)*( PSITLAF(2)-PSITLAF(1) ) * ZEPNTP +&
   & PEVEL (JROF,1)*( PSITLAF(2)-PSITLAF(1) ) * ZEPNTP5  

  PTNDPD(JROF,KFLEV)  = &
   & PEVEL5(JROF,KFLEV-1)*(PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*ZEPNBT+&
   & PEVEL (JROF,KFLEV-1)*(PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*ZEPNBT5  

ENDDO

!*       1.4 Add compressibility term to P*

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZCPCV5= 1.0_JPRB/(1.0_JPRB-PKAP5(JROF,JLEV))
    ZCPCV = PKAP(JROF,JLEV) / (1.0_JPRB-PKAP5(JROF,JLEV))**2
    PTNDPD(JROF,JLEV) = PTNDPD(JROF,JLEV) - (&
     & ZCPCV5*PSPDT5(JROF,JLEV)*P3DIVG (JROF,JLEV) +&
     & ZCPCV5*PSPDT0(JROF,JLEV)*P3DIVG5(JROF,JLEV) +&
     & ZCPCV *PSPDT5(JROF,JLEV)*P3DIVG5(JROF,JLEV) +&
     & PRES0F(JROF,JLEV)*&
     & ( ZCPCV5*P3DIVG5(JROF,JLEV)+PVVEL5(JROF,JLEV) )&
     & /PSITLAF(JLEV) +&
     & PRES5F(JROF,JLEV)*&
     & ( ZCPCV*P3DIVG5(JROF,JLEV)+ ZCPCV5*P3DIVG(JROF,JLEV)&
     & +PVVEL(JROF,JLEV)  )/PSITLAF(JLEV) )  
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('GNHPDVDTL',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
END SUBROUTINE GNHPDVDTL
