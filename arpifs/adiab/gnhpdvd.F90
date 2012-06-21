SUBROUTINE GNHPDVD(KPROMA,KPROMNH,KSTART,KPROF,KFLEV &
                  &,LDSLAG,LDTWOTL,LDPLANE,LDVSLWBC &
                  &,PRG,PSIDPHI,PSITLAF,PSIDELP,PSIRDEL &
                  &,PRCORI,PRATAX,PRATAH &
                  &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
                  &,PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9 &
                  &,PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9 &
                  &,PRES0F,PRES9F &
                  &,PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSPDT9,PSVDT9 &
                  &,PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM &
                  &,PVORT0,PUT0L,PVT0L &
                  &,PALPH0 &
                  &,PTNDPD,PTNDVD,P3DIVG,PD3Y0,PD3Y9)

#ifdef DOC
!**** *GNHPDVD* 
!        Computes tendencies of d and P-hat for non-hydrostatic dynamics.

!     Purpose.
!     --------
!        Computes tendencies of d (rescaled "pseudo" vertical divergence)
!        and P-hat (rescaled pressure departure) for non-hydrostatic dynamics.
!        Also computes intermediate quantities for variable Y
!        (non linear part of the 3D divergence)
!        used in the semi-implicit (SI) scheme.

!**   Interface.
!     ----------
!        *CALL* *GNHPDVD(..)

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
!          PRATAX   - curvature term Cx = dm/dx (used when plane).
!          PRATAH   - curvature term Cy = dm/dy (used when plane).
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
!          PRES9F   - pressure on a layer at t-dt.
!          PRTR0    - RT/(1 + P) at t (R=air constant).
!          PRRED0   - R/(1 + P) at t.
!          PSPDT0   - rescaled pressure departure "P-hat" at t.
!          PSVDT0   - rescaled "pseudo" vertical divergence "d" at t.
!          PTT9     - temperature at t-dt.
!          PSPDT9   - pressure departure at t-dt.
!          PSVDT9   - pseudo vertical divergence at t-dt.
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

!        OUTPUT:
!          PTNDPD   - explicit adiabatic contribution in RHS of "P-hat" eqn.
!          PTNDVD   - explicit adiabatic contribution in RHS of "d" eqn.
!          P3DIVG   - true 3D divergence, used in the
!                     explicit adiabatic contribution in RHS of "T" eqn.
!          PD3Y0    - intermediate quantity at t for computation of Y.
!          PD3Y9    - intermediate quantity at t-dt for computation of Y.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!           None
!           Currently called by LACDYN.
!           To be later called by CPG for both EUL and SL schemes after
!            call to GPHLUV.

!     Reference.
!     ----------
!             Arpege documentation 

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after code introduced
!          by M. JANOUSEK and R. BUBNOVA in GNHDYN and LACDYN.

!     Modifications.
!     --------------
!        Original : APRIL 1996.
!        Modified : JUNE  1998 by Danijel Cemas (Lower boundary 
!                   condition for pseudo vertical divergence)
!        Modified : JULY 1998 by K. YESSAD and C. FISCHER: some cleaning.
!         - removal of PVIDT0 which is identical to PDIVT0, and useless PDT.
!         - order of the dummy arguments put in a more logical way.
!         - LVSLWBC changed into dummy argument LDVSLWBC.
!         - complete declaration of dummy arguments.
!         - correction of false comments.
!        Modified : NOV 1999 by K. YESSAD: some cleaning.
!         - bug correction under "ldvslwbc"
!         - remove useless dummy arguments "pul9" and "pvl9".
!        Modified : JAN 2001 by Radmila B.: correction of bug and introducing
!                   Dirichlet condition for pressure at the top.
!        Modified : MAR 2001 by P.Smolikova: variables for pressure departure 
!                   and pseudo vert. divergence
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
#endif


#include "tsmbkind.h"

USE YOMDYN  , ONLY : SITR, NPDVAR, NVDVAR
USE YOMCT0  , ONLY : LPC_OLD

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMNH
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
LOGICAL,INTENT(IN) ::  LDSLAG
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDVSLWBC
REAL_B,INTENT(IN) ::  PRG
REAL_B,INTENT(IN) ::  PSIDPHI(KFLEV)
REAL_B,INTENT(IN) ::  PSITLAF(KFLEV)
REAL_B,INTENT(IN) ::  PSIDELP(KFLEV)
REAL_B,INTENT(IN) ::  PSIRDEL(KFLEV)
REAL_B,INTENT(IN) ::  PRCORI (KPROMA)
REAL_B,INTENT(IN) ::  PRATAX (KPROMA)
REAL_B,INTENT(IN) ::  PRATAH (KPROMA)
REAL_B,INTENT(IN) ::  POROGL (KPROMA)
REAL_B,INTENT(IN) ::  POROGM (KPROMA)
REAL_B,INTENT(IN) ::  POROGLL(KPROMNH)
REAL_B,INTENT(IN) ::  POROGMM(KPROMNH)
REAL_B,INTENT(IN) ::  POROGLM(KPROMNH)
REAL_B,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLHU0(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PLHV0(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLHU9(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PLHV9(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PDIVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PVVEL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRDELP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLNPR0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLNPR9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRES0F(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRES9F(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRTR0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRRED0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPDT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVDT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPDT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVDT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PKAP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRTL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRTM(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGPHL(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PGPHM(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PGRAWL(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PGRAWM(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PVORT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PUT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PALPH0(KPROMA,KFLEV)
!     OUTPUT:
REAL_B,INTENT(OUT) ::  PTNDPD(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTNDVD(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  P3DIVG(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PD3Y0 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PD3Y9 (KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTWOTL

!     LOCAL REAL SCALARS
REAL_B :: Z1, Z2, ZACUGF, ZACVGF, ZAL, ZCL,&
          &ZCPCV, ZDELF0, ZDELF9, ZDELTU, ZDELTV, ZDIFFU, &
          &ZDIFFV, ZEPN, ZEPNBT, ZEPNTP, ZG2RRT, ZJACOB, &
          &ZLVG0, ZLVG9, ZLVGW, ZPOMBT, ZPOMER, ZPOMTP, &
          &ZRG2, ZWSL, ZWB1, ZWC1, ZRCV

!     LOCAL REAL VECTORS
REAL_B :: ZPTILD(KPROMA,KFLEV)
REAL_B :: ZDPHI (KPROMA,KFLEV)
REAL_B :: ZPPI9 (KPROMA) 


!     ------------------------------------------------------------------

LLTWOTL=LDSLAG.AND.LDTWOTL
ZRG2=PRG*PRG

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!   calculation of p-pi for diff. variables for pressure departure
    IF (NPDVAR==0) THEN
      ZPTILD(JROF,JLEV) = PSPDT0(JROF,JLEV) * PSITLAF(JLEV)
    ELSEIF (NPDVAR==1) THEN
      ZPTILD(JROF,JLEV) = PSPDT0(JROF,JLEV) * PRES0F(JROF,JLEV)
    ELSEIF (NPDVAR==2) THEN
      ZPTILD(JROF,JLEV) = ( EXP( PSPDT0(JROF,JLEV) ) - _ONE_) &
       &* PRES0F(JROF,JLEV)
    ENDIF

!   calculation of part of d (pseudo vert. divergence)
    IF (NVDVAR==0) THEN
      ZDPHI(JROF,JLEV)=PSIDPHI(JLEV)
    ELSEIF (NVDVAR==1) THEN
      ZDPHI(JROF,JLEV)=(PRTR0(JROF,JLEV)/&
       &(PRRED0(JROF,JLEV)*SITR))*PSIDPHI(JLEV)
    ELSEIF (NVDVAR==2) THEN
      ZDPHI(JROF,JLEV)=PLNPR0(JROF,JLEV)*&
       &PRTR0(JROF,JLEV)*(ZPTILD(JROF,JLEV)/PRES0F(JROF,JLEV) + _ONE_)
    ELSEIF (NVDVAR==3) THEN
      ZDPHI(JROF,JLEV)=PLNPR0(JROF,JLEV)*PRTR0(JROF,JLEV)
    ENDIF

  ENDDO
ENDDO

DO JLEV=2, KFLEV - 1
  DO JROF=KSTART,KPROF
    ZAL=_ONE_/(PRES0F(JROF,JLEV)-PRES0F(JROF,JLEV-1))
    ZCL=_ONE_/(PRES0F(JROF,JLEV+1)-PRES0F(JROF,JLEV))

    PTNDVD(JROF,JLEV)=-ZRG2*(&
     &  ZAL * ZPTILD(JROF,JLEV-1) &
     &- (ZAL+ZCL) * ZPTILD(JROF,JLEV) &
     &+ ZCL * ZPTILD(JROF,JLEV+1) )/ZDPHI(JROF,JLEV)
  ENDDO
ENDDO

IF (LDVSLWBC) THEN

  DO JROF=KSTART,KPROF

    IF(LDPLANE) THEN
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
       &+ _HALF_*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)&
       &+ PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))&
       &* POROGL(JROF)
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
       &+ _HALF_*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)&
       &+ PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))&
       &* POROGM(JROF)
    ELSE
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))* POROGL(JROF)
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))&
       &* POROGM(JROF)
    ENDIF

    ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2 &
     &+ POROGMM(JROF)*PVT0(JROF,KFLEV)**2 &
     &+ _TWO_*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)

    ZDELTU = (PALPH0(JROF,KFLEV)*PRTR0(JROF,KFLEV)&
     &/(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     &* (_TWO_*POROGL(JROF)*PUT0L(JROF,KFLEV)&
     &+POROGL(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
     &+POROGM(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))&
     &+PUT0(JROF,KFLEV)*POROGLL(JROF)&
     &+PVT0(JROF,KFLEV)*POROGLM(JROF))

    ZDELTV = (PALPH0(JROF,KFLEV)*PRTR0(JROF,KFLEV)&
     &/(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     &* ( POROGM(JROF)*PUT0L(JROF,KFLEV)+&
     &_TWO_*POROGM(JROF)*(PDIVT0(JROF,KFLEV)&
     &-PUT0L(JROF,KFLEV))&
     &+POROGL(JROF)*PVT0L(JROF,KFLEV)&
     &+PUT0(JROF,KFLEV)*POROGLM(JROF)&
     &+PVT0(JROF,KFLEV)*POROGMM(JROF))

    ZDIFFU = ZDELTU &
     &* (POROGL(JROF)*PUT0L(JROF,KFLEV)&
     &+POROGM(JROF)*PVT0L(JROF,KFLEV)&
     &+PUT0(JROF,KFLEV)*POROGLL(JROF)&
     &+PVT0(JROF,KFLEV)*POROGLM(JROF))

    ZDIFFV = ZDELTV &
     &* (POROGL(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))&
     &+POROGM(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
     &+PUT0(JROF,KFLEV)*POROGLM(JROF)&
     &+PVT0(JROF,KFLEV)*POROGMM(JROF))

! condition von Neumann
    ZWB1 =-_ONE_/(PRES0F(JROF,2)-PRES0F(JROF,1))
! modify to get condition Dirichlet
    ZWB1 = ZWB1*PRES0F(JROF,2)/PRES0F(JROF,1)
    ZWC1 = _ONE_/(PRES0F(JROF,2)-PRES0F(JROF,1))
!
    ZWSL=-_ONE_/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))

    PTNDVD(JROF,1)  = - ZRG2 * (&
     &ZWB1*ZPTILD(JROF,1)+ZWC1*ZPTILD(JROF,2)) / ZDPHI(JROF,1)
    PTNDVD(JROF,KFLEV)= ( - ZRG2 * &
     &ZWSL*( ZPTILD(JROF,KFLEV)-ZPTILD(JROF,KFLEV-1) )&
     &-ZACUGF -ZACVGF -ZJACOB +ZDIFFU +ZDIFFV &
     &) / ZDPHI(JROF,KFLEV)

  ENDDO

ELSE

  DO JROF=KSTART,KPROF

    IF(LDPLANE) THEN
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
       &+ _HALF_*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)&
       &+ PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))&
       &* POROGL(JROF)
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
       &+ _HALF_*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)&
       &+ PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))&
       &* POROGM(JROF)
    ELSE
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))* POROGL(JROF)
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))&
       &* POROGM(JROF)
    ENDIF

    ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2 &
     &+ POROGMM(JROF)*PVT0(JROF,KFLEV)**2 &
     &+ _TWO_*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)

! condition von Neumann
    ZWB1 =-_ONE_/(PRES0F(JROF,2)-PRES0F(JROF,1))
! modify to get condition Dirichlet
    ZWB1 = ZWB1*PRES0F(JROF,2)/PRES0F(JROF,1)
    ZWC1 = _ONE_/(PRES0F(JROF,2)-PRES0F(JROF,1))
!
    ZWSL=-_ONE_/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))

    PTNDVD(JROF,1)  = - ZRG2 * (&
     &ZWB1*ZPTILD(JROF,1)+ZWC1*ZPTILD(JROF,2) ) / ZDPHI(JROF,1)
    PTNDVD(JROF,KFLEV)= ( - ZRG2 * &
     &ZWSL * ( ZPTILD(JROF,KFLEV)-ZPTILD(JROF,KFLEV-1) ) &
     &-ZACUGF -ZACVGF -ZJACOB ) / ZDPHI(JROF,KFLEV)

  ENDDO

ENDIF

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZDELF0 = PLNPR0(JROF,JLEV)*PRTR0(JROF,JLEV)

    ZLVG0 = ((PLHU0(JROF,JLEV)-PUT0(JROF,JLEV))*PGPHL(JROF,JLEV)&
     &+(PLHV0(JROF,JLEV)-PVT0(JROF,JLEV))*PGPHM(JROF,JLEV)&
     &+(PUT0(JROF,JLEV)-PLHU0(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
     &+(PVT0(JROF,JLEV)-PLHV0(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
     &/ZDELF0

    ZLVGW = ((PLHU0(JROF,JLEV)-PUT0(JROF,JLEV))*PGRAWL(JROF,JLEV)&
     &+(PLHV0(JROF,JLEV)-PVT0(JROF,JLEV))*PGRAWM(JROF,JLEV)&
     &+(PUT0(JROF,JLEV)-PLHU0(JROF,JLEV-1))*PGRAWL(JROF,JLEV-1)&
     &+(PVT0(JROF,JLEV)-PLHV0(JROF,JLEV-1))*PGRAWM(JROF,JLEV-1)&
     &) / ZDPHI(JROF,JLEV)

    PTNDVD(JROF,JLEV)  = PTNDVD(JROF,JLEV)+ZLVGW

    IF ((NVDVAR==0).OR.(NVDVAR==1)) THEN
      PD3Y0(JROF,JLEV)=PSVDT0(JROF,JLEV) * &
       &(ZDPHI(JROF,JLEV)/ZDELF0 - _ONE_)+ZLVG0
    ELSEIF (NVDVAR==2) THEN
      PD3Y0(JROF,JLEV)=PSVDT0(JROF,JLEV) * &
       &ZPTILD(JROF,JLEV)/PRES0F(JROF,JLEV) + ZLVG0
    ELSEIF (NVDVAR==3) THEN
      PD3Y0(JROF,JLEV)=ZLVG0
    ENDIF

    P3DIVG(JROF,JLEV)=PDIVT0(JROF,JLEV)+PSVDT0(JROF,JLEV)+ PD3Y0(JROF,JLEV)

  ENDDO
ENDDO

IF (.NOT.LLTWOTL.AND.LPC_OLD) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!     calculation of p/pi for diff. variables for pressure departure
      IF (NPDVAR==0) THEN
        ZPPI9(JROF) = PSPDT9(JROF,JLEV)*PSITLAF(JLEV) &
         &/PRES9F(JROF,JLEV) + _ONE_
      ELSEIF (NPDVAR==1) THEN
        ZPPI9(JROF) = PSPDT9(JROF,JLEV) + _ONE_
      ELSEIF (NPDVAR==2) THEN
        ZPPI9(JROF) = EXP( PSPDT9(JROF,JLEV) )
      ENDIF

      ZDELF9 =PLNPR9(JROF,JLEV)*PTT9(JROF,JLEV)*PRRED0(JROF,JLEV)
      ZLVG9 =&
       &((PLHU9(JROF,JLEV)-PUT9(JROF,JLEV))*PGPHL(JROF,JLEV)&
       &+(PLHV9(JROF,JLEV)-PVT9(JROF,JLEV))*PGPHM(JROF,JLEV)&
       &+(PUT9(JROF,JLEV)-PLHU9(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
       &+(PVT9(JROF,JLEV)-PLHV9(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
       &/ZDELF9

      IF (NVDVAR==0) THEN
        PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
         &(PSIDPHI(JLEV)/ZDELF9 - _ONE_)+ZLVG9
      ELSEIF (NVDVAR==1) THEN
        PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
         &(PTT9(JROF,JLEV)*PSIDPHI(JLEV)/(SITR*ZDELF9) - _ONE_)+ZLVG9
      ELSEIF (NVDVAR==2) THEN
        PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
         &(ZPPI9(JROF)-_ONE_) + ZLVG9
      ELSEIF (NVDVAR==3) THEN
        PD3Y9(JROF,JLEV)=ZLVG9
      ENDIF

    ENDDO
  ENDDO

ENDIF

DO JLEV=2,KFLEV-1
  DO JROF=KSTART,KPROF

  ZRCV = PKAP(JROF,JLEV)/(_ONE_-PKAP(JROF,JLEV))

    IF (NVDVAR==0) THEN
      Z1=_HALF_*PSVDT0(JROF,JLEV)*PRDELP(JROF,JLEV)
      Z2=_HALF_*PSITLAF(JLEV)*PRDELP(JROF,JLEV)
      ZPOMER = PSIRDEL(JLEV)/PRDELP(JROF,JLEV)

      PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV)&
       &+( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB)&
       &-PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB) )*Z1 &
       &+( PEVEL(JROF,JLEV)*PSVDT0(JROF,JLEV+1)*(_ONE_-PSIDELP(JLEV+1)&
       &*PRDELP(JROF,JLEV+1)*ZPOMER)/PSITLAF(JLEV+1)&
       &-PEVEL(JROF,JLEV-1)*PSVDT0(JROF,JLEV-1)*(_ONE_-PSIDELP(JLEV-1)&
       &*PRDELP(JROF,JLEV-1)*ZPOMER)/PSITLAF(JLEV-1) )*Z2

    ELSEIF (NVDVAR==1) THEN
      Z1=_HALF_*PSVDT0(JROF,JLEV)*PRDELP(JROF,JLEV)
      Z2=_HALF_*PSITLAF(JLEV)*PRDELP(JROF,JLEV)
      ZPOMER = PSIRDEL(JLEV)/PRDELP(JROF,JLEV)

      PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV)&
       &+( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB)&
       &-PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB) )*Z1 &
       &+( PEVEL(JROF,JLEV)*PSVDT0(JROF,JLEV+1)*(_ONE_-PSIDELP(JLEV+1)&
       &*PRDELP(JROF,JLEV+1)*ZPOMER)/PSITLAF(JLEV+1)&
       &-PEVEL(JROF,JLEV-1)*PSVDT0(JROF,JLEV-1)*(_ONE_-PSIDELP(JLEV-1)&
       &*PRDELP(JROF,JLEV-1)*ZPOMER)/PSITLAF(JLEV-1) )*Z2 &
       &+ZRCV*PSVDT0(JROF,JLEV)*P3DIVG(JROF,JLEV)


    ELSEIF (NVDVAR==2) THEN
      PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV) + PSVDT0(JROF,JLEV) * (&
       &PDIVT0(JROF,JLEV) + ZRCV*P3DIVG(JROF,JLEV) + PVVEL(JROF,JLEV))

    ELSEIF (NVDVAR==3) THEN
      PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV) + PSVDT0(JROF,JLEV) *(&
       &PDIVT0(JROF,JLEV) - P3DIVG(JROF,JLEV) )

    ENDIF

    IF (NPDVAR==0) THEN
      ZEPN=-_HALF_*PSPDT0(JROF,JLEV)*PRDELP(JROF,JLEV)/PSITLAF(JLEV)
      PTNDPD(JROF,JLEV)=&
       &( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)-PSITLAF(JLEV))&
       &+PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV)-PSITLAF(JLEV-1)) )*ZEPN
    ENDIF

  ENDDO
ENDDO

DO JROF=KSTART,KPROF

  ZRCV = PKAP(JROF,1)/(_ONE_-PKAP(JROF,1))

  IF (NVDVAR==0) THEN
    Z1=_HALF_*PSVDT0(JROF,1)*PRDELP(JROF,1)
    Z2=_HALF_*PSITLAF(1)*PRDELP(JROF,1)
    ZPOMTP = PSIRDEL(1)/PRDELP(JROF,1)

    PTNDVD(JROF,1) = PTNDVD(JROF,1)&
     &+PEVEL(JROF,1)*(PSITLAF(2)/PSITLAF(1)-3._JPRB)*Z1 &
     &+PEVEL(JROF,1)*PSVDT0(JROF,2)*((_ONE_-PSIDELP(2)&
     &*PRDELP(JROF,2)*ZPOMTP)/PSITLAF(2))*Z2

  ELSEIF (NVDVAR==1) THEN
    Z1=_HALF_*PSVDT0(JROF,1)*PRDELP(JROF,1)
    Z2=_HALF_*PSITLAF(1)*PRDELP(JROF,1)
    ZPOMTP = PSIRDEL(1)/PRDELP(JROF,1)

    PTNDVD(JROF,1) = PTNDVD(JROF,1)&
     &+PEVEL(JROF,1)*(PSITLAF(2)/PSITLAF(1)-3._JPRB)*Z1 &
     &+PEVEL(JROF,1)*PSVDT0(JROF,2)*((_ONE_-PSIDELP(2)&
     &*PRDELP(JROF,2)*ZPOMTP)/PSITLAF(2))*Z2 &
     &+ZRCV*PSVDT0(JROF,1)*P3DIVG(JROF,1)

  ELSEIF (NVDVAR==2) THEN
    PTNDVD(JROF,1) = PTNDVD(JROF,1) + PSVDT0(JROF,1) * (&
     &PDIVT0(JROF,1) + ZRCV*P3DIVG(JROF,1) + PVVEL(JROF,1))

  ELSEIF (NVDVAR==3) THEN
    PTNDVD(JROF,1) = PTNDVD(JROF,1) + PSVDT0(JROF,1) *(&
     &PDIVT0(JROF,1) - P3DIVG(JROF,1) )
  ENDIF
  
  IF (NPDVAR==0) THEN
    ZEPNTP=-_HALF_*PSPDT0(JROF,1)*PRDELP(JROF,1)/PSITLAF(1)
    PTNDPD(JROF,1)= PEVEL(JROF,1)*(PSITLAF(2)-PSITLAF(1)) * ZEPNTP
  ENDIF


  ZRCV = PKAP(JROF,KFLEV)/(_ONE_-PKAP(JROF,KFLEV))

  IF (NVDVAR==0) THEN
    Z1=_HALF_*PSVDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)
    Z2=_HALF_*PSITLAF(KFLEV)*PRDELP(JROF,KFLEV)
    ZPOMBT = PSIRDEL(KFLEV)/PRDELP(JROF,KFLEV)

    PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV)&
     &-PEVEL(JROF,KFLEV-1)*(PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB)*Z1 &
     &-PEVEL(JROF,KFLEV-1)*PSVDT0(JROF,KFLEV-1)*&
     &((_ONE_-PSIDELP(KFLEV-1)*&
     &PRDELP(JROF,KFLEV-1)*ZPOMBT)/PSITLAF(KFLEV-1))*Z2

  ELSEIF (NVDVAR==1) THEN
    Z1=_HALF_*PSVDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)
    Z2=_HALF_*PSITLAF(KFLEV)*PRDELP(JROF,KFLEV)
    ZPOMBT = PSIRDEL(KFLEV)/PRDELP(JROF,KFLEV)

    PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV)&
     &-PEVEL(JROF,KFLEV-1)*(PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB)*Z1 &
     &-PEVEL(JROF,KFLEV-1)*PSVDT0(JROF,KFLEV-1)*&
     &((_ONE_-PSIDELP(KFLEV-1)*&
     &PRDELP(JROF,KFLEV-1)*ZPOMBT)/PSITLAF(KFLEV-1))*Z2 &
     &+ZRCV*PSVDT0(JROF,KFLEV)*P3DIVG(JROF,KFLEV)

  ELSEIF (NVDVAR==2) THEN
    PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV) + PSVDT0(JROF,KFLEV) * (&
     &PDIVT0(JROF,KFLEV) + ZRCV*P3DIVG(JROF,KFLEV) + PVVEL(JROF,KFLEV))

  ELSEIF (NVDVAR==3) THEN
    PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV) + PSVDT0(JROF,KFLEV) *(&
     &PDIVT0(JROF,KFLEV) - P3DIVG(JROF,KFLEV) )
  ENDIF

  IF (NPDVAR==0) THEN
    ZEPNBT =-_HALF_*PSPDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)/PSITLAF(KFLEV)
    PTNDPD(JROF,KFLEV) = PEVEL(JROF,KFLEV-1)&
     &*(PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*ZEPNBT
  ENDIF

ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZCPCV = _ONE_/(_ONE_-PKAP(JROF,JLEV))

    IF (NPDVAR==0) THEN
      PTNDPD(JROF,JLEV) = PTNDPD(JROF,JLEV)&
       &- ZCPCV*PSPDT0(JROF,JLEV)*P3DIVG(JROF,JLEV)&
       &- PRES0F(JROF,JLEV)&
       &*(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV))&
       &/PSITLAF(JLEV)
    ELSEIF (NPDVAR==1) THEN
      PTNDPD(JROF,JLEV) = -(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV) )&
       &* (ZPTILD(JROF,JLEV)/PRES0F(JROF,JLEV) + _ONE_)
    ELSEIF (NPDVAR==2) THEN
      PTNDPD(JROF,JLEV) = -(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV))
    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GNHPDVD
