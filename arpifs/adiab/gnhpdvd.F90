SUBROUTINE GNHPDVD( &
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMNH,KSTART,KPROF,KFLEV,&
 & LDSLAG,LDTWOTL,LDPLANE,LDVSLWBC,LDGWADV,&
 & PRG,PSIDPHI,PSITLAF,PSIDELP,PSIRDEL,&
 & PRCORI,PRATAX,PRATAH,&
 & POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
 & PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9,&
 & PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,&
 & PRES0F,PRES9F,PRTR0,PRRED0,&
 & PSPDT0,PSVDT0,PSVDAUXT0,PTT9,PSPDT9,PSVDT9,&
 & PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
 & PVORT0,PUT0L,PVT0L,&
 & PALPH0,&
 ! --- OUTPUT ------------------------------------------------
 & PTNDPD,PTNDVD,PTNDGW,P3DIVG,PD3Y0,PD3Y9,&
 & PDBBC,PDPHI,PGWS,&
 ! --- INPUT-TEST --------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *GNHPDVD* 
!        Computes tendencies of d-hat (or gw) and P-hat for non-hydrostatic
!        dynamics.

!     Purpose.
!     --------
!        Computes tendencies of d-hat (rescaled "pseudo" vertical divergence),
!        or of gw (vertical wind scaled by gravitational constant)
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
!          LDGWADV  - .T./.F. : advect gw/d_hat.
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
!          PSVDAUXT0- auxiliary variable for vert.divergence at t (NVDVAR=4).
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
!          PTNDGW   - explicit adiabatic contribution in RHS of "gw" eqn.
!          P3DIVG   - true 3D divergence, used in the
!                     explicit adiabatic contribution in RHS of "T" eqn.
!          PD3Y0    - intermediate quantity at t for computation of Y.
!          PD3Y9    - intermediate quantity at t-dt for computation of Y.
!          PDBBC    - intermediate quantity (dgw_s/dt) for diagnostic BBC.
!          PDPHI    - intermediate quantity (p/mRT) for diagnostic BBC.
!          PGWS     - intermediate quantity (gw_s) for diagnostic BBC.

!        INPUT-TEST:
!          CDLOCK   - contains the name of the current subroutine;
!                     is used to check the number of dummy arguments.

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
!        Modified 02-09-30 P. Smolikova : variable d4 in NH
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        Modified 03-2003 by J. Vivoda : bugfix for option LGWADV=T.
!        Modified 08-2003 by P. Smolikova: option LRDBBC.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST  , ONLY : RD
USE YOMDYN  , ONLY : SITR
USE YOMDYNA , ONLY : LRDBBC,  NVDVAR   ,NPDVAR
USE YOMCT0  , ONLY : LPC_OLD  

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDSLAG 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDVSLWBC 
LOGICAL           ,INTENT(IN)    :: LDGWADV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIDPHI(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSITLAF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIDELP(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIRDEL(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATAX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATAH(KPROMA) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES9F(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMA,KFLEV) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNDPD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNDVD(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDGW(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P3DIVG(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PD3Y9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBC(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWS(KPROMA) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

LOGICAL :: LLTWOTL

REAL(KIND=JPRB) :: Z1, Z2, ZACUGF, ZACVGF, ZAL, ZCL,&
 & ZCPCV, ZDELF0, ZDELF9, ZDELTU, ZDELTV, ZDIFFU, &
 & ZDIFFV, ZEPN, ZEPNBT, ZEPNTP, ZJACOB, &
 & ZLVG0, ZLVG9, ZLVGW, ZPOMBT, ZPOMER, ZPOMTP, &
 & ZRG2, ZWSL, ZWB1, ZWC1, ZRCV, ZR0  

REAL(KIND=JPRB) :: ZPTILD(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDPHI (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPPI9 (KPROMA) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GNHPDVD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GNHPDVD') CALL ABOR1('GNHPDVD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

! * Some checks.
IF ( LDGWADV ) THEN
  IF ( .NOT. LDSLAG ) THEN
    CALL ABOR1('GNHPDVD: w-form works only for SL scheme.')
  ENDIF  
  IF ( LDVSLWBC ) THEN
    CALL ABOR1('GNHPDVD: LVSLWBC option not written for LGWADV')
  ENDIF
  IF ( NVDVAR /= 0 ) THEN
    CALL ABOR1('GNHPDVD: must have NVDVAR=0 for LGWADV.')
  ENDIF
ENDIF

!     ------------------------------------------------------------------
    
LLTWOTL=LDSLAG.AND.LDTWOTL
ZRG2=PRG*PRG

DO JLEV=1,KFLEV

  ! * calculation of p-pi for diff. variables for pressure departure
  IF (NPDVAR==0) THEN
    ZPTILD(KSTART:KPROF,JLEV) = PSPDT0(KSTART:KPROF,JLEV) * PSITLAF(JLEV)
  ELSEIF (NPDVAR==1) THEN
    ZPTILD(KSTART:KPROF,JLEV)=PSPDT0(KSTART:KPROF,JLEV)*PRES0F(KSTART:KPROF,JLEV)
  ELSEIF (NPDVAR==2) THEN
    DO JROF=KSTART,KPROF 
      ZPTILD(JROF,JLEV) = ( EXP( PSPDT0(JROF,JLEV) ) - 1.0_JPRB) &
       & * PRES0F(JROF,JLEV)  
    ENDDO
  ENDIF

  ! * calculation of part of d (pseudo vert. divergence)
  IF (NVDVAR==0) THEN
    ZDPHI(KSTART:KPROF,JLEV)=PSIDPHI(JLEV)
  ELSEIF (NVDVAR==1) THEN
    ZDPHI(KSTART:KPROF,JLEV)=(PRTR0(KSTART:KPROF,JLEV)/&
     & (PRRED0(KSTART:KPROF,JLEV)*SITR))*PSIDPHI(JLEV)  
  ELSEIF (NVDVAR==2) THEN
    ZDPHI(KSTART:KPROF,JLEV)=PLNPR0(KSTART:KPROF,JLEV)*&
     & PRTR0(KSTART:KPROF,JLEV)*&
     & (ZPTILD(KSTART:KPROF,JLEV)/PRES0F(KSTART:KPROF,JLEV) + 1.0_JPRB)  
  ELSEIF (NVDVAR==3) THEN
    ZDPHI(KSTART:KPROF,JLEV)=PLNPR0(KSTART:KPROF,JLEV)*PRTR0(KSTART:KPROF,JLEV)
  ELSEIF (NVDVAR==4) THEN
    ZDPHI(KSTART:KPROF,JLEV)=PLNPR0(KSTART:KPROF,JLEV)*PRTR0(KSTART:KPROF,JLEV)
  ENDIF

ENDDO

IF ( LDGWADV ) THEN

! * Calculate RHS term for gw equation for internal half-layers.

  DO JLEV=1, KFLEV - 1
    DO JROF=KSTART,KPROF
      PTNDGW(JROF,JLEV) = ZRG2 *  &
       & ( ZPTILD(JROF,JLEV+1) - ZPTILD(JROF,JLEV) ) / &
       & ( PRES0F(JROF,JLEV+1) - PRES0F(JROF,JLEV) )  
    ENDDO
  ENDDO

ELSE    

! * Calculate RHS term for d-hat equation for internal half-layers.

  DO JLEV=2, KFLEV - 1
    DO JROF=KSTART,KPROF
      ZAL=1.0_JPRB/(PRES0F(JROF,JLEV)-PRES0F(JROF,JLEV-1))
      ZCL=1.0_JPRB/(PRES0F(JROF,JLEV+1)-PRES0F(JROF,JLEV))

      PTNDVD(JROF,JLEV)=-ZRG2*(&
       & ZAL * ZPTILD(JROF,JLEV-1) &
       & - (ZAL+ZCL) * ZPTILD(JROF,JLEV) &
       & + ZCL * ZPTILD(JROF,JLEV+1) )/ZDPHI(JROF,JLEV)  
    ENDDO
  ENDDO

ENDIF

IF ( LDGWADV ) THEN

! * Calculate RHS term for gw equation for upper and lower boundaries.

  DO JROF=KSTART,KPROF

    IF(LDPLANE) THEN
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
       & + 0.5_JPRB*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)&
       & + PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))&
       & * POROGL(JROF)  
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
       & + 0.5_JPRB*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)&
       & + PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))&
       & * POROGM(JROF)  
    ELSE
      ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))* POROGL(JROF)
      ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))&
       & * POROGM(JROF)  
    ENDIF

    ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2 &
     & + POROGMM(JROF)*PVT0(JROF,KFLEV)**2 &
     & + 2.0_JPRB*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)  

    ! * This upper boundary condition assumes that:
    !   - top hydrostatic pressure is zero (prehyd_top=0)
    !   - top anhydrostatic anomaly of pressure is zero ([pre - prehyd]_top=0)
    PTNDGW(JROF,0) = ZRG2*ZPTILD(JROF,1)/PRES0F(JROF,1)

    PTNDGW(JROF,KFLEV) = ZRG2 * ( ZACUGF +ZACVGF +ZJACOB )

  ENDDO
  
ELSE    

! * Calculate RHS term for d-hat equation for upper and lower boundaries.

  IF (LDVSLWBC) THEN

    DO JROF=KSTART,KPROF

      IF(LDPLANE) THEN
        ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
         & + 0.5_JPRB*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)&
         & + PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))&
         & * POROGL(JROF)  
        ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
         & + 0.5_JPRB*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)&
         & + PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))&
         & * POROGM(JROF)  
      ELSE
        ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))* POROGL(JROF)
        ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))&
         & * POROGM(JROF)  
      ENDIF

      ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2 &
       & + POROGMM(JROF)*PVT0(JROF,KFLEV)**2 &
       & + 2.0_JPRB*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)  

      ZDELTU = (PALPH0(JROF,KFLEV)*PRTR0(JROF,KFLEV)&
       & /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
       & * (2.0_JPRB*POROGL(JROF)*PUT0L(JROF,KFLEV)&
       & +POROGL(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
       & +POROGM(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))&
       & +PUT0(JROF,KFLEV)*POROGLL(JROF)&
       & +PVT0(JROF,KFLEV)*POROGLM(JROF))  

      ZDELTV = (PALPH0(JROF,KFLEV)*PRTR0(JROF,KFLEV)&
       & /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
       & * ( POROGM(JROF)*PUT0L(JROF,KFLEV)+&
       & 2.0_JPRB*POROGM(JROF)*(PDIVT0(JROF,KFLEV)&
       & -PUT0L(JROF,KFLEV))&
       & +POROGL(JROF)*PVT0L(JROF,KFLEV)&
       & +PUT0(JROF,KFLEV)*POROGLM(JROF)&
       & +PVT0(JROF,KFLEV)*POROGMM(JROF))  

      ZDIFFU = ZDELTU &
       & * (POROGL(JROF)*PUT0L(JROF,KFLEV)&
       & +POROGM(JROF)*PVT0L(JROF,KFLEV)&
       & +PUT0(JROF,KFLEV)*POROGLL(JROF)&
       & +PVT0(JROF,KFLEV)*POROGLM(JROF))  

      ZDIFFV = ZDELTV &
       & * (POROGL(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))&
       & +POROGM(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))&
       & +PUT0(JROF,KFLEV)*POROGLM(JROF)&
       & +PVT0(JROF,KFLEV)*POROGMM(JROF))  

!     - condition von Neumann
      ZWB1 =-1.0_JPRB/(PRES0F(JROF,2)-PRES0F(JROF,1))
!     - modify to get condition Dirichlet
      ZWB1 = ZWB1*PRES0F(JROF,2)/PRES0F(JROF,1)
      ZWC1 = 1.0_JPRB/(PRES0F(JROF,2)-PRES0F(JROF,1))

      ZWSL=-1.0_JPRB/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))

      PTNDVD(JROF,1)  = - ZRG2 * (&
       & ZWB1*ZPTILD(JROF,1)+ZWC1*ZPTILD(JROF,2)) / ZDPHI(JROF,1)  
      PTNDVD(JROF,KFLEV)= ( - ZRG2 * &
       & ZWSL*( ZPTILD(JROF,KFLEV)-ZPTILD(JROF,KFLEV-1) )&
       & -ZACUGF -ZACVGF -ZJACOB +ZDIFFU +ZDIFFV &
       & ) / ZDPHI(JROF,KFLEV)  

      ! For diagnostic BBC in NH
      IF (LRDBBC) THEN
        PDBBC(JROF)= -ZACUGF -ZACVGF -ZJACOB
        PDPHI(JROF,1:KFLEV)=1.0_JPRB/ZDPHI(JROF,1:KFLEV)
        IF (LLTWOTL) THEN
          PGWS(JROF)= PUT0(JROF,KFLEV)*POROGL(JROF)+ &
           & PVT0(JROF,KFLEV)*POROGM(JROF)  
        ELSE
          PGWS(JROF)= PUT9(JROF,KFLEV)*POROGL(JROF)+ &
           & PVT9(JROF,KFLEV)*POROGM(JROF)  
        ENDIF
      ENDIF

    ENDDO

  ELSE

    DO JROF=KSTART,KPROF

      IF(LDPLANE) THEN
        ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)&
         & + 0.5_JPRB*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)&
         & + PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))&
         & * POROGL(JROF)  
        ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)&
         & + 0.5_JPRB*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)&
         & + PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))&
         & * POROGM(JROF)  
      ELSE
        ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))* POROGL(JROF)
        ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))&
         & * POROGM(JROF)  
      ENDIF

      ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2 &
       & + POROGMM(JROF)*PVT0(JROF,KFLEV)**2 &
       & + 2.0_JPRB*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)  

!     - condition von Neumann
      ZWB1 =-1.0_JPRB/(PRES0F(JROF,2)-PRES0F(JROF,1))
!     - modify to get condition Dirichlet
      ZWB1 = ZWB1*PRES0F(JROF,2)/PRES0F(JROF,1)
      ZWC1 = 1.0_JPRB/(PRES0F(JROF,2)-PRES0F(JROF,1))

      ZWSL=-1.0_JPRB/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))

      PTNDVD(JROF,1)  = - ZRG2 * (&
       & ZWB1*ZPTILD(JROF,1)+ZWC1*ZPTILD(JROF,2) ) / ZDPHI(JROF,1)  
      PTNDVD(JROF,KFLEV)= ( - ZRG2 * &
       & ZWSL * ( ZPTILD(JROF,KFLEV)-ZPTILD(JROF,KFLEV-1) ) &
       & -ZACUGF -ZACVGF -ZJACOB ) / ZDPHI(JROF,KFLEV)  

!      For diagnostic BBC in NH
      IF (LRDBBC) THEN
        PDBBC(JROF)= -ZACUGF -ZACVGF -ZJACOB
        PDPHI(JROF,1:KFLEV)=1.0_JPRB/ZDPHI(JROF,1:KFLEV)
        IF (LLTWOTL) THEN
          PGWS(JROF)= PUT0(JROF,KFLEV)*POROGL(JROF)+ &
           & PVT0(JROF,KFLEV)*POROGM(JROF)  
        ELSE
          PGWS(JROF)= PUT9(JROF,KFLEV)*POROGL(JROF)+ &
           & PVT9(JROF,KFLEV)*POROGM(JROF)  
        ENDIF
      ENDIF

    ENDDO

  ENDIF

ENDIF

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZDELF0 = PLNPR0(JROF,JLEV)*PRTR0(JROF,JLEV)

    ZLVG0 = ((PLHU0(JROF,JLEV)-PUT0(JROF,JLEV))*PGPHL(JROF,JLEV)&
     & +(PLHV0(JROF,JLEV)-PVT0(JROF,JLEV))*PGPHM(JROF,JLEV)&
     & +(PUT0(JROF,JLEV)-PLHU0(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
     & +(PVT0(JROF,JLEV)-PLHV0(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
     & /ZDELF0  

    IF ( .NOT. LDGWADV ) THEN
      ZLVGW = ((PLHU0(JROF,JLEV)-PUT0(JROF,JLEV))*PGRAWL(JROF,JLEV)&
       & +(PLHV0(JROF,JLEV)-PVT0(JROF,JLEV))*PGRAWM(JROF,JLEV)&
       & +(PUT0(JROF,JLEV)-PLHU0(JROF,JLEV-1))*PGRAWL(JROF,JLEV-1)&
       & +(PVT0(JROF,JLEV)-PLHV0(JROF,JLEV-1))*PGRAWM(JROF,JLEV-1)&
       & ) / ZDPHI(JROF,JLEV)  

      PTNDVD(JROF,JLEV)  = PTNDVD(JROF,JLEV)+ZLVGW
    ENDIF  

    P3DIVG(JROF,JLEV)=PDIVT0(JROF,JLEV)+PSVDT0(JROF,JLEV)

    ZR0 = PRRED0(JROF,JLEV) * &
     & (ZPTILD(JROF,JLEV)/PRES0F(JROF,JLEV) + 1.0_JPRB)  

    IF ((NVDVAR==0).OR.(NVDVAR==1)) THEN
      PD3Y0(JROF,JLEV)=PSVDT0(JROF,JLEV) * &
       & (ZDPHI(JROF,JLEV)/ZDELF0 - 1.0_JPRB)+ZLVG0  
      P3DIVG(JROF,JLEV)=P3DIVG(JROF,JLEV)+ PD3Y0(JROF,JLEV)
    ELSEIF (NVDVAR==2) THEN
      PD3Y0(JROF,JLEV)=PSVDT0(JROF,JLEV) * &
       & (RD/PRRED0(JROF,JLEV) - 1.0_JPRB) + ZLVG0  
      P3DIVG(JROF,JLEV)=P3DIVG(JROF,JLEV)+ PD3Y0(JROF,JLEV)
    ELSEIF (NVDVAR==3) THEN
      PD3Y0(JROF,JLEV)=PSVDT0(JROF,JLEV) * &
       & (RD/ZR0 - 1.0_JPRB) + ZLVG0  
      P3DIVG(JROF,JLEV)=P3DIVG(JROF,JLEV)+ PD3Y0(JROF,JLEV)
    ELSEIF (NVDVAR==4) THEN
      PD3Y0(JROF,JLEV)=ZLVG0
      P3DIVG(JROF,JLEV)=P3DIVG(JROF,JLEV)+ PSVDAUXT0(JROF,JLEV)* &
       & (RD/ZR0 - 1.0_JPRB)  
    ENDIF

  ENDDO
ENDDO

IF (.NOT.LLTWOTL) THEN
  IF (LPC_OLD) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       calculation of p/pi for diff. variables for pressure departure
        IF (NPDVAR==0) THEN
          ZPPI9(JROF) = PSPDT9(JROF,JLEV)*PSITLAF(JLEV) &
           & /PRES9F(JROF,JLEV) + 1.0_JPRB  
        ELSEIF (NPDVAR==1) THEN
          ZPPI9(JROF) = PSPDT9(JROF,JLEV) + 1.0_JPRB
        ELSEIF (NPDVAR==2) THEN
          ZPPI9(JROF) = EXP( PSPDT9(JROF,JLEV) )
        ENDIF

        ZDELF9 =PLNPR9(JROF,JLEV)*PTT9(JROF,JLEV)*PRRED0(JROF,JLEV)
        ZLVG9 =&
         & ((PLHU9(JROF,JLEV)-PUT9(JROF,JLEV))*PGPHL(JROF,JLEV)&
         & +(PLHV9(JROF,JLEV)-PVT9(JROF,JLEV))*PGPHM(JROF,JLEV)&
         & +(PUT9(JROF,JLEV)-PLHU9(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
         & +(PVT9(JROF,JLEV)-PLHV9(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
         & /ZDELF9  

        ZR0 = PRRED0(JROF,JLEV) * &
         & (ZPTILD(JROF,JLEV)/PRES0F(JROF,JLEV) + 1.0_JPRB)  

        IF (NVDVAR==0) THEN
          PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
           & (PSIDPHI(JLEV)/ZDELF9 - 1.0_JPRB) + ZLVG9  
        ELSEIF (NVDVAR==1) THEN
          PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
           & (PTT9(JROF,JLEV)*PSIDPHI(JLEV)/(SITR*ZDELF9) - 1.0_JPRB) + ZLVG9  
        ELSEIF (NVDVAR==2) THEN
          PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
           & (RD*ZPPI9(JROF)/ZR0-1.0_JPRB) + ZLVG9  
        ELSEIF (NVDVAR==3) THEN
          PD3Y9(JROF,JLEV)=PSVDT9(JROF,JLEV) * &
           & (RD/ZR0-1.0_JPRB) + ZLVG9  
        ELSEIF (NVDVAR==4) THEN
          PD3Y9(JROF,JLEV)=ZLVG9
        ENDIF

      ENDDO
    ENDDO

  ELSEIF ((.NOT.LPC_OLD) .AND. (NVDVAR == 4)) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZDELF9 =PLNPR9(JROF,JLEV)*PTT9(JROF,JLEV)*PRRED0(JROF,JLEV)
        PD3Y9(JROF,JLEV) =&
         & ((PLHU9(JROF,JLEV)-PUT9(JROF,JLEV))*PGPHL(JROF,JLEV)&
         & +(PLHV9(JROF,JLEV)-PVT9(JROF,JLEV))*PGPHM(JROF,JLEV)&
         & +(PUT9(JROF,JLEV)-PLHU9(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
         & +(PVT9(JROF,JLEV)-PLHV9(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
         & /ZDELF9  
      ENDDO
    ENDDO

  ENDIF
ENDIF

IF ( .NOT. LDGWADV ) THEN
  DO JLEV=2,KFLEV-1

    IF (NVDVAR==0) THEN
      DO JROF=KSTART,KPROF
        Z1=0.5_JPRB*PSVDT0(JROF,JLEV)*PRDELP(JROF,JLEV)
        Z2=0.5_JPRB*PSITLAF(JLEV)*PRDELP(JROF,JLEV)
        ZPOMER = PSIRDEL(JLEV)/PRDELP(JROF,JLEV)

        PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV)&
         & +( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB)&
         & -PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB) )*Z1 &
         & +( PEVEL(JROF,JLEV)*PSVDT0(JROF,JLEV+1)*(1.0_JPRB-PSIDELP(JLEV+1)&
         & *PRDELP(JROF,JLEV+1)*ZPOMER)/PSITLAF(JLEV+1)&
         & -PEVEL(JROF,JLEV-1)*PSVDT0(JROF,JLEV-1)*(1.0_JPRB-PSIDELP(JLEV-1)&
         & *PRDELP(JROF,JLEV-1)*ZPOMER)/PSITLAF(JLEV-1) )*Z2  
      ENDDO
    ELSEIF (NVDVAR==1) THEN
      DO JROF=KSTART,KPROF
        ZRCV = PKAP(JROF,JLEV)/(1.0_JPRB-PKAP(JROF,JLEV))
        Z1=0.5_JPRB*PSVDT0(JROF,JLEV)*PRDELP(JROF,JLEV)
        Z2=0.5_JPRB*PSITLAF(JLEV)*PRDELP(JROF,JLEV)
        ZPOMER = PSIRDEL(JLEV)/PRDELP(JROF,JLEV)

        PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV)&
         & +( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)/PSITLAF(JLEV)-3._JPRB)&
         & -PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV-1)/PSITLAF(JLEV)-3._JPRB) )*Z1 &
         & +( PEVEL(JROF,JLEV)*PSVDT0(JROF,JLEV+1)*(1.0_JPRB-PSIDELP(JLEV+1)&
         & *PRDELP(JROF,JLEV+1)*ZPOMER)/PSITLAF(JLEV+1)&
         & -PEVEL(JROF,JLEV-1)*PSVDT0(JROF,JLEV-1)*(1.0_JPRB-PSIDELP(JLEV-1)&
         & *PRDELP(JROF,JLEV-1)*ZPOMER)/PSITLAF(JLEV-1) )*Z2 &
         & +ZRCV*PSVDT0(JROF,JLEV)*P3DIVG(JROF,JLEV)  
      ENDDO
    ELSEIF (NVDVAR==2) THEN
      DO JROF=KSTART,KPROF
        ZRCV = PKAP(JROF,JLEV)/(1.0_JPRB-PKAP(JROF,JLEV))
        PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV) + PSVDT0(JROF,JLEV) * (&
         & PDIVT0(JROF,JLEV) + ZRCV*P3DIVG(JROF,JLEV) + PVVEL(JROF,JLEV))  
      ENDDO
    ELSEIF (NVDVAR==3) THEN
      DO JROF=KSTART,KPROF
        PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV) + PSVDT0(JROF,JLEV) *(&
         & PDIVT0(JROF,JLEV) - P3DIVG(JROF,JLEV) )  
      ENDDO
    ELSEIF (NVDVAR==4) THEN
      DO JROF=KSTART,KPROF
        PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV) + PSVDAUXT0(JROF,JLEV) *(&
         & PDIVT0(JROF,JLEV) - P3DIVG(JROF,JLEV) )  
      ENDDO
    ENDIF
  ENDDO
ENDIF
    
! * Pressure departure term for layers 2 to L-1.
IF ( NPDVAR == 0 ) THEN    
  DO JLEV=2,KFLEV-1
    DO JROF=KSTART,KPROF
      ZEPN=-0.5_JPRB*PSPDT0(JROF,JLEV)*PRDELP(JROF,JLEV)/PSITLAF(JLEV)
      PTNDPD(JROF,JLEV)=&
       & ( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)-PSITLAF(JLEV))&
       & +PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV)-PSITLAF(JLEV-1)) )*ZEPN  
    ENDDO
  ENDDO
ENDIF  

IF ( .NOT. LDGWADV ) THEN

  IF (NVDVAR==0) THEN
    DO JROF=KSTART,KPROF
      Z1=0.5_JPRB*PSVDT0(JROF,1)*PRDELP(JROF,1)
      Z2=0.5_JPRB*PSITLAF(1)*PRDELP(JROF,1)
      ZPOMTP = PSIRDEL(1)/PRDELP(JROF,1)

      PTNDVD(JROF,1) = PTNDVD(JROF,1)&
       & +PEVEL(JROF,1)*(PSITLAF(2)/PSITLAF(1)-3._JPRB)*Z1 &
       & +PEVEL(JROF,1)*PSVDT0(JROF,2)*((1.0_JPRB-PSIDELP(2)&
       & *PRDELP(JROF,2)*ZPOMTP)/PSITLAF(2))*Z2  
    ENDDO
  ELSEIF (NVDVAR==1) THEN
    DO JROF=KSTART,KPROF
      ZRCV = PKAP(JROF,1)/(1.0_JPRB-PKAP(JROF,1))
      Z1=0.5_JPRB*PSVDT0(JROF,1)*PRDELP(JROF,1)
      Z2=0.5_JPRB*PSITLAF(1)*PRDELP(JROF,1)
      ZPOMTP = PSIRDEL(1)/PRDELP(JROF,1)

      PTNDVD(JROF,1) = PTNDVD(JROF,1)&
       & +PEVEL(JROF,1)*(PSITLAF(2)/PSITLAF(1)-3._JPRB)*Z1 &
       & +PEVEL(JROF,1)*PSVDT0(JROF,2)*((1.0_JPRB-PSIDELP(2)&
       & *PRDELP(JROF,2)*ZPOMTP)/PSITLAF(2))*Z2 &
       & +ZRCV*PSVDT0(JROF,1)*P3DIVG(JROF,1)  
    ENDDO
  ELSEIF (NVDVAR==2) THEN
    DO JROF=KSTART,KPROF
      ZRCV = PKAP(JROF,1)/(1.0_JPRB-PKAP(JROF,1))
      PTNDVD(JROF,1) = PTNDVD(JROF,1) + PSVDT0(JROF,1) * (&
       & PDIVT0(JROF,1) + ZRCV*P3DIVG(JROF,1) + PVVEL(JROF,1))  
    ENDDO
  ELSEIF (NVDVAR==3) THEN
    DO JROF=KSTART,KPROF
      PTNDVD(JROF,1) = PTNDVD(JROF,1) + PSVDT0(JROF,1) *(&
       & PDIVT0(JROF,1) - P3DIVG(JROF,1) )  
    ENDDO
  ELSEIF (NVDVAR==4) THEN
    DO JROF=KSTART,KPROF
      PTNDVD(JROF,1) = PTNDVD(JROF,1) + PSVDAUXT0(JROF,1) *(&
       & PDIVT0(JROF,1) - P3DIVG(JROF,1) )  
    ENDDO
  ENDIF
    
  IF (NVDVAR==0) THEN
    DO JROF=KSTART,KPROF
      Z1=0.5_JPRB*PSVDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)
      Z2=0.5_JPRB*PSITLAF(KFLEV)*PRDELP(JROF,KFLEV)
      ZPOMBT = PSIRDEL(KFLEV)/PRDELP(JROF,KFLEV)

      PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV)&
       & -PEVEL(JROF,KFLEV-1)*(PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB)*Z1 &
       & -PEVEL(JROF,KFLEV-1)*PSVDT0(JROF,KFLEV-1)*&
       & ((1.0_JPRB-PSIDELP(KFLEV-1)*&
       & PRDELP(JROF,KFLEV-1)*ZPOMBT)/PSITLAF(KFLEV-1))*Z2  
    ENDDO
  ELSEIF (NVDVAR==1) THEN
    DO JROF=KSTART,KPROF
      ZRCV = PKAP(JROF,KFLEV)/(1.0_JPRB-PKAP(JROF,KFLEV))
      Z1=0.5_JPRB*PSVDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)
      Z2=0.5_JPRB*PSITLAF(KFLEV)*PRDELP(JROF,KFLEV)
      ZPOMBT = PSIRDEL(KFLEV)/PRDELP(JROF,KFLEV)

      PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV)&
       & -PEVEL(JROF,KFLEV-1)*(PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3._JPRB)*Z1 &
       & -PEVEL(JROF,KFLEV-1)*PSVDT0(JROF,KFLEV-1)*&
       & ((1.0_JPRB-PSIDELP(KFLEV-1)*&
       & PRDELP(JROF,KFLEV-1)*ZPOMBT)/PSITLAF(KFLEV-1))*Z2 &
       & +ZRCV*PSVDT0(JROF,KFLEV)*P3DIVG(JROF,KFLEV)  
    ENDDO
  ELSEIF (NVDVAR==2) THEN
    DO JROF=KSTART,KPROF
      ZRCV = PKAP(JROF,KFLEV)/(1.0_JPRB-PKAP(JROF,KFLEV))
      PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV) + PSVDT0(JROF,KFLEV) * (&
       & PDIVT0(JROF,KFLEV) + ZRCV*P3DIVG(JROF,KFLEV) + PVVEL(JROF,KFLEV))  
    ENDDO
  ELSEIF (NVDVAR==3) THEN
    DO JROF=KSTART,KPROF
      PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV) + PSVDT0(JROF,KFLEV) *(&
       & PDIVT0(JROF,KFLEV) - P3DIVG(JROF,KFLEV) )  
    ENDDO
  ELSEIF (NVDVAR==4) THEN
    DO JROF=KSTART,KPROF
      PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV) + PSVDAUXT0(JROF,KFLEV) *( &
       & PDIVT0(JROF,KFLEV) - P3DIVG(JROF,KFLEV) )  
    ENDDO
  ENDIF
  
ENDIF 

! * Pressure departure term near upper and lower boundaries (layers 1 and L).
IF ( NPDVAR == 0 ) THEN
  DO JROF=KSTART,KPROF

    ZEPNTP=-0.5_JPRB*PSPDT0(JROF,1)*PRDELP(JROF,1)/PSITLAF(1)
    PTNDPD(JROF,1)= PEVEL(JROF,1)*(PSITLAF(2)-PSITLAF(1)) * ZEPNTP

    ZEPNBT =-0.5_JPRB*PSPDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)/PSITLAF(KFLEV)
    PTNDPD(JROF,KFLEV) = PEVEL(JROF,KFLEV-1)&
     & *(PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*ZEPNBT  

  ENDDO
ENDIF

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZCPCV = 1.0_JPRB/(1.0_JPRB-PKAP(JROF,JLEV))

    IF (NPDVAR==0) THEN
      PTNDPD(JROF,JLEV) = PTNDPD(JROF,JLEV)&
       & - ZCPCV*PSPDT0(JROF,JLEV)*P3DIVG(JROF,JLEV)&
       & - PRES0F(JROF,JLEV)&
       & *(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV))&
       & /PSITLAF(JLEV)  
    ELSEIF (NPDVAR==1) THEN
      PTNDPD(JROF,JLEV) = -(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV) )&
       & * (ZPTILD(JROF,JLEV)/PRES0F(JROF,JLEV) + 1.0_JPRB)  
    ELSEIF (NPDVAR==2) THEN
      PTNDPD(JROF,JLEV) = -(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV))
    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHPDVD',1,ZHOOK_HANDLE)
END SUBROUTINE GNHPDVD
