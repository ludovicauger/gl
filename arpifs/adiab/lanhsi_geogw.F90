SUBROUTINE LANHSI_GEOGW( &
 ! --- INPUT ------------------------------------------------------------------
 & KPROMA,KST,KPROF,KFLEV,&
 & PGFL,&
 & PUT0,PVT0,PTT0,PDIVT0,PSVDT0,PSPDT0,&
 & PUT9,PVT9,PTT9,PDIVT9,PSVDT9,PSPDT9,& 
 & PTT0L,PTT0M,PSPT0L,PSPT0M,PSPDT0L,PSPDT0M,&
 & PTT9L,PTT9M,PSPT9L,PSPT9M,PSPDT9L,PSPDT9M,&
 & PRCORI,PREDIV,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PSDIV0,PSDIV9,PTOD0,PTOD9,&
 & PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M,&
 & PSPDS0,PSPDS9,PLPD0,PLPD9)  

!**** *LANHSI_GEOGW*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 
!                Phi-gw NH model.

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme
!        for U,V (momentum) equation, T (temperature) equation,
!        ps or ln(ps) (continuity) equation, NH variables equations.
!        Phi-gw NH model.

!        The code under LSPRT and LIMPF is identical to the one of LANHSI.

!**   Interface.
!     ----------
!        *CALL* *LANHSI_GEOGW(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KST      - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          PGFL     - unified_treatment grid-point fields.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PTT0     - Temperature at t.
!          PDIVT0   - horizontal divergence at t.
!          PSVDT0   - NH SVD-variable at time t.
!          PSPDT0   - NH SPD-variable at time t.
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
!          PTT9     - Temperature at t-dt.
!          PDIVT9   - horizontal divergence at t-dt.
!          PSVDT9   - NH SVD-variable at time t-dt.
!          PSPDT9   - NH SPD-variable at time t-dt.
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of log(prehyds) at t.
!          PSPT0M   - meridian derivative of log(prehyds) at t.
!          PSPDT0L  - zonal derivative of NH SPD-variable at time t.
!          PSPDT0M  - meridian derivative of NH SPD-variable at time t.
!          PTT9L    - zonal derivative of the t-dt temperature.
!          PTT9M    - meridian derivative of the t-dt temperature.
!          PSPT9L   - zonal derivative of log(prehyds) at t-dt.
!          PSPT9M   - meridian derivative of log(prehyds) at t-dt.
!          PSPDT9L  - zonal derivative of NH SPD-variable at time t-dt.
!          PSPDT9M  - meridian derivative of NH SPD-variable at time t-dt.
!          PRCORI   - Coriolis parameter 2.OMEGA .
!          PREDIV   - (c**2)/(M**2).

!        OUTPUT:
!          PSDIV0   - semi-implicit term at time t for continuity equation.
!          PSDIV9   - semi-implicit term at time t-dt for continuity equation.
!          PTOD0    - semi-implicit term at time t for temperature equation.
!          PTOD9    - semi-implicit term at time t-dt for temperature equation.
!          PGAGT0L  - semi-implicit term at time t for U-wind equation.
!          PGAGT0M  - semi-implicit term at time t for V-wind equation.
!          PGAGT9L  - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M  - semi-implicit term at time t-dt for V-wind equation.
!          PSPDS0   - semi-implicit term at time t for SPD-var equation.
!          PSPDS9   - semi-implicit term at time t-dt for SPD-var equation.
!          PLPD0    - semi-implicit term at time t for SVD-var equation.
!          PLPD9    - semi-implicit term at time t-dt for SVD-var equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!        Called by LACDYN.

!     Reference.
!     ----------
!        Arpege documentation about semi-Lagrangian scheme (IDSL).
!        Arpege documentation about semi-implicit scheme (IDSI).

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routine LANHSI

!     Modifications.
!     --------------
!  Original : APRIL 2008.
!  End Modifications
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL  ,ONLY : YGFL
USE YOMCST    ,ONLY : RD       ,RG       ,RCVD     ,RCPD
USE YOMCT0    ,ONLY : LSPRT    ,LTWOTL
USE YOMDYN    ,ONLY : LIMPF    ,SITR     ,SITRA
USE YOMCVER   ,ONLY : LVFE_DBCS,LVFE_DBCT,LVFE_DERIB

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREDIV(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDS0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDS9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLPD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLPD9(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR9  (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSVDT(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZTOD(KPROMA,KFLEV) 
REAL(KIND=JPRB) :: ZW1L(KPROMA,0:KFLEV+1) 
REAL(KIND=JPRB) :: ZW1M(KPROMA,0:KFLEV+1) 
REAL(KIND=JPRB) :: ZW2(KPROMA,0:KFLEV+1) 
REAL(KIND=JPRB) :: ZW3(KPROMA,0:KFLEV+1) 
REAL(KIND=JPRB) :: ZW4(KPROMA,0:KFLEV+1) 
REAL(KIND=JPRB) :: ZIN(KPROMA,0:KFLEV+1) 

REAL(KIND=JPRB) :: ZCOEF,ZCOEG,ZCOEH,ZCOEI,ZCOEJ

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gprcp.intfb.h"
#include "sitnu.intfb.h"
#include "sivderi.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LANHSI_GEOGW',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IPROFS=KPROF-KST+1

!     ------------------------------------------------------------------

! * Variables at time 0 (SL3TL and SL2TL).

! - Computation of Nu*D and Tau*D, and SI term for continuity equation.
DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    ZSVDT(JROF,JLEV)=PSVDT0(JROF,JLEV)/PREDIV(JROF)
  ENDDO
ENDDO
CALL SITNU(KPROMA,1,PDIVT0(KST,1),ZTOD(KST,1),PSDIV0(KST),IPROFS)

! - Computation of (sivderi+1)*Phi, (sivderi+1).(sivderi)*Phi,
!   (sivderi+1)*grad(phi), sivderi*(gw), (sivderi+1)*T.
!   Apply the following upper conditions:
!    Phi_top=Phi_(l=1); gw_top=gw_(l=1); T_top=T_(l=1); (vert der)_top=0.
!   Apply the following lower conditions:
!    Phi_surf=Phis; gw_surf=gw_s; T_surf=T_(l=nflevg); (vert der)_surf=0.

! Constant upper BC; lower BC=0.
ZIN(KST:KPROF,1:KFLEV)=PSPDT0(KST:KPROF,1:KFLEV)
ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
CALL SIVDERI(IPROFS,2,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
 & PGPIN=ZIN(KST,0),PGPOUT=ZW2(KST,0))

! Constant upper BC; lower BC=0.
ZIN(KST:KPROF,1:KFLEV)=PSPDT0L(KST:KPROF,1:KFLEV)
ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
CALL SIVDERI(IPROFS,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
 & PGPIN=ZIN(KST,0),PGPOUT=ZW1L(KST,0))

! Constant upper BC; lower BC=0.
ZIN(KST:KPROF,1:KFLEV)=PSPDT0M(KST:KPROF,1:KFLEV)
ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
CALL SIVDERI(IPROFS,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
 & PGPIN=ZIN(KST,0),PGPOUT=ZW1M(KST,0))

! Constant upper BC; lower BC=0.
ZIN(KST:KPROF,1:KFLEV)=ZSVDT(KST:KPROF,1:KFLEV)
ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
CALL SIVDERI(IPROFS,0,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
 & PGPIN=ZIN(KST,0),PGPOUT=ZW3(KST,0))

! Constant upper BC; constant lower BC.
ZIN(KST:KPROF,1:KFLEV)=PTT0(KST:KPROF,1:KFLEV)
ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
ZIN(KST:KPROF,KFLEV+1)=ZIN(KST:KPROF,KFLEV)
CALL SIVDERI(IPROFS,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
 & PGPIN=ZIN(KST,0),PGPOUT=ZW4(KST,0))

! - Momentum equation.
DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    PGAGT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)+RD*SITR*PSPT0L(JROF) &
     & +ZW1L(JROF,JLEV)
    PGAGT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)+RD*SITR*PSPT0M(JROF) &
     & +ZW1M(JROF,JLEV)
  ENDDO
ENDDO
! - Temperature equation.
ZCOEF=RD*SITR/RCVD
ZCOEG=1.0_JPRB/(RD*SITRA)
DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    PTOD0(JROF,JLEV)=ZCOEF*(PDIVT0(JROF,JLEV)-ZCOEG*ZW3(JROF,JLEV))
  ENDDO
ENDDO
! - Phi equation.
ZCOEH=RD*SITR
ZCOEI=RCPD/(RD*SITR)
DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    PSPDS0(JROF,JLEV)=-ZCOEH*PSDIV0(JROF)+ZCOEH*ZCOEI*ZTOD(JROF,JLEV) &
     & -ZSVDT(JROF,JLEV)
  ENDDO
ENDDO
! - gw equation.
ZCOEJ=RG*RG/(RD*SITRA)
DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    PLPD0(JROF,JLEV)=ZCOEJ*(-RD*ZW4(JROF,JLEV)-ZW2(JROF,JLEV))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

! * Variables at time 9 (SL3TL only).

IF (.NOT.LTWOTL) THEN

  ! - Computation of Nu*D and Tau*D, and SI term for continuity equation.
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      ZSVDT(JROF,JLEV)=PSVDT9(JROF,JLEV)/PREDIV(JROF)
    ENDDO
  ENDDO
  CALL SITNU(KPROMA,1,PDIVT9(KST,1),ZTOD(KST,1),PSDIV9(KST),IPROFS)

  ! - Computation of (sivderi+1)*Phi, (sivderi+1).(sivderi)*Phi,
  !   (sivderi+1)*grad(phi), sivderi*(gw), (sivderi+1)*T.

  ! Constant upper BC; lower BC=0.
  ZIN(KST:KPROF,1:KFLEV)=PSPDT9(KST:KPROF,1:KFLEV)
  ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
  ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
  CALL SIVDERI(IPROFS,2,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PGPIN=ZIN(KST,0),PGPOUT=ZW2(KST,0))

  ! Constant upper BC; lower BC=0.
  ZIN(KST:KPROF,1:KFLEV)=PSPDT9L(KST:KPROF,1:KFLEV)
  ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
  ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
  CALL SIVDERI(IPROFS,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PGPIN=ZIN(KST,0),PGPOUT=ZW1L(KST,0))

  ! Constant upper BC; lower BC=0.
  ZIN(KST:KPROF,1:KFLEV)=PSPDT9M(KST:KPROF,1:KFLEV)
  ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
  ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
  CALL SIVDERI(IPROFS,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PGPIN=ZIN(KST,0),PGPOUT=ZW1M(KST,0))

  ! Constant upper BC; lower BC=0.
  ZIN(KST:KPROF,1:KFLEV)=ZSVDT(KST:KPROF,1:KFLEV)
  ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
  ZIN(KST:KPROF,KFLEV+1)=0.0_JPRB
  CALL SIVDERI(IPROFS,0,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PGPIN=ZIN(KST,0),PGPOUT=ZW3(KST,0))

  ! Constant upper BC; constant lower BC.
  ZIN(KST:KPROF,1:KFLEV)=PTT9(KST:KPROF,1:KFLEV)
  ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
  ZIN(KST:KPROF,KFLEV+1)=ZIN(KST:KPROF,KFLEV)
  CALL SIVDERI(IPROFS,1,LDVDERIB=LVFE_DERIB,LDBCS=LVFE_DBCS,LDBCT=LVFE_DBCT, &
   & PGPIN=ZIN(KST,0),PGPOUT=ZW4(KST,0))

  ! - Momentum equation.
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PGAGT9L(JROF,JLEV)=RD*PTT9L(JROF,JLEV)+RD*SITR*PSPT9L(JROF) &
       & +ZW1L(JROF,JLEV)
      PGAGT9M(JROF,JLEV)=RD*PTT9M(JROF,JLEV)+RD*SITR*PSPT9M(JROF) &
       & +ZW1M(JROF,JLEV)
    ENDDO
  ENDDO
  ! - Temperature equation.
  ZCOEF=RD*SITR/RCVD
  ZCOEG=1.0_JPRB/(RD*SITRA)
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PTOD9(JROF,JLEV)=ZCOEF*(PDIVT9(JROF,JLEV)-ZCOEG*ZW3(JROF,JLEV))
    ENDDO
  ENDDO
  ! - Phi equation.
  ZCOEH=RD*SITR
  ZCOEI=RCPD/(RD*SITR)
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PSPDS9(JROF,JLEV)=-ZCOEH*PSDIV9(JROF)+ZCOEH*ZCOEI*ZTOD(JROF,JLEV) &
       & -ZSVDT(JROF,JLEV)
    ENDDO
  ENDDO
  ! - gw equation.
  ZCOEJ=RG*RG/(RD*SITRA)
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PLPD9(JROF,JLEV)=ZCOEJ*(-RD*ZW4(JROF,JLEV)-ZW2(JROF,JLEV))
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd

IF (LSPRT) THEN
  IF (LTWOTL) THEN
    ! remark for lpc_full:
    !  predictor: treatment of "t" data.
    !  corrector: treatment of provisional "t+dt" data.
    ! So in this case this is always the Y[X]%MP data which are used.
    CALL GPRCP(KPROMA,KST,KPROF,KFLEV,PGFL=PGFL,PR=ZR9)
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        PTOD0(JROF,JLEV)=RD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    CALL GPRCP(KPROMA,KST,KPROF,KFLEV,PGFL=PGFL,KGFLTYP=9,PR=ZR9)
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        PTOD0(JROF,JLEV)=RD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
        PTOD9(JROF,JLEV)=RD*PTOD9(JROF,JLEV)/ZR9(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF

! * Add semi-implicit Coriolis terms to momentum eqn SI terms
!   if required (LIMPF=.T.).

IF (LIMPF) THEN
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PGAGT0L(JROF,JLEV)=PGAGT0L(JROF,JLEV)-PRCORI(JROF)*PVT0(JROF,JLEV)
      PGAGT0M(JROF,JLEV)=PGAGT0M(JROF,JLEV)+PRCORI(JROF)*PUT0(JROF,JLEV)
    ENDDO
  ENDDO
  IF (.NOT.LTWOTL) THEN
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        PGAGT9L(JROF,JLEV)=PGAGT9L(JROF,JLEV)-PRCORI(JROF)*PVT9(JROF,JLEV)
        PGAGT9M(JROF,JLEV)=PGAGT9M(JROF,JLEV)+PRCORI(JROF)*PUT9(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LANHSI_GEOGW',1,ZHOOK_HANDLE)
END SUBROUTINE LANHSI_GEOGW

