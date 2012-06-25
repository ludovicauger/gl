SUBROUTINE LANHSI( &
 ! --- INPUT ------------------------------------------------------------------
 & KPROMA,KST,KPROF,KFLEV,&
 & LDGWADV,&
 & PGFL,&
 & PUT0,PVT0,PDIVT0,PSVDT0,PSPDT0,&
 & PUT9,PVT9,PDIVT9,PSVDT9,PSPDT9,& 
 & PTT0L,PTT0M,PSPT0L,PSPT0M,PSPDT0L,PSPDT0M,&
 & PTT9L,PTT9M,PSPT9L,PSPT9M,PSPDT9L,PSPDT9M,&
 & PRCORI,PREDIV,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PSDIV0,PSDIV9,PTOD0,PTOD9,&
 & PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M,&
 & PSPDS0,PSPDS9,PLPD0,PLPD9,PDPD0,PDPD9)  

!**** *LANHSI*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 
!                NH-PDVD model (LNH_PDVD=T).

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme
!        for U,V (momentum) equation, T (temperature) equation,
!        ps or ln(ps) (continuity) equation, NH variables equations.
!        NH model with (log(pre/prehyd),d3 or d4) NH variables. 

!**   Interface.
!     ----------
!        *CALL* *LANHSI(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KST      - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          LDGWADV  - T/F: SVD var is 'gw' or vertical divergence
!          PGFL     - unified_treatment grid-point fields.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PDIVT0   - horizontal divergence at t.
!          PSVDT0   - NH SVD-variable at time t.
!          PSPDT0   - NH SPD-variable at time t.
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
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
!          PDPD0    - SI term at time t for "gw" equation (LDGWADV only).
!          PDPD9    - SI term at time t-dt for "gw" equation (LDGWADV only).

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routine LASSIE and
!        code introduced by M. JANOUSEK and R. BUBNOVA.

!     Modifications.
!     --------------
!   Original : APRIL 1996.
!   Modified NOV 1999 by K. YESSAD:
!       - rewrite according the Eulerian code using SITNU and SIGAM.
!       - additional cleaning.
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   Modified 04-02-06: Y. Seity : new arg to GPRCP (rain, snow and graupel)
!   20-Feb-2005 J. Vivoda GWADV scheme (no L term for "gw" formulation)
!   M.Hamrud  15-Jan-2006  Revised GPRCP
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpol. in NH+LGWADV.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!  End Modifications
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL  ,ONLY : YGFL
USE YOMCST    ,ONLY : RD       ,RG
USE YOMCT0    ,ONLY : LSPRT    ,LTWOTL
USE YOMDYN    ,ONLY : LIMPF    ,SITRA

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDGWADV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPD9(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR9  (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSVDT(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDUM(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gprcp.intfb.h"
#include "siseve.intfb.h"
#include "sidd.intfb.h"
#include "siptp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LANHSI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IPROFS=KPROF-KST+1

!     ------------------------------------------------------------------

! * Variables at time 0 (SL3TL and SL2TL).

IF (LDGWADV) THEN

  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PGAGT0L(JROF,JLEV)=0.0_JPRB
      PGAGT0M(JROF,JLEV)=0.0_JPRB
      PTOD0  (JROF,JLEV)=0.0_JPRB
      PSPDS0 (JROF,JLEV)=0.0_JPRB
      PLPD0  (JROF,JLEV)=0.0_JPRB
      PDPD0  (JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
  PSDIV0(KST:KPROF)=0.0_JPRB

ELSEIF (.NOT.LDGWADV) THEN

  ! - Computation of SI terms for continuity, T and Pcha equations.
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      ZSVDT(JROF,JLEV)=PSVDT0(JROF,JLEV)/PREDIV(JROF)
    ENDDO
  ENDDO
  CALL SIPTP(KPROMA,1,PDIVT0(KST,1),ZSVDT(KST,1),&
   & PSPDS0(KST,1),PTOD0(KST,1),PSDIV0(KST),IPROFS)  
  ! - Computation of SI terms for momentum equation.
  CALL SIDD(KPROMA,1,PGAGT0L(KST,1),ZDUM(KST,1),&
   & PSPDT0L(KST,1),PTT0L(KST,1),PSPT0L(KST),IPROFS)  
  CALL SIDD(KPROMA,1,PGAGT0M(KST,1),ZDUM(KST,1),&
   & PSPDT0M(KST,1),PTT0M(KST,1),PSPT0M(KST),IPROFS)  
  ! - Computation of SI terms for rescaled "pseudo" vertical divergence eqn.
  CALL SISEVE(KPROMA,1,PSPDT0(KST,1),PLPD0(KST,1),IPROFS)
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PLPD0(JROF,JLEV)=(RG*RG/(RD*SITRA))*PLPD0(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

! * Variables at time 9 (SL3TL only).

IF (.NOT.LTWOTL) THEN

  IF (LDGWADV) THEN

    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        PGAGT9L(JROF,JLEV)=0.0_JPRB
        PGAGT9M(JROF,JLEV)=0.0_JPRB
        PTOD9  (JROF,JLEV)=0.0_JPRB
        PSPDS9 (JROF,JLEV)=0.0_JPRB
        PLPD9  (JROF,JLEV)=0.0_JPRB
        PDPD9  (JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO
    PSDIV9(KST:KPROF)=0.0_JPRB

  ELSEIF (.NOT.LDGWADV) THEN

    ! - Computation of SI terms for continuity, T and Pcha equations.
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZSVDT(JROF,JLEV)=PSVDT9(JROF,JLEV)/PREDIV(JROF)
      ENDDO
    ENDDO
    CALL SIPTP(KPROMA,1,PDIVT9(KST,1),ZSVDT(KST,1),&
     & PSPDS9(KST,1),PTOD9(KST,1),PSDIV9(KST),IPROFS)  
    ! - Computation of SI terms for momentum equation.
    CALL SIDD(KPROMA,1,PGAGT9L(KST,1),ZDUM(KST,1),&
     & PSPDT9L(KST,1),PTT9L(KST,1),PSPT9L(KST),IPROFS)  
    CALL SIDD(KPROMA,1,PGAGT9M(KST,1),ZDUM(KST,1),&
     & PSPDT9M(KST,1),PTT9M(KST,1),PSPT9M(KST),IPROFS)  
    ! - Computation of SI terms for rescaled "pseudo" vertical divergence eqn.
    CALL SISEVE(KPROMA,1,PSPDT9(KST,1),PLPD9(KST,1),IPROFS)
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        PLPD9(JROF,JLEV)=(RG*RG/(RD*SITRA))*PLPD9(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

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

IF (LHOOK) CALL DR_HOOK('LANHSI',1,ZHOOK_HANDLE)
END SUBROUTINE LANHSI

