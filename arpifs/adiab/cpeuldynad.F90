SUBROUTINE CPEULDYNAD(CDCONF,&
 & KSTART,KPROF,PDT,&
 & PUT0,PVT0,PTT0,PVORT0,PDIVT0,&
 & PUT0L,PVT0L,PTT0L,PTT0M,&
 & PSPT0L,PSPT0M,&
 & PGFL,&
 & PUT9,PVT9,&
 & PDIVT9,PTT9L,PTT9M,PSPT9L,PSPT9M,&
 & PRCORI,PGM,PRATATH,PRATATX,PSDVBC,PKENE,PEVEL,PVVEL,PSGRTL,PSGRTM,&
 & PRES0,PRDELP,PKAP,&
 & PUT1,PVT1,PTT1,PSPT1,PGFLT1,&
 & PUSIC,PVSIC,PTSIC,PSPSIC,&
 & PUT5,PVT5,PTT5,PVORT5,PDIVT5,&
 & PUT5L,PVT5L,PTT5L,PTT5M,&
 & PGFL5,&
 & PSDVBC5,PEVEL5,PVVEL5,PRES5,PRDELP5,PKAP5,&
 & CDLOCK)  


!**** *CPEULDYNAD* - adjoint dynamic grid point calculations for Eulerian model.

!     Purpose.
!     --------
!     Adjoint Dynamic computations in grid-point space for Eulerian model.

!     The following options present in the direct code are not yet coded in AD:
!     - LRUBC=T and NDPSFI=1.
!     - LNHDYN=T.
!     - LPC_FULL=T.
!     - LVERTFE=T.

!**   Interface.
!     ----------
!        *CALL* *CPEULDYNAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - "stepo" configuration for grid-point calculations.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.

!        INPUT/OUTPUT OTHER THAN "...5" VARIABLES (corresponding to
!        INPUT variables in the TL code) + INPUT geometrical variables:
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PUT0L   - zonal derivative of U-wind at t.
!          PVT0L   - zonal derivative of V-wind at t.
!          PTT0L   - zonal derivative of T at t.
!          PTT0M   - meridian derivative of T at t.
!          PSPT0L  - zonal derivative of ps/ln(ps) at t.
!          PSPT0M  - meridian derivative of ps/ln(ps) at t.
!          PGFL    - GFL variables at t and t-dt. 
!          PUT9    - U-wind at t-dt.
!          PVT9    - V-wind at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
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
!          PRES0   - pressure on an interlayer at t.
!          PRDELP  - 1/(pressure depth of layers) at t.
!          PKAP    - R/CP at t.

!        INPUT/OUTPUT (corresponding to INPUT/OUTPUT variables in the TL code):
!          PUT1    - t+dt term for the U-wind equation.
!                    (as input contains the non lagged physics).
!          PVT1    - t+dt term for the V-wind equation.
!                    (as input contains the non lagged physics).
!          PTT1    - t+dt term for the temperature equation.
!                    (as input contains the non lagged physics).
!                    (as input contains the non lagged physics).
!          PSPT1   - t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).
!          PGFLT1  - t+dt term for the GFL variables equations.
!                    (as input contains the non lagged physics).

!        INPUT/OUTPUT (corresponding to OUTPUT variables in the TL code):
!          PUSIC   - SI correction for U-wind equation.
!          PVSIC   - SI correction for V-wind equation.
!          PTSIC   - SI correction for temperature equation.
!          PSPSIC  - SI correction for continuity equation.

!        INPUT "...5" VARIABLES:
!          PUT5    - U-component of the wind (trajectory).
!          PVT5    - V-component of the wind (trajectory).
!          PTT5    - temperature (trajectory).
!          PVORT5  - vorticity (trajectory).
!          PDIVT5  - divergence (trajectory).
!          PUT5L   - zonal derivative of U-wind (trajectory).
!          PVT5L   - zonal derivative of V-wind (trajectory).
!          PTT5L   - zonal derivative of T (trajectory).
!          PTT5M   - meridian derivative of T (trajectory).
!          PGFL5   - GFL variables (trajectory).
!          PSDVBC5 - vertical integral of divergence which appears in the RHS
!                    on continuity equation, including the "lrubc" and
!                    "delta m=1" contribution of (ETADOT DP/DETA).
!          PEVEL5  - ETADOT dP/dETA (trajectory).
!          PVVEL5  - omega/P a t.
!          PRES5   - pressure on an interlayer (trajectory).
!          PRDELP5 - 1/(pressure depth of layers) (trajectory).
!          PKAP5   - R/CP (trajectory).

!        INPUT:
!          CDLOCK  - variable to check the number of dummy arguments.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!      -- name = CPDYNAD --
!        Original : 90-03-22
!        Modified : 91-11-01 F Rabier (U V formulation)
!        Modified : 92-07-08 V. Ducrocq (introduction of a new curvature term
!         in the U equation and KGL1,KGL2 PRATATX in the call)
!        Modified : MARCH 1994 by K. YESSAD: semi-implicit scheme with
!                   not reduced divergence.
!        Modified : 96-02-20 L. Isaksen (Adapted for Message Passing)
!        Modified : 98-01-08 E. Holm (Ozone included)
!        Modified 99-09-17 by C. Temperton : add LIMPF option
!        Modified 99-11-15 by K. YESSAD:
!         - replace "psdiv" by "psdvbc" already containing the "lrubc"
!           and "delta m=1" contribution for term (ETADOT DP/DETA).
!         - some cleaning (comments, put dummy arguments in a more logical way,
!           remove useless dummy arguments).
!        Modified 01-01-18 by C. Temperton : add LSPRT option
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      -- name = CPEULDYNAD --
!        K.Yessad     : 20-03-2006: update according to the direct code
!          routine CPEULDYN and rename it into CPEULDYNAD.
!        M.Jidane 09-04-2006 : Compute R with q variables under key
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG  ,NPROMA
USE YOMCT0   , ONLY : LRFRIC  ,LSPRT   ,LRUBC    ,LNHDYN   ,LPC_FULL
USE YOMCVER  , ONLY : LVERTFE
USE YOMDYN   , ONLY : BETADT  ,RKRF    ,LIMPF    ,LSIDG    ,LDRY_ECMWF
USE YOMGEM   , ONLY : RSTRET
USE YOMCST   , ONLY : RD       ,RV      ,RETV
USE YOMPHY   , ONLY : NDPSFI
USE YOM_YGFL , ONLY : YGFL    ,YGFLC    ,YQ

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT9L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT9M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSDVBC(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKENE(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVVEL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRES0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES5(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(NPROMA,NFLEVG) 
CHARACTER(LEN=10) ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR0   (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZR5   (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSID  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDL (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDM (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (NPROMA       )
REAL(KIND=JPRB) :: ZSISPL(NPROMA       )
REAL(KIND=JPRB) :: ZSISPM(NPROMA       )
REAL(KIND=JPRB) :: ZSIT  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0L (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0M (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT5L (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT5M (NPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZBDT, ZED, ZED5

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "sigamad.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPEULDYNAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPEULDYNAD') CALL ABOR1('CPEULDYNAD: BAD NUMBER OF ARGUMENTS!')

IF (NDPSFI == 1) THEN
  CALL ABOR1(' CPEULDYNAD: NDPSFI=1 not yet coded in EUL AD model')
ENDIF
IF (LRUBC) THEN
  CALL ABOR1(' CPEULDYNAD: LRUBC=T not yet coded in EUL AD model')
ENDIF
IF (LNHDYN) THEN
  CALL ABOR1(' CPEULDYNAD: LNHDYN=T not yet coded in EUL AD model')
ENDIF
IF (LPC_FULL) THEN
  CALL ABOR1(' CPEULDYNAD: LPC_FULL=T not yet coded in EUL AD model')
ENDIF
IF (LVERTFE) THEN
  CALL ABOR1(' CPEULDYNAD: LVERTFE=T not yet coded in EUL AD model')
ENDIF

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

!     ------------------------------------------------------------------

!*       7+8.  Non linear tendency at time "t" and temporal advance.
!              -----------------------------------------------------

PSDVBC(KSTART:KPROF,NFLEVG)=PSDVBC(KSTART:KPROF,NFLEVG)&
 & -PDT/PRES5(KSTART:KPROF,NFLEVG)*PSPT1(KSTART:KPROF)  
PRES0(KSTART:KPROF,NFLEVG)=PRES0(KSTART:KPROF,NFLEVG)&
 & +PDT*PSDVBC5(KSTART:KPROF,NFLEVG)&
 & /(PRES5(KSTART:KPROF,NFLEVG)*PRES5(KSTART:KPROF,NFLEVG))*PSPT1(KSTART:KPROF)  

! * Rayleigh friction:
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PDT*RKRF(JLEV)*PUT1(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    PKAP(JROF,JLEV)=PKAP(JROF,JLEV)&
     & +PDT*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV) *PTT1(JROF,JLEV)  
    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     & +PDT*PKAP5(JROF,JLEV)*PVVEL5(JROF,JLEV) *PTT1(JROF,JLEV)  
    PVVEL(JROF,JLEV)=PVVEL(JROF,JLEV)&
     & +PDT*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV) *PTT1(JROF,JLEV)  
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)

    PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV) -PDT*PVT1(JROF,JLEV)
    PVT1  (JROF,JLEV)= PVT1  (JROF,JLEV)
    PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV) -PDT*PUT1(JROF,JLEV)
    PUT1  (JROF,JLEV)= PUT1  (JROF,JLEV)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT FOR PC SCHEME ONLY.
!              ---------------------------------

!nyc IF (LPC_FULL) THEN
!nyc   Not yet coded!
!nyc ENDIF

!     ------------------------------------------------------------------

!*       5.    SEMI-IMPLICIT CORRECTION.
!              -------------------------

ZBDT=0.0_JPRB
IF(CDCONF == 'A')THEN
  ZBDT=BETADT
ELSEIF(CDCONF == 'E'.OR.CDCONF == 'F') THEN
  ZBDT=0.0_JPRB
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=1,KPROF
    ZR0  (JROF,JLEV)=0.0_JPRB
    ZSID (JROF,JLEV)=0.0_JPRB
    ZSITL(JROF,JLEV)=0.0_JPRB
    ZSITM(JROF,JLEV)=0.0_JPRB
    ZTT0L(JROF,JLEV)=0.0_JPRB
    ZTT0M(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO

DO JROF=1,KPROF
  ZSISPL(JROF)=0.0_JPRB
  ZSISPM(JROF)=0.0_JPRB
ENDDO

DO JROF=KSTART,KPROF
  ZSISP (JROF)=0.0_JPRB
  ZSISP(JROF)=ZSISP(JROF)-ZBDT*PDT*0.5_JPRB*PSPSIC(JROF)
  PSPSIC(JROF)=0.0_JPRB
ENDDO

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZR5(JROF,JLEV)=RD+(RV-RD)*PGFL5(JROF,JLEV,YQ%MP5)
      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR5(JROF,JLEV)
    ENDDO
    IF (YQ%LCDERS) THEN
      DO JROF=KSTART,KPROF
        ZTT5L(JROF,JLEV)=RD*(PTT5L(JROF,JLEV)-RETV*PTT5(JROF,JLEV)&
         & *PGFL5(JROF,JLEV,YQ%MP5L))/ZR5(JROF,JLEV)  
        ZTT5M(JROF,JLEV)=RD*(PTT5M(JROF,JLEV)-RETV*PTT5(JROF,JLEV)&
         & *PGFL5(JROF,JLEV,YQ%MP5M))/ZR5(JROF,JLEV)  
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZTT5L(JROF,JLEV)=RD*PTT5L(JROF,JLEV)/ZR5(JROF,JLEV)
        ZTT5M(JROF,JLEV)=RD*PTT5M(JROF,JLEV)/ZR5(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTT5L(JROF,JLEV)=PTT5L(JROF,JLEV)
      ZTT5M(JROF,JLEV)=PTT5M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZSIT (JROF,JLEV)=0.0_JPRB
    ZSIT (JROF,JLEV)= ZSIT (JROF,JLEV)-ZBDT*PDT*0.5_JPRB*PTSIC(JROF,JLEV)
    PTSIC(JROF,JLEV)= 0.0_JPRB
    ZSIDM(JROF,JLEV)=0.0_JPRB
    ZSIDM(JROF,JLEV)= ZSIDM(JROF,JLEV)-ZBDT*PDT*0.5_JPRB*PVSIC(JROF,JLEV)
    PVSIC(JROF,JLEV)= 0.0_JPRB
    ZSIDL(JROF,JLEV)=0.0_JPRB
    ZSIDL(JROF,JLEV)= ZSIDL(JROF,JLEV)-ZBDT*PDT*0.5_JPRB*PUSIC(JROF,JLEV)
    PUSIC(JROF,JLEV)= 0.0_JPRB
  ENDDO
ENDDO

IF (LIMPF) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-2.0_JPRB*PRCORI(JROF)*ZSIDM(JROF,JLEV)
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+2.0_JPRB*PRCORI(JROF)*ZSIDL(JROF,JLEV)
      PUT9(JROF,JLEV)=PUT9(JROF,JLEV)+PRCORI(JROF)*ZSIDM(JROF,JLEV)
      PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-PRCORI(JROF)*ZSIDL(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IPROFS=KPROF-KSTART+1
CALL SIGAMAD(NPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)
CALL SIGAMAD(NPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
CALL SITNUAD(NPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)

DO JROF=KSTART,KPROF
  PSPT9M (JROF)=PSPT9M (JROF)+ZSISPM(JROF)
  PSPT0M  (JROF)=PSPT0M  (JROF)-2*ZSISPM(JROF)
  ZSISPM(JROF)=0.0_JPRB
  PSPT9L (JROF)=PSPT9L (JROF)+ZSISPL(JROF)
  PSPT0L  (JROF)=PSPT0L  (JROF)-2*ZSISPL(JROF)
  ZSISPL(JROF)=0.0_JPRB
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PTT9M(JROF,JLEV)=PTT9M(JROF,JLEV)   +ZSITM(JROF,JLEV)
    PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV) -2*ZSITM(JROF,JLEV)
!    ZSITM(JROF,JLEV)=_ZERO_
    PTT9L(JROF,JLEV)=PTT9L(JROF,JLEV)   +ZSITL(JROF,JLEV)
    PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV) -2*ZSITL(JROF,JLEV)
!    ZSITL(JROF,JLEV)=_ZERO_
    IF (LSIDG) THEN
      PDIVT9(JROF,JLEV)=PDIVT9(JROF,JLEV)+  ZSID(JROF,JLEV)
      PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)-2*ZSID(JROF,JLEV)
    ELSE
      PDIVT9(JROF,JLEV)=PDIVT9(JROF,JLEV)&
       & +RSTRET*RSTRET/(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)  
      PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)&
       & -2*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)  
    ENDIF
!    ZSID(JROF,JLEV)= _ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       4.    HORIZONTAL ADVECTION.
!              ---------------------

! * T,V,U,GFL:

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)=PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)&
         & -PDT* PUT5(JROF,JLEV) * PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
        PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)&
         & -PDT* PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5L)*PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
        PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)=PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)&
         & -PDT* PVT5(JROF,JLEV) * PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
        PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)&
         & -PDT* PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5M)*PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    ZTT0L(JROF,JLEV)=ZTT0L(JROF,JLEV)-PDT* PUT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)-PDT* ZTT5L(JROF,JLEV) *PTT1(JROF,JLEV)
    ZTT0M(JROF,JLEV)=ZTT0M(JROF,JLEV)-PDT* PVT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)-PDT* ZTT5M(JROF,JLEV) *PTT1(JROF,JLEV)

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)- PDT* PDIVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)&
     & - PDT* PVT5(JROF,JLEV) *PVT1(JROF,JLEV)  
    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)- PDT* PRCORI(JROF     ) *PVT1(JROF,JLEV)
    PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)&
     & - PDT* PUT5(JROF,JLEV) *PVT1(JROF,JLEV)  
    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)- PDT* PVT5L (JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)&
     & + PDT* PVT5(JROF,JLEV) *PVT1(JROF,JLEV)  
    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+ PDT* PUT5L (JROF,JLEV) *PVT1(JROF,JLEV)
    PKENE (JROF,JLEV)=PKENE (JROF,JLEV)&
     & - PDT*PRATATH(JROF)*PVT1(JROF,JLEV)&
     & + PDT*PRATATX(JROF)*PUT1(JROF,JLEV)  

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     & + PDT* (PVORT5(JROF,JLEV)+PRCORI(JROF)) *PUT1(JROF,JLEV)  
    PVORT0(JROF,JLEV)=PVORT0(JROF,JLEV)&
     & + PDT* PVT5(JROF,JLEV) *PUT1(JROF,JLEV)  
    PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)&
     & - PDT* PVT5(JROF,JLEV) *PUT1(JROF,JLEV)  
    PVT0  (JROF,JLEV)=PVT0  (JROF,JLEV)&
     & - PDT* PVT5L(JROF,JLEV) *PUT1(JROF,JLEV)  
    PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)&
     & - PDT* PUT5(JROF,JLEV) *PUT1(JROF,JLEV)  
    PUT0  (JROF,JLEV)=PUT0  (JROF,JLEV)&
     & - PDT* PUT5L(JROF,JLEV) *PUT1(JROF,JLEV)  

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! *  Convert gradients of 'TV' to gradients of T if necessary.
!    If no gradient of Q approximate (for EUL NMI - still needed??)

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    IF (YQ%LCDERS) THEN
      IF (.NOT. LDRY_ECMWF) THEN
        DO JROF=KSTART,KPROF
          ZR0(JROF,JLEV)=ZR0(JROF,JLEV)-RD*(PTT5L(JROF,JLEV)-RETV&
           & *PTT5(JROF,JLEV)*PGFL5(JROF,JLEV,YQ%MP5L))*ZTT0L(JROF,JLEV)&
           & /(ZR5(JROF,JLEV)*ZR5(JROF,JLEV))
          ZR0(JROF,JLEV)=ZR0(JROF,JLEV)-RD*(PTT5M(JROF,JLEV)-RETV&
           & *PTT5(JROF,JLEV)*PGFL5(JROF,JLEV,YQ%MP5M))*ZTT0M(JROF,JLEV)&
           & /(ZR5(JROF,JLEV)*ZR5(JROF,JLEV))
        ENDDO
      ENDIF
      DO JROF=KSTART,KPROF
        PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)+RD*ZTT0L(JROF,JLEV)/ZR5(JROF,JLEV)
        PGFL(JROF,JLEV,YQ%MPL)=PGFL(JROF,JLEV,YQ%MPL)&
         & -RD*RETV*PTT5(JROF,JLEV)*ZTT0L(JROF,JLEV)/ZR5(JROF,JLEV)  
        PTT0(JROF,JLEV)=PTT0(JROF,JLEV)-RD*RETV*PGFL5(JROF,JLEV,YQ%MP5L)&
         & *ZTT0L(JROF,JLEV)/ZR5(JROF,JLEV)  
        PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)+RD*ZTT0M(JROF,JLEV)/ZR5(JROF,JLEV)
        PGFL(JROF,JLEV,YQ%MPM)=PGFL(JROF,JLEV,YQ%MPM)&
         & -RD*RETV*PTT5(JROF,JLEV)*ZTT0M(JROF,JLEV)/ZR5(JROF,JLEV)  
        PTT0(JROF,JLEV)=PTT0(JROF,JLEV)-RD*RETV*PGFL5(JROF,JLEV,YQ%MP5M)&
         & *ZTT0M(JROF,JLEV)/ZR5(JROF,JLEV)  
      ENDDO
    ELSE
      IF (.NOT. LDRY_ECMWF) THEN
        DO JROF=KSTART,KPROF
          ZR0(JROF,JLEV)=ZR0(JROF,JLEV)-RD*PTT5L(JROF,JLEV)&
           & *ZTT0L(JROF,JLEV)/(ZR5(JROF,JLEV)*ZR5(JROF,JLEV))
          ZR0(JROF,JLEV)=ZR0(JROF,JLEV)-RD*PTT5M(JROF,JLEV)&
           & *ZTT0M(JROF,JLEV)/(ZR5(JROF,JLEV)*ZR5(JROF,JLEV))
        ENDDO
      ENDIF
      DO JROF=KSTART,KPROF
        PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)+RD*ZTT0L(JROF,JLEV)/ZR5(JROF,JLEV)
        PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)+RD*ZTT0M(JROF,JLEV)/ZR5(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
  IF (.NOT. LDRY_ECMWF) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFL(JROF,JLEV,YQ%MP)=PGFL(JROF,JLEV,YQ%MP)+(RV-RD)*ZR0(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)+ZTT0L(JROF,JLEV)
      PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)+ZTT0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * GFL,T,V,U:
!   Bottom layer.
!   The vertical advection at bottom level is not yet modified when NDPSI=1,
!   since Physics outputs are needed.

! * GFL,T,V,U:
!   Layers 1 to nflevg-1.

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=NFLEVG-1,1,-1
      DO JROF=KSTART,KPROF
        ZED5=PDT*0.5_JPRB*PEVEL5(JROF,JLEV)
        ZED=0.0_JPRB

        PGFL(JROF,JLEV,YGFLC(JGFL)%MP )=PGFL(JROF,JLEV,YGFLC(JGFL)%MP )&
         & +ZED5*PRDELP5(JROF,JLEV+1)     *PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)  
        PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP)=PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP)&
         & -ZED5*PRDELP5(JROF,JLEV+1)     *PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)  
        ZED=ZED &
         & +(PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *PRDELP5(JROF,JLEV+1)          *PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)  
        PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
         & +(PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *ZED5                          *PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)  

        PGFL(JROF,JLEV,YGFLC(JGFL)%MP )=PGFL(JROF,JLEV,YGFLC(JGFL)%MP )&
         & +ZED5*PRDELP5(JROF,JLEV  )     *PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
        PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP)=PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP)&
         & -ZED5*PRDELP5(JROF,JLEV  )     *PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
        ZED=ZED &
         & +(PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *PRDELP5(JROF,JLEV  )          *PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
        PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
         & +(PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *ZED5                          *PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  

        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PDT*0.5_JPRB*ZED

      ENDDO
    ENDDO
  ENDIF
ENDDO

DO JLEV=NFLEVG-1,1,-1
  DO JROF=KSTART,KPROF
    ZED5=PDT*0.5_JPRB*PEVEL5(JROF,JLEV)
    ZED=0.0_JPRB

    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     & +ZED5*PRDELP5(JROF,JLEV+1)     *PTT1(JROF,JLEV+1)  
    PTT0(JROF,JLEV+1)=PTT0(JROF,JLEV+1)&
     & -ZED5*PRDELP5(JROF,JLEV+1)     *PTT1(JROF,JLEV+1)  
    ZED=ZED &
     & +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *PRDELP5(JROF,JLEV+1)          *PTT1(JROF,JLEV+1)  
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     & +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED5                          *PTT1(JROF,JLEV+1)  

    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     & +ZED5*PRDELP5(JROF,JLEV  )     *PTT1(JROF,JLEV  )  
    PTT0(JROF,JLEV+1)=PTT0(JROF,JLEV+1)&
     & -ZED5*PRDELP5(JROF,JLEV  )     *PTT1(JROF,JLEV  )  
    ZED=ZED &
     & +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *PRDELP5(JROF,JLEV  )          *PTT1(JROF,JLEV  )  
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     & +(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED5                          *PTT1(JROF,JLEV  )  

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     & +ZED5*PRDELP5(JROF,JLEV+1)     *PVT1(JROF,JLEV+1)  
    PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)&
     & -ZED5*PRDELP5(JROF,JLEV+1)     *PVT1(JROF,JLEV+1)  
    ZED=ZED &
     & +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *PRDELP5(JROF,JLEV+1)          *PVT1(JROF,JLEV+1)  
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     & +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED5                          *PVT1(JROF,JLEV+1)  

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     & +ZED5*PRDELP5(JROF,JLEV  )     *PVT1(JROF,JLEV  )  
    PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)&
     & -ZED5*PRDELP5(JROF,JLEV  )     *PVT1(JROF,JLEV  )  
    ZED=ZED &
     & +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *PRDELP5(JROF,JLEV  )          *PVT1(JROF,JLEV  )  
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     & +(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED5                          *PVT1(JROF,JLEV  )  

    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)&
     & +ZED5*PRDELP5(JROF,JLEV+1)     *PUT1(JROF,JLEV+1)  
    PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)&
     & -ZED5*PRDELP5(JROF,JLEV+1)     *PUT1(JROF,JLEV+1)  
    ZED=ZED &
     & +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *PRDELP5(JROF,JLEV+1)          *PUT1(JROF,JLEV+1)  
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     & +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED5                          *PUT1(JROF,JLEV+1)  

    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)&
     & +ZED5*PRDELP5(JROF,JLEV  )     *PUT1(JROF,JLEV  )  
    PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)&
     & -ZED5*PRDELP5(JROF,JLEV  )     *PUT1(JROF,JLEV  )  
    ZED=ZED &
     & +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *PRDELP5(JROF,JLEV  )          *PUT1(JROF,JLEV  )  
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     & +(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED5                          *PUT1(JROF,JLEV  )  

    PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PDT*0.5_JPRB*ZED

  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPEULDYNAD',1,ZHOOK_HANDLE)
END SUBROUTINE CPEULDYNAD

