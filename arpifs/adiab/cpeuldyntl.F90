SUBROUTINE CPEULDYNTL(CDCONF,&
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


!**** *CPEULDYNTL* - tangent linear dynamic grid point calculations for Eulerian model.

!     Purpose.
!     --------
!     Tangent Linear Dynamic computations in grid-point space for Eulerian model.

!     The following options present in the direct code are not yet coded in TL:
!     - LRUBC=T and NDPSFI=1. 
!     - LNHDYN=T.
!     - LPC_FULL=T.
!     - LVERTFE=T.

!**   Interface.
!     ----------
!        *CALL* *CPEULDYNTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT (OTHER THAN "...5" VARIABLES):
!          CDCONF  - "stepo" configuration for grid-point calculations.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.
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

!        INPUT/OUTPUT:
!          PUT1    - t+dt term for the U-wind equation.
!                    (as input contains the non lagged physics).
!          PVT1    - t+dt term for the V-wind equation.
!                    (as input contains the non lagged physics).
!          PTT1    - t+dt term for the temperature equation.
!                    (as input contains the non lagged physics).
!          PSPT1   - t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).
!          PGFLT1  - t+dt term for the GFL equations. 
!                    (as input contains the non lagged physics).

!        OUTPUT:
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
!      -- name = CPDYNTL --
!        Original : 90-03-22
!        Modified : 91-11-01 F Rabier (U V Formulation)
!        Modified : 92-07-08 V.Ducrocq (introduction of a new curvature term
!         in the U equation and KGL1 KGL2 PRATATX in the call)
!        Modified : MARCH 1994 by K. YESSAD: semi-implicit scheme with
!                   not reduced divergence.
!        Modified : 96-02-02 L.Isaksen Message Passing option added
!        Modified : 98-01-08 E. Holm (Ozone included)
!        Modified 99-09-17 by C. Temperton : add LIMPF option
!        Modified 99-11-15 by K. YESSAD:
!         - replace "psdiv" by "psdvbc" already containing the "lrubc"
!           and "delta m=1" contribution for term (ETADOT DP/DETA).
!         - some cleaning (comments, put dummy arguments in a more logical way,
!           remove useless dummy arguments).
!        Modified 01-01-17 by C. Temperton : add LSPRT option
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      -- name = CPEULDYNTL --
!        K.Yessad     : 20-03-2006: update according to the direct code
!          routine CPEULDYN and rename it into CPEULDYNTL. 
!        M.Jidane  08-04-2006 : Reintro of R dep. on q variables under key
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(NPROMA) 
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
#include "sigam.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPEULDYNTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPEULDYNTL') CALL ABOR1('CPEULDYNTL: BAD NUMBER OF ARGUMENTS!')

IF (NDPSFI == 1) THEN
  CALL ABOR1(' CPEULDYNTL: NDPSFI=1 not yet coded in EUL TL model')
ENDIF
IF (LRUBC) THEN
  CALL ABOR1(' CPEULDYNTL: LRUBC=T not yet coded in EUL TL model')
ENDIF
IF (LNHDYN) THEN
  CALL ABOR1(' CPEULDYNTL: LNHDYN=T not yet coded in EUL TL model')
ENDIF
IF (LPC_FULL) THEN
  CALL ABOR1(' CPEULDYNTL: LPC_FULL=T not yet coded in EUL TL model')
ENDIF
IF (LVERTFE) THEN
  CALL ABOR1(' CPEULDYNTL: LVERTFE=T not yet coded in EUL TL model')
ENDIF

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,GFL
!   Layers 1 to nflevg-1.

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
    ZED5=PDT*0.5_JPRB*PEVEL5(JROF,JLEV)

    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  )+&
     & (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  )+&
     & (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  
    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1)+&
     & (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED *PRDELP5(JROF,JLEV+1)+&
     & (PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     & *ZED5*PRDELP (JROF,JLEV+1)  

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  )+&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  )+&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  
    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1)+&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED *PRDELP5(JROF,JLEV+1)+&
     & (PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     & *ZED5*PRDELP (JROF,JLEV+1)  

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV  )+&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED*PRDELP5(JROF,JLEV  )+&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED5*PRDELP(JROF,JLEV  )  
    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     & *ZED5*PRDELP5(JROF,JLEV+1)+&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED *PRDELP5(JROF,JLEV+1)+&
     & (PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     & *ZED5*PRDELP (JROF,JLEV+1)  

  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG-1
      DO JROF=KSTART,KPROF
        ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
        ZED5=PDT*0.5_JPRB*PEVEL5(JROF,JLEV)
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1 )=PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP )-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED5*PRDELP5(JROF,JLEV  )+&
         & (PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *ZED*PRDELP5(JROF,JLEV  )+&
         & (PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5)-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *ZED5*PRDELP(JROF,JLEV  )  
        PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)=PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)+&
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP  )-PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
         & *ZED5*PRDELP5(JROF,JLEV+1)+&
         & (PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5 )-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *ZED *PRDELP5(JROF,JLEV+1)+&
         & (PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5 )-PGFL5(JROF,JLEV+1,YGFLC(JGFL)%MP5))&
         & *ZED5*PRDELP (JROF,JLEV+1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO
  
! * U,V,T,GFL:
!   Bottom layer.
!   The vertical advection at bottom level is not yet modified when NDPSI=1,
!   since Physics outputs are needed.

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! *  Convert gradients of 'TV' to gradients of T if necessary.
!    If no gradient of Q approximate (for EUL NMI - still needed??)

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZR5(JROF,JLEV)=RD+(RV-RD)*PGFL5(JROF,JLEV,YQ%MP5)
    ENDDO
    IF (.NOT. LDRY_ECMWF) THEN
      DO JROF=KSTART,KPROF
        ZR0(JROF,JLEV)=(RV-RD)*PGFL(JROF,JLEV,YQ%MP)
      ENDDO
    ENDIF
  ENDDO
  DO JLEV=1,NFLEVG
    IF (YQ%LCDERS) THEN
      DO JROF=KSTART,KPROF
        ZTT5L(JROF,JLEV)=RD*(PTT5L(JROF,JLEV)-RETV*PTT5(JROF,JLEV)&
         & *PGFL5(JROF,JLEV,YQ%MP5L))/ZR5(JROF,JLEV)  
        ZTT5M(JROF,JLEV)=RD*(PTT5M(JROF,JLEV)-RETV*PTT5(JROF,JLEV)&
         & *PGFL5(JROF,JLEV,YQ%MP5M))/ZR5(JROF,JLEV)  
        ZTT0L(JROF,JLEV)=RD*( &
         & +((PTT0L(JROF,JLEV)-RETV*(PTT5(JROF,JLEV)*PGFL(JROF,JLEV,YQ%MPL)&
         & +PTT0(JROF,JLEV)*PGFL5(JROF,JLEV,YQ%MP5L)))/ZR5(JROF,JLEV)))  
        ZTT0M(JROF,JLEV)=RD*( &
         & +((PTT0M(JROF,JLEV)-RETV*(PTT5(JROF,JLEV)*PGFL(JROF,JLEV,YQ%MPM)&
         & +PTT0(JROF,JLEV)*PGFL5(JROF,JLEV,YQ%MP5M)))/ZR5(JROF,JLEV)))  
      ENDDO
      IF (.NOT. LDRY_ECMWF) THEN
        DO JROF=KSTART,KPROF
          ZTT0L(JROF,JLEV)=ZTT0L(JROF,JLEV)&
            & +RD*(-(PTT5L(JROF,JLEV)-RETV*PTT5(JROF,JLEV)&
            & *PGFL5(JROF,JLEV,YQ%MP5L))*ZR0(JROF,JLEV)&
            & /(ZR5(JROF,JLEV)*ZR5(JROF,JLEV)))
          ZTT0M(JROF,JLEV)=ZTT0M(JROF,JLEV)&
            & +RD*(-(PTT5M(JROF,JLEV)-RETV*PTT5(JROF,JLEV)&
            & *PGFL5(JROF,JLEV,YQ%MP5M))*ZR0(JROF,JLEV)&
            & /(ZR5(JROF,JLEV)*ZR5(JROF,JLEV)))
        ENDDO
      ENDIF
    ELSE
      DO JROF=KSTART,KPROF
        ZTT5L(JROF,JLEV)=RD*PTT5L(JROF,JLEV)/ZR5(JROF,JLEV)
        ZTT5M(JROF,JLEV)=RD*PTT5M(JROF,JLEV)/ZR5(JROF,JLEV)
        ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)/ZR5(JROF,JLEV))
        ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)/ZR5(JROF,JLEV))
      ENDDO
      IF (.NOT. LDRY_ECMWF) THEN
        DO JROF=KSTART,KPROF
          ZTT0L(JROF,JLEV)=ZTT0L(JROF,JLEV)+RD*&
           & (-PTT5L(JROF,JLEV)*ZR0(JROF,JLEV)/(ZR5(JROF,JLEV)*ZR5(JROF,JLEV)))
          ZTT0M(JROF,JLEV)=ZTT0M(JROF,JLEV)+RD*&
           & (-PTT5M(JROF,JLEV)*ZR0(JROF,JLEV)/(ZR5(JROF,JLEV)*ZR5(JROF,JLEV)))
        ENDDO
      ENDIF
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTT5L(JROF,JLEV)=PTT5L(JROF,JLEV)
      ZTT5M(JROF,JLEV)=PTT5M(JROF,JLEV)
      ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
      ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.    HORIZONTAL ADVECTION.
!              ---------------------

! * U,V,T,GFL:

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
     & +PDT* ((PVORT5(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)&
     & +PVORT0(JROF,JLEV)*PVT5(JROF,JLEV)&
     & -PVT5(JROF,JLEV)*PVT0L(JROF,JLEV)&
     & -PVT0(JROF,JLEV)*PVT5L(JROF,JLEV)&
     & -PUT5(JROF,JLEV)*PUT0L(JROF,JLEV)&
     & -PUT0(JROF,JLEV)*PUT5L(JROF,JLEV)&
     & +PKENE(JROF,JLEV)*PRATATX(JROF)&
     & )  

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
     & +PDT* (-PDIVT5(JROF,JLEV)*PVT0(JROF,JLEV)&
     & -PDIVT0(JROF,JLEV)*PVT5(JROF,JLEV)&
     & -PRCORI(JROF)*PUT0(JROF,JLEV)&
     & -PUT5(JROF,JLEV)*PVT0L(JROF,JLEV)&
     & -PUT0(JROF,JLEV)*PVT5L(JROF,JLEV)&
     & +PVT5(JROF,JLEV)*PUT0L(JROF,JLEV)&
     & +PVT0(JROF,JLEV)*PUT5L(JROF,JLEV)&
     & -PKENE(JROF,JLEV)*PRATATH(JROF)&
     & )  

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     & -PDT*(ZTT0L(JROF,JLEV)*PUT5(JROF,JLEV)&
     & +ZTT5L(JROF,JLEV)*PUT0(JROF,JLEV)&
     & +ZTT0M(JROF,JLEV)*PVT5(JROF,JLEV)&
     & +ZTT5M(JROF,JLEV)*PVT0(JROF,JLEV))

  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
         & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-PDT* &
         & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*PUT5(JROF,JLEV)&
         & +PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5L)*PUT0(JROF,JLEV)&
         & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*PVT5(JROF,JLEV)&
         & +PGFL5(JROF,JLEV,YGFLC(JGFL)%MP5M)*PVT0(JROF,JLEV))  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       5.    SEMI-IMPLICIT CORRECTION.
!              -------------------------

ZBDT=0.0_JPRB
IF(CDCONF == 'A')THEN
  ZBDT=BETADT
ELSEIF(CDCONF == 'E')THEN
  ZBDT=0.0_JPRB
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    IF (LSIDG) THEN
      ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV))
    ELSE
      ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV))&
       & * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))  
    ENDIF
    ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2*PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2*PTT0M(JROF,JLEV)
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZSISPL(JROF)=PSPT9L(JROF)-2*PSPT0L(JROF)
  ZSISPM(JROF)=PSPT9M(JROF)-2*PSPT0M(JROF)
ENDDO

IPROFS=KPROF-KSTART+1
CALL SITNU(NPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
CALL SIGAM(NPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
CALL SIGAM(NPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

IF (LIMPF) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV) &
       & -PRCORI(JROF)*(PVT9(JROF,JLEV)-2.0_JPRB*PVT0(JROF,JLEV))  
      ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV) &
       & +PRCORI(JROF)*(PUT9(JROF,JLEV)-2.0_JPRB*PUT0(JROF,JLEV))  
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*0.5_JPRB
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*0.5_JPRB
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*0.5_JPRB
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*0.5_JPRB
ENDDO

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd
!   N.B. I had to simplify a bit here!

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT FOR PC SCHEME ONLY.
!              ---------------------------------

!nyc IF (LPC_FULL) THEN
!nyc   Not yet coded!
!nyc ENDIF

!     ------------------------------------------------------------------

!*       7+8.  Non linear tendency at time "t" and temporal advance.
!              -----------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PSGRTL(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PSGRTM(JROF,JLEV)
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     & +PDT*PKAP(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV)&
     & +PDT*PKAP5(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL5(JROF,JLEV)&
     & +PDT*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL(JROF,JLEV)  
  ENDDO
ENDDO

! * Rayleigh friction:
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
 & -PDT*PSDVBC (KSTART:KPROF,NFLEVG)/PRES5(KSTART:KPROF,NFLEVG)&
 & +PDT*PSDVBC5(KSTART:KPROF,NFLEVG)*PRES0(KSTART:KPROF,NFLEVG)&
 & /(PRES5(KSTART:KPROF,NFLEVG)*PRES5(KSTART:KPROF,NFLEVG))  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPEULDYNTL',1,ZHOOK_HANDLE)
END SUBROUTINE CPEULDYNTL

