SUBROUTINE LASSIE(KPROMA,KSTART,KPROF,KFLEV,&
 & LDTWOTL,LDSPRT,LDIMPF,PRD,&
 & PUT0,PVT0,PDIVT0,PGFL,&
 & PUT9,PVT9,PDIVT9,&
 & PTT0L,PTT0M,PSPT0L,PSPT0M,&
 & PTT9L,PTT9M,PSPT9L,PSPT9M,&
 & PRCORI,&
 & PSDIV0,PSDIV9,PTOD0,PTOD9,&
 & PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M &
 & )  

#ifdef DOC
!**** *LASSIE*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme:
!        Nabla(Gamma*T+Mu*Pi), (Tau*D) and (Nu*D).

!**   Interface.
!     ----------
!        *CALL* *LASSIE(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          LDTWOTL  - .T./.F.: two-time/three-time level semi-lag. scheme.
!          LDSPRT   - .T./.F.: RT / T in spectral space.
!          LDIMPF   - .T./.F.: Coriolis term/no Coriolis term in the SI scheme.
!          PRD      - dry air constant.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PDIVT0   - divergence at t.
!          PGFL     - unified_treatment grid-point fields
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
!          PDIVT9   - divergence at t-dt.
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPT0M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PTT9L    - zonal derivative of the t-dt temperature.
!          PTT9M    - meridian derivative of the t-dt temperature.
!          PSPT9L   - zonal derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M   - meridian derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PRCORI   - Coriolis parameter 2.OMEGA .

!        OUTPUT:
!          PSDIV0   - semi-implicit term at time t for continuity equation
!                     (Nu*D).
!          PSDIV9   - semi-implicit term at time t-dt for continuity equation
!                     (Nu*D).
!          PTOD0    - semi-implicit term at time t for temperature equation
!                     (Tau*D).
!          PTOD9    - semi-implicit term at time t-dt for temperature equation
!                     (Tau*D).
!          PGAGT0L  - semi-implicit term at time t for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT0M  - semi-implicit term at time t for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT9L  - semi-implicit term at time t-dt for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT9M  - semi-implicit term at time t-dt for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           Calls GPRCP, SITNU, SIGAM.
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after part 3.1 of LACDYN.
!        Loops have been recoded according to F90 norms.

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        Modified NOV 1999 by K. YESSAD:
!         - rewrite according the Eulerian code using SITNU and SIGAM.
!         - additional cleaning.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 04-02-06: Y. Seity : new arguments to GPRCP (rain, snow and graupel)
!        M.Hamrud  15-Jan-2006  Revised GPRCP
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL  ,ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSPRT 
LOGICAL           ,INTENT(IN)    :: LDIMPF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT9M(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR9  (KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gprcp.intfb.h"
#include "sigam.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASSIE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IPROFS=KPROF-KSTART+1

! * Variables at time 0 (SL3TL and SL2TL).

!   - Computation of Nu*D (SI term for continuity equation)
!     and Tau*D (SI term for temperature equation).
CALL SITNU(KPROMA,1,PDIVT0(KSTART,1),PTOD0(KSTART,1),PSDIV0(KSTART),IPROFS)
!   - Computation of Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).
CALL SIGAM(KPROMA,1,PGAGT0L(KSTART,1),PTT0L(KSTART,1),PSPT0L(KSTART),IPROFS)
CALL SIGAM(KPROMA,1,PGAGT0M(KSTART,1),PTT0M(KSTART,1),PSPT0M(KSTART),IPROFS)

! * Variables at time 9 (SL3TL only).

IF (.NOT.LDTWOTL) THEN
!   - Computation of Nu*D (SI term for continuity equation)
!     and Tau*D (SI term for temperature equation).
  CALL SITNU(KPROMA,1,PDIVT9(KSTART,1),PTOD9(KSTART,1),PSDIV9(KSTART),IPROFS)
!   - Computation of Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).
  CALL SIGAM(KPROMA,1,PGAGT9L(KSTART,1),PTT9L(KSTART,1),PSPT9L(KSTART),IPROFS)
  CALL SIGAM(KPROMA,1,PGAGT9M(KSTART,1),PTT9M(KSTART,1),PSPT9M(KSTART),IPROFS)
ENDIF

! * For "spectral RT" option, adjust semi-implicit term (Tau*D) in
!   T-equation to compensate for later multiplication by R/Rd

IF (LDSPRT) THEN
  IF (LDTWOTL) THEN
    ! remark for lpc_full:
    !  predictor: treatment of "t" data.
    !  corrector: treatment of provisional "t+dt" data.
    ! So in this case this is always the Y[X]%MP data which are used.
    CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PGFL=PGFL,PR=ZR9)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PGFL=PGFL,KGFLTYP=9,PR=ZR9)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
        PTOD9(JROF,JLEV)=PRD*PTOD9(JROF,JLEV)/ZR9(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF

! * Add semi-implicit Coriolis terms to Nabla(Gamma*T+Mu*Pi)
!   if required (LDIMPF=.T.).

IF (LDIMPF) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PGAGT0L(JROF,JLEV)=PGAGT0L(JROF,JLEV)-PRCORI(JROF)*PVT0(JROF,JLEV)
      PGAGT0M(JROF,JLEV)=PGAGT0M(JROF,JLEV)+PRCORI(JROF)*PUT0(JROF,JLEV)
      IF (.NOT.LDTWOTL) THEN
        PGAGT9L(JROF,JLEV)=PGAGT9L(JROF,JLEV)-PRCORI(JROF)*PVT9(JROF,JLEV)
        PGAGT9M(JROF,JLEV)=PGAGT9M(JROF,JLEV)+PRCORI(JROF)*PUT9(JROF,JLEV)
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASSIE',1,ZHOOK_HANDLE)
END SUBROUTINE LASSIE

