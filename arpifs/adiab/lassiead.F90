SUBROUTINE LASSIEAD(KPROMA,KSTART,KPROF,KFLEV,&
 & LDTWOTL,LDSPRT,LDIMPF,PRD,PRV,&
 & PUT0,PVT0,PDIVT0,PQT0,&
 & PTT0L,PTT0M,PSPT0L,PSPT0M,&
 & PDIVT5,PQT5,PRCORI,&
 & PSDIV0,PTOD0,PGAGT0L,PGAGT0M,&
 & PSDIV5,PTOD5 )  

#ifdef DOC
!**** *LASSIEAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of linear terms used in the semi-implicit scheme. 

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme:
!        Nabla(Gamma*T+Mu*Pi), (Tau*D) and (Nu*D).

!**   Interface.
!     ----------
!        *CALL* *LASSIEAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          LDTWOTL  - .T./.F.: two-time/three-time level semi-lag. scheme.
!              *** N.B. ADJOINT ONLY CODED FOR TWO-TIME-LEVEL SCHEME ***
!          LDSPRT   - .T./.F.: RT / T in spectral space.
!          LDIMPF   - .T./.F.: Coriolis term/no Coriolis term in the SI scheme.
!          PDIVT5   - divergence at t.   (trajectory)
!          PQT5     - humidity at t.     (trajectory)
!          PSDIV0   - semi-implicit term at time t for continuity equation
!                     (Nu*D).
!          PTOD0    - semi-implicit term at time t for temperature equation
!                     (Tau*D).
!          PGAGT0L  - semi-implicit term at time t for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT0M  - semi-implicit term at time t for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)).
!          PRCORI   - Coriolis parameter 2.OMEGA .

!        OUTPUT:
!          PSDIV5   - semi-implicit term at time t for continuity equation
!                     (Nu*D).  (trajectory)
!          PTOD5    - semi-implicit term at time t for temperature equation
!                     (Tau*D). (trajectory)

!        INPUT/OUTPUT:
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PDIVT0   - divergence at t.
!          PQT0     - humidity at t.
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPT0M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           Calls SITNU, SIGAM
!           Called by LACDYNAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 99/10/04
!      Modified 01-01-23 by C. Temperton: case LSPRT=.T. corrected.
!     Modified by A. Untch 2000-12 : Vertical finite element scheme
!     Modified 02-01-22 by C. Temperton: case LSPRT=.T. 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     M.Jidane 09-04-2006 : Compute R with q variables under key
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDYN    ,ONLY : LDRY_ECMWF

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSPRT 
LOGICAL           ,INTENT(IN)    :: LDIMPF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSDIV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSDIV5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD5(KPROMA,KFLEV) 
!     INPUT:
!     OUTPUT:
!     INPUT/OUTPUT:
REAL(KIND=JPRB) :: ZR0  (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZR5  (KPROMA,KFLEV)
INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "sigamad.intfb.h"
#include "sitnu.intfb.h"
#include "sitnuad.intfb.h"

IF (LHOOK) CALL DR_HOOK('LASSIEAD',0,ZHOOK_HANDLE)
IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LASSIEAD: CALLED WITH LTWOTL=.F.')
ENDIF

IPROFS=KPROF-KSTART+1

!     * Add semi-implicit Coriolis terms to Nabla(Gamma*T+Mu*Pi)
!       if required (LDIMPF=.T.).

IF (LDIMPF) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PRCORI(JROF)*PGAGT0M(JROF,JLEV)
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)-PRCORI(JROF)*PGAGT0L(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     * Modify (Tau*D) if (LDSPRT=.T.) in temperature equation to compensate
!       for later multiplication by R/Rd:

IF (LDSPRT) THEN
  CALL SITNU(KPROMA,1,PDIVT5(KSTART,1),PTOD5(KSTART,1),PSDIV5(KSTART),IPROFS)
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZR5(JROF,JLEV)=PRD+(PRV-PRD)*PQT5(JROF,JLEV)
      IF (.NOT. LDRY_ECMWF) ZR0(JROF,JLEV)=-PRD*PTOD5(JROF,JLEV)*PTOD0(JROF,JLEV)&
         & /(ZR5(JROF,JLEV)**2)  
      PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR5(JROF,JLEV)
      IF (.NOT. LDRY_ECMWF) PQT0(JROF,JLEV)=PQT0(JROF,JLEV)+(PRV-PRD)*ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Perturbation
!   - Computation of Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).
CALL SIGAMAD(KPROMA,1,PGAGT0L(KSTART,1),PTT0L(KSTART,1),PSPT0L(KSTART),IPROFS)
CALL SIGAMAD(KPROMA,1,PGAGT0M(KSTART,1),PTT0M(KSTART,1),PSPT0M(KSTART),IPROFS)
!  - Computation of Nu*D (SI term for continuity equation)
!     and Tau*D (SI term for temperature equation).
CALL SITNUAD(KPROMA,1,PDIVT0(KSTART,1),PTOD0(KSTART,1),PSDIV0(KSTART),IPROFS)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LASSIEAD',1,ZHOOK_HANDLE)
END SUBROUTINE LASSIEAD

