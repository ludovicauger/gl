SUBROUTINE LASSIE(KPROMA,KSTART,KPROF,KFLEV &
 &,LDTWOTL,LDSPRT,LDIMPF,PRD &
 &,PUT0,PVT0,PDIVT0,PQT0,PLT0,PIT0 &
 &,PUT9,PVT9,PDIVT9,PQT9,PLT9,PIT9 &
 &,PTT0L,PTT0M,PSPT0L,PSPT0M &
 &,PTT9L,PTT9M,PSPT9L,PSPT9M &
 &,PRCORI &
 &,PSDIV0,PSDIV9,PTOD0,PTOD9 &
 &,PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M &
 &)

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
!          PQT0     - humidity at t.
!          PLT0     - cloud liquid water at t.
!          PIT0     - cloud ice at t.
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
!          PDIVT9   - divergence at t-dt.
!          PQT9     - humidity at t-dt.
!          PLT9     - liquid water at t-dt.
!          PIT9     - ice at t-dt.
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
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KFLEV
LOGICAL,INTENT(IN)   :: LDTWOTL
LOGICAL,INTENT(IN)   :: LDSPRT
LOGICAL,INTENT(IN)   :: LDIMPF
REAL_B,INTENT(IN)    :: PRD
REAL_B,INTENT(IN)    :: PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PQT0(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PLT0(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PIT0(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PUT9(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PVT9(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PDIVT9(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PQT9(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PLT9(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PIT9(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PTT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PTT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PSPT0L(KPROMA)
REAL_B,INTENT(IN)    :: PSPT0M(KPROMA)
REAL_B,INTENT(IN)    :: PTT9L(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PTT9M(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PSPT9L(KPROMA)
REAL_B,INTENT(IN)    :: PSPT9M(KPROMA)
REAL_B,INTENT(IN)    :: PRCORI(KPROMA)
! * OUTPUT:
REAL_B,INTENT(OUT)   :: PSDIV0(KPROMA)
REAL_B,INTENT(OUT)   :: PSDIV9(KPROMA)
REAL_B,INTENT(OUT)   :: PTOD0  (KPROMA,KFLEV)
REAL_B,INTENT(OUT)   :: PTOD9  (KPROMA,KFLEV)
REAL_B,INTENT(OUT)   :: PGAGT0L(KPROMA,KFLEV)
REAL_B,INTENT(OUT)   :: PGAGT0M(KPROMA,KFLEV)
REAL_B,INTENT(OUT)   :: PGAGT9L(KPROMA,KFLEV)
REAL_B,INTENT(OUT)   :: PGAGT9M(KPROMA,KFLEV)

! * LOCAL REAL ARRAYS:
REAL_B :: ZCP9 (KPROMA,KFLEV)
REAL_B :: ZR9  (KPROMA,KFLEV)
REAL_B :: ZKAP9(KPROMA,KFLEV)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IPROFS, JLEV, JROF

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
    CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT0,PIT0,PLT0,ZCP9,ZR9,ZKAP9)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT9,PIT9,PLT9,ZCP9,ZR9,ZKAP9)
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

RETURN
END SUBROUTINE LASSIE

