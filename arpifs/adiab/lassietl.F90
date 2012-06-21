SUBROUTINE LASSIETL(KPROMA,KSTART,KPROF,KFLEV &
                 &,LDTWOTL,LDSPRT,LDIMPF &
                 &,PRD,PRV &
                 &,PUT0,PVT0,PDIVT0,PQT0 &
                 &,PTT0L,PTT0M,PSPT0L,PSPT0M &
                 &,PUT5,PVT5,PDIVT5,PQT5 &
                 &,PTT5L,PTT5M,PSPT5L,PSPT5M &
                 &,PRCORI &
                 &,PSDIV0,PTOD0,PGAGT0L,PGAGT0M &
                 &,PSDIV5,PTOD5,PGAGT5L,PGAGT5M )

#ifdef DOC
!**** *LASSIETL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of linear terms used in the semi-implicit scheme. 

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme:
!        Nabla(Gamma*T+Mu*Pi), (Tau*D) and (Nu*D).

!**   Interface.
!     ----------
!        *CALL* *LASSIETL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          LDTWOTL  - .T./.F.: two-time/three-time level semi-lag. scheme.
!                     *** N.B. T/L ONLY CODED FOR TWO-TIME-LEVEL SCHEME ***
!          LDSPRT   - .T./.F.: RT / T in spectral space.
!          LDIMPF   - .T./.F.: Coriolis term/no Coriolis term in the SI scheme.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PDIVT0   - divergence at t.
!          PQT0     - humidity at t.
!          PUT5     - U-component of the wind at t.  (trajectory)
!          PVT5     - V-component of the wind at t.  (trajectory)
!          PDIVT5   - divergence at t.   (trajectory)
!          PQT5     - humidity at t.     (trajectory)
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPT0M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PTT5L    - zonal derivative of the t temperature. (trajectory)
!          PTT5M    - meridian derivative of the t temperature. (trajectory)
!          PSPT5L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)). (trajectory)
!          PSPT5M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)). (trajectory)
!          PRCORI   - Coriolis parameter 2.OMEGA .

!        OUTPUT:
!          PSDIV0   - semi-implicit term at time t for continuity equation
!                     (Nu*D).
!          PTOD0    - semi-implicit term at time t for temperature equation
!                     (Tau*D).
!          PGAGT0L  - semi-implicit term at time t for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT0M  - semi-implicit term at time t for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)).
!          PSDIV5   - semi-implicit term at time t for continuity equation
!                     (Nu*D).  (trajectory)
!          PTOD5    - semi-implicit term at time t for temperature equation
!                     (Tau*D). (trajectory)
!          PGAGT5L  - semi-implicit term at time t for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)). (traj.)
!          PGAGT5M  - semi-implicit term at time t for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)). (traj.)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           Calls SITNU, SIGAM
!           Called by LACDYNTL.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)


!     Modifications.
!     --------------
!        Original : 99/07/20
!     Modified by A. Untch 2000-12 : Vertical finite element scheme
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY LOGICAL SCALARS
LOGICAL LDIMPF
LOGICAL LDSPRT
LOGICAL LDTWOTL

!     DUMMY REAL SCALARS
REAL_B :: PRD
REAL_B :: PRV

CHARACTER*1 CDCONF

!     INPUT:
REAL_B :: PUT0(KPROMA,KFLEV)
REAL_B :: PVT0(KPROMA,KFLEV)
REAL_B :: PDIVT0(KPROMA,KFLEV)
REAL_B :: PQT0(KPROMA,KFLEV)
REAL_B :: PUT5(KPROMA,KFLEV)
REAL_B :: PVT5(KPROMA,KFLEV)
REAL_B :: PDIVT5(KPROMA,KFLEV)
REAL_B :: PQT5(KPROMA,KFLEV)
REAL_B :: PTT0L(KPROMA,KFLEV)
REAL_B :: PTT0M(KPROMA,KFLEV)
REAL_B :: PSPT0L(KPROMA)
REAL_B :: PSPT0M(KPROMA)
REAL_B :: PTT5L(KPROMA,KFLEV)
REAL_B :: PTT5M(KPROMA,KFLEV)
REAL_B :: PSPT5L(KPROMA)
REAL_B :: PSPT5M(KPROMA)
REAL_B :: PRCORI(KPROMA)
!     OUTPUT:
REAL_B :: PSDIV0(KPROMA)
REAL_B :: PSDIV5(KPROMA)
REAL_B :: PTOD0  (KPROMA,KFLEV)
REAL_B :: PTOD5  (KPROMA,KFLEV)
REAL_B :: PGAGT0L(KPROMA,KFLEV)
REAL_B :: PGAGT0M(KPROMA,KFLEV)
REAL_B :: PGAGT5L(KPROMA,KFLEV)
REAL_B :: PGAGT5M(KPROMA,KFLEV)
!     LOCAL:
REAL_B :: ZR0  (KPROMA,KFLEV)
REAL_B :: ZR5  (KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPROFS, JLEV, JROF

IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LASSIETL: CALLED WITH LTWOTL=.F.')
ENDIF

IPROFS=KPROF-KSTART+1

! * Trajectory 
!  - Computation of Nu*D (SI term for continuity equation)
!     and Tau*D (SI term for temperature equation).
CALL SITNU(KPROMA,1,PDIVT5(KSTART,1),PTOD5(KSTART,1),PSDIV5(KSTART),IPROFS)
!   - Computation of Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).
CALL SIGAM(KPROMA,1,PGAGT5L(KSTART,1),PTT5L(KSTART,1),PSPT5L(KSTART),IPROFS)
CALL SIGAM(KPROMA,1,PGAGT5M(KSTART,1),PTT5M(KSTART,1),PSPT5M(KSTART),IPROFS)

! * Perturbation
!  - Computation of Nu*D (SI term for continuity equation)
!     and Tau*D (SI term for temperature equation).
CALL SITNU(KPROMA,1,PDIVT0(KSTART,1),PTOD0(KSTART,1),PSDIV0(KSTART),IPROFS)
!   - Computation of Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).
CALL SIGAM(KPROMA,1,PGAGT0L(KSTART,1),PTT0L(KSTART,1),PSPT0L(KSTART),IPROFS)
CALL SIGAM(KPROMA,1,PGAGT0M(KSTART,1),PTT0M(KSTART,1),PSPT0M(KSTART),IPROFS)

!     * Modify (Tau*D) if (LDSPRT=.T.) in temperature equation to compensate
!       for later multiplication by R/Rd:

IF (LDSPRT) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZR5(JROF,JLEV)=(PRV-PRD)*PQT5(JROF,JLEV)
      ZR0(JROF,JLEV)=(PRV-PRD)*PQT0(JROF,JLEV)
      PTOD0(JROF,JLEV)=PRD*(-PTOD5(JROF,JLEV)*ZR0(JROF,JLEV)&
       &/ZR5(JROF,JLEV)+PTOD0(JROF,JLEV))/ZR5(JROF,JLEV)
      PTOD5(JROF,JLEV)=PRD*PTOD5(JROF,JLEV)/ZR5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     * Add semi-implicit Coriolis terms to Nabla(Gamma*T+Mu*Pi)
!       if required (LDIMPF=.T.).

IF (LDIMPF) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PGAGT0L(JROF,JLEV)=PGAGT0L(JROF,JLEV)-PRCORI(JROF)*PVT0(JROF,JLEV)
      PGAGT0M(JROF,JLEV)=PGAGT0M(JROF,JLEV)+PRCORI(JROF)*PUT0(JROF,JLEV)
      PGAGT5L(JROF,JLEV)=PGAGT5L(JROF,JLEV)-PRCORI(JROF)*PVT5(JROF,JLEV)
      PGAGT5M(JROF,JLEV)=PGAGT5M(JROF,JLEV)+PRCORI(JROF)*PUT5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LASSIETL



