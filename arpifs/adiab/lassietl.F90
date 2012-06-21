SUBROUTINE LASSIETL(KPROMA,KSTART,KPROF,KFLEV &
                 &,LDTWOTL,LDSPRT,LDIMPF &
                 &,PRD,PRV,PRKAPPA,PSIRPRN,PSITR,PSIRPRG &
                 &,PSIDELP,PSILNPR,PSIALPH,PSIRDEL &
                 &,PUT0,PVT0,PVIDT0,PQT0 &
                 &,PTT0L,PTT0M,PSPT0L,PSPT0M &
                 &,PUT5,PVT5,PVIDT5,PQT5 &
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
!          PSIRPRN  - 1/psref (resp. 1) if surface pressure 
!                     (resp. log(surf pressure))
!                     is the prognostic variable in continuity equation.
!                     psref is a reference surface pressure for SI scheme.
!          PSITR    - reference temperature Tref for SI scheme.
!          PSIRPRG  - Ra*Tref/psref (resp. Ra*Tref) if surface pressure
!                     (resp. log(surf pressure))
!                     is the prognostic variable in continuity equation.
!          PSIDELP  - reference pressure depths on layers for SI scheme.
!          PSILNPR  - reference log(pressure) depths on layers for SI scheme.
!          PSIALPH  - reference value of coefficient alpha (used for vertical
!                     integration of continuity equation) for SI scheme.
!          PSIRDEL  - 1/PSIDELP.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PVIDT0   - divergence at t.
!          PQT0     - humidity at t.
!          PUT5     - U-component of the wind at t.  (trajectory)
!          PVT5     - V-component of the wind at t.  (trajectory)
!          PVIDT5   - divergence at t.   (trajectory)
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
!           Calls GPRCP.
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
REAL_B :: PRKAPPA
REAL_B :: PSIRPRG
REAL_B :: PSIRPRN
REAL_B :: PSITR


CHARACTER*1 CDCONF

!     INPUT:
REAL_B :: PSIDELP(KFLEV)
REAL_B :: PSILNPR(KFLEV)
REAL_B :: PSIALPH(KFLEV)
REAL_B :: PSIRDEL(KFLEV)
REAL_B :: PUT0(KPROMA,KFLEV)
REAL_B :: PVT0(KPROMA,KFLEV)
REAL_B :: PVIDT0(KPROMA,KFLEV)
REAL_B :: PQT0(KPROMA,KFLEV)
REAL_B :: PUT5(KPROMA,KFLEV)
REAL_B :: PVT5(KPROMA,KFLEV)
REAL_B :: PVIDT5(KPROMA,KFLEV)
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
REAL_B :: PSDIV0(KPROMA,0:KFLEV)
REAL_B :: PSDIV5(KPROMA,0:KFLEV)
REAL_B :: PTOD0  (KPROMA,KFLEV)
REAL_B :: PTOD5  (KPROMA,KFLEV)
REAL_B :: PGAGT0L(KPROMA,KFLEV)
REAL_B :: PGAGT0M(KPROMA,KFLEV)
REAL_B :: PGAGT5L(KPROMA,KFLEV)
REAL_B :: PGAGT5M(KPROMA,KFLEV)
!     LOCAL:
REAL_B :: ZR0  (KPROMA,KFLEV)
REAL_B :: ZR5  (KPROMA,KFLEV)
REAL_B :: ZDUM (KPROMA,KFLEV)
REAL_B :: ZSP0L(KPROMA,0:KFLEV)
REAL_B :: ZSP0M(KPROMA,0:KFLEV)
REAL_B :: ZSP5L(KPROMA,0:KFLEV)
REAL_B :: ZSP5M(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LASSIETL: CALLED WITH LTWOTL=.F.')
ENDIF

!     * Set-up to zero.

DO JROF=KSTART,KPROF
  PSDIV0(JROF,0    ) = _ZERO_
  ZSP0L (JROF,KFLEV) = _ZERO_
  ZSP0M (JROF,KFLEV) = _ZERO_
  PSDIV5(JROF,0    ) = _ZERO_
  ZSP5L (JROF,KFLEV) = _ZERO_
  ZSP5M (JROF,KFLEV) = _ZERO_
ENDDO

!     * Computation of Sum (jlev=1 to l) (Delta pbar(jlev) Div(jlev)).

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PSDIV0(JROF,JLEV) = PSDIV0(JROF,JLEV-1)+PVIDT0(JROF,JLEV)*PSIDELP(JLEV)
    PSDIV5(JROF,JLEV) = PSDIV5(JROF,JLEV-1)+PVIDT5(JROF,JLEV)*PSIDELP(JLEV)
  ENDDO
ENDDO

!     * Computation of Tau*D (SI term for temperature equation) 
!       and Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).

DO JLEV=KFLEV,1,-1
  DO JROF=KSTART,KPROF
    ZSP0L(JROF,JLEV-1)=ZSP0L(JROF,JLEV)+PRD*PTT0L(JROF,JLEV)*PSILNPR(JLEV)
    ZSP0M(JROF,JLEV-1)=ZSP0M(JROF,JLEV)+PRD*PTT0M(JROF,JLEV)*PSILNPR(JLEV)
    ZSP5L(JROF,JLEV-1)=ZSP5L(JROF,JLEV)+PRD*PTT5L(JROF,JLEV)*PSILNPR(JLEV)
    ZSP5M(JROF,JLEV-1)=ZSP5M(JROF,JLEV)+PRD*PTT5M(JROF,JLEV)*PSILNPR(JLEV)
  ENDDO
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PTOD0(JROF,JLEV)&
     &=PRKAPPA*PSITR*(PSIALPH(JLEV)*PVIDT0(JROF,JLEV)&
     &+PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV0(JROF,JLEV-1))
    PGAGT0L(JROF,JLEV)=ZSP0L(JROF,JLEV)+PSIALPH(JLEV)*PRD &
     &*PTT0L(JROF,JLEV)+PSIRPRG*PSPT0L(JROF)
    PGAGT0M(JROF,JLEV)=ZSP0M(JROF,JLEV)+PSIALPH(JLEV)*PRD &
     &*PTT0M(JROF,JLEV)+PSIRPRG*PSPT0M(JROF)
    PTOD5(JROF,JLEV)&
     &=PRKAPPA*PSITR*(PSIALPH(JLEV)*PVIDT5(JROF,JLEV)&
     &+PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV5(JROF,JLEV-1))
    PGAGT5L(JROF,JLEV)=ZSP5L(JROF,JLEV)+PSIALPH(JLEV)*PRD &
     &*PTT5L(JROF,JLEV)+PSIRPRG*PSPT5L(JROF)
    PGAGT5M(JROF,JLEV)=ZSP5M(JROF,JLEV)+PSIALPH(JLEV)*PRD &
     &*PTT5M(JROF,JLEV)+PSIRPRG*PSPT5M(JROF)
  ENDDO
ENDDO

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

!     * Computation of Nu*D (SI term for continuity equation).

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PSDIV0(JROF,JLEV) = PSDIV0(JROF,JLEV)*PSIRPRN
    PSDIV5(JROF,JLEV) = PSDIV5(JROF,JLEV)*PSIRPRN
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LASSIETL



