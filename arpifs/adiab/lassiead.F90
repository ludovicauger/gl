SUBROUTINE LASSIEAD(KPROMA,KSTART,KPROF,KFLEV &
                 &,LDTWOTL,LDSPRT,LDIMPF &
                 &,PRD,PRV,PRKAPPA,PSIRPRN,PSITR,PSIRPRG &
                 &,PSIDELP,PSILNPR,PSIALPH,PSIRDEL &
                 &,PUT0,PVT0,PVIDT0,PQT0 &
                 &,PTT0L,PTT0M,PSPT0L,PSPT0M &
                 &,PVIDT5,PQT5,PRCORI &
                 &,PSDIV0,PTOD0,PGAGT0L,PGAGT0M &
                 &,PSDIV5,PTOD5 )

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
!          PVIDT5   - divergence at t.   (trajectory)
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
!          PVIDT0   - divergence at t.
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
!           Called by LACDYNAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)


!     Modifications.
!     --------------
!        Original : 99/10/04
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
REAL_B :: PVIDT5(KPROMA,KFLEV)
REAL_B :: PQT5(KPROMA,KFLEV)
REAL_B :: PRCORI(KPROMA)
REAL_B :: PSDIV0(KPROMA,0:KFLEV)
REAL_B :: PTOD0  (KPROMA,KFLEV)
REAL_B :: PGAGT0L(KPROMA,KFLEV)
REAL_B :: PGAGT0M(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: PSDIV5(KPROMA,0:KFLEV)
REAL_B :: PTOD5  (KPROMA,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PUT0(KPROMA,KFLEV)
REAL_B :: PVT0(KPROMA,KFLEV)
REAL_B :: PVIDT0(KPROMA,KFLEV)
REAL_B :: PQT0(KPROMA,KFLEV)
REAL_B :: PTT0L(KPROMA,KFLEV)
REAL_B :: PTT0M(KPROMA,KFLEV)
REAL_B :: PSPT0L(KPROMA)
REAL_B :: PSPT0M(KPROMA)
!     LOCAL:
REAL_B :: ZR0  (KPROMA,KFLEV)
REAL_B :: ZR5  (KPROMA,KFLEV)
REAL_B :: ZSP0L(KPROMA,0:KFLEV)
REAL_B :: ZSP0M(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LASSIEAD: CALLED WITH LTWOTL=.F.')
ENDIF

!     * Computation of Nu*D (SI term for continuity equation).

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PSDIV0(JROF,JLEV) = PSDIV0(JROF,JLEV)*PSIRPRN
  ENDDO
ENDDO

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
  DO JROF=KSTART,KPROF
    PSDIV5(JROF,0)=_ZERO_
  ENDDO
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSDIV5(JROF,JLEV) = &
       &  PSDIV5(JROF,JLEV-1)+PVIDT5(JROF,JLEV)*PSIDELP(JLEV)
      PTOD5(JROF,JLEV)&
       &=PRKAPPA*PSITR*(PSIALPH(JLEV)*PVIDT5(JROF,JLEV)&
       &+PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV5(JROF,JLEV-1))
      ZR5(JROF,JLEV)=(PRV-PRD)*PQT5(JROF,JLEV)
      ZR0(JROF,JLEV)=-PRD*PTOD5(JROF,JLEV)*PTOD0(JROF,JLEV)&
       &/(ZR5(JROF,JLEV)**2)
      PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR5(JROF,JLEV)
      PQT0(JROF,JLEV)=PQT0(JROF,JLEV)+(PRV-PRD)*ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     * Computation of Tau*D (SI term for temperature equation) 
!       and Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZSP0L(JROF,JLEV)=PGAGT0L(JROF,JLEV)
    PTT0L(JROF,JLEV) = &
     & PTT0L(JROF,JLEV)+PSIALPH(JLEV)*PRD*PGAGT0L(JROF,JLEV)
    PSPT0L(JROF)=PSPT0L(JROF)+PSIRPRG*PGAGT0L(JROF,JLEV)
    ZSP0M(JROF,JLEV)=PGAGT0M(JROF,JLEV)
    PTT0M(JROF,JLEV) = &
     & PTT0M(JROF,JLEV)+PSIALPH(JLEV)*PRD*PGAGT0M(JROF,JLEV)
    PSPT0M(JROF)=PSPT0M(JROF)+PSIRPRG*PGAGT0M(JROF,JLEV)
    PVIDT0(JROF,JLEV)=PVIDT0(JROF,JLEV) &
     & +PRKAPPA*PSITR*PSIALPH(JLEV)*PTOD0(JROF,JLEV)
    PSDIV0(JROF,JLEV-1)=PSDIV0(JROF,JLEV-1) &
     & +PRKAPPA*PSITR*PSIRDEL(JLEV)*PSILNPR(JLEV)*PTOD0(JROF,JLEV)
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZSP0L(JROF,0)=_ZERO_
  ZSP0M(JROF,0)=_ZERO_
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZSP0L(JROF,JLEV)=ZSP0L(JROF,JLEV)+ZSP0L(JROF,JLEV-1)
    ZSP0M(JROF,JLEV)=ZSP0M(JROF,JLEV)+ZSP0M(JROF,JLEV-1)
    PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV) &
     & +PRD*PSILNPR(JLEV)*ZSP0L(JROF,JLEV-1)
    PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV) &
     & +PRD*PSILNPR(JLEV)*ZSP0M(JROF,JLEV-1)
  ENDDO
ENDDO

!     * Computation of Sum (jlev=1 to l) (Delta pbar(jlev) Div(jlev)).

DO JLEV=KFLEV,1,-1
  DO JROF=KSTART,KPROF
    PSDIV0(JROF,JLEV-1)=PSDIV0(JROF,JLEV-1)+PSDIV0(JROF,JLEV)
    PVIDT0(JROF,JLEV)=PVIDT0(JROF,JLEV)+PSIDELP(JLEV)*PSDIV0(JROF,JLEV)
    PSDIV0(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

!     * Set-up to zero.

DO JROF=KSTART,KPROF
  PSDIV0(JROF,0) = _ZERO_
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LASSIEAD



