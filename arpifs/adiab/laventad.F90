SUBROUTINE LAVENTAD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,KSTEP,KTRSLTYPE,LDTWOTL,LD2TLFF1,LDSETTLS,LDELTRA &
                 &,PSGRTL,PSGRTM,PDTS2,PRCORI &
                 &,PVETAH,PRDELP,PEVEL &
                 &,PUT0,PVT0,PUT9,PVT9 &
                 &,PRDELP5,PEVEL5,PEDOTT9 &
                 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
                 &,PURL,PVRL,PWRL )

#ifdef DOC
!**** *LAVENTAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of wind components necessary 
!                to find the SL trajectory.

!     Purpose.
!     --------
!          This subroutine computes the wind components at t
!          at each grid-point of the colocation grid (Gauss
!          grid and poles at all levels). These quantities will
!          be used in routine LARMES to find the semi-Lagrangian
!          trajectory.

!**   Interface.
!     ----------
!        *CALL* *LAVENTAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KSTEP   - Number of the current time-step.
!          KTRSLTYPE - Storage mode for semi-Lag. trajectory (1 or 2)
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDSETTLS- .T./.F.: stable (spatio-temporal) / conventional (spatial)
!                    extrapolations for t+dt/2 quantities in the SL2TL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PDTS2   - 0.5*(time step) for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          PVETAH  - hybrid vertical coordinate eta on half layers.
! --------------  trajectory variables -----------------------
!          PRDELP5 - 1/(delta p) on full layers.
!          PEVEL5  - ETADOT dP/dETA at t.
! -----------------------------------------------------------
!          PURL9   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL9   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PURL    - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PVRL    - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PWRL    - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)

!        INPUT/OUTPUT:
!          PEDOTT9 - etadot at t-dt.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PWRL0   - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PRDELP  - 1/(delta p) on full layers.
!          PEVEL   - ETADOT dP/dETA at t.
! -----------------------------------------------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYNAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/10/04
!        Modified 2000-12 by A. Untch: vertical finite element scheme
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEN
INTEGER_M :: KFLEV
INTEGER_M :: KFLSA
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART
INTEGER_M :: KSTEP
INTEGER_M :: KTRSLTYPE

!     DUMMY LOGICAL SCALARS
LOGICAL LD2TLFF1
LOGICAL LDELTRA
LOGICAL LDSETTLS
LOGICAL LDTWOTL

!     DUMMY REAL SCALARS
REAL_B :: PDTS2


CHARACTER*1 CDCONF

!     INPUT:
REAL_B :: PSGRTL(KPROMA,KFLEV)
REAL_B :: PSGRTM(KPROMA,KFLEV)
REAL_B :: PRCORI(KPROMA)
REAL_B :: PVETAH(0:KFLEV)
REAL_B :: PRDELP5(KPROMA,KFLEV)
REAL_B :: PEVEL5(KPROMA,0:KFLEV)
REAL_B :: PURL9(KPROMA,KFLSA:KFLEN)
REAL_B :: PVRL9(KPROMA,KFLSA:KFLEN)
REAL_B :: PURL(KPROMA,KFLEV)
REAL_B :: PVRL(KPROMA,KFLEV)
REAL_B :: PWRL(KPROMA,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PEDOTT9(KPROMA,KFLEV)
REAL_B :: PRDELP(KPROMA,KFLEV)
REAL_B :: PEVEL(KPROMA,0:KFLEV)
REAL_B :: PUT0(KPROMA,KFLEV)
REAL_B :: PVT0(KPROMA,KFLEV)
REAL_B :: PUT9(KPROMA,KFLEV)
REAL_B :: PVT9(KPROMA,KFLEV)
REAL_B :: PURL0(KPROMA,KFLSA:KFLEN)
REAL_B :: PVRL0(KPROMA,KFLSA:KFLEN)
REAL_B :: PWRL0(KPROMA,KFLSA:KFLEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZWRL0


!     ------------------------------------------------------------------

!     * Computation of wind components necessary to find the SL trajectory.

IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LAVENTAD CALLED WITH LTWOTL=.F.')
ENDIF

IF (LD2TLFF1) THEN
  PUT0(KSTART:KPROF,1:KFLEV)=PUT0(KSTART:KPROF,1:KFLEV)&
   &+PURL9(KSTART:KPROF,1:KFLEV)
  PVT0(KSTART:KPROF,1:KFLEV)=PVT0(KSTART:KPROF,1:KFLEV)&
   &+PVRL9(KSTART:KPROF,1:KFLEV)
ENDIF

IF (LDELTRA) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PURL0(JROF,JLEV)=PURL0(JROF,JLEV)+PURL(JROF,JLEV)
      PVRL0(JROF,JLEV)=PVRL0(JROF,JLEV)+PVRL(JROF,JLEV)
      PWRL0(JROF,JLEV)=PWRL0(JROF,JLEV)+PWRL(JROF,JLEV)
      ZWRL0=PWRL0(JROF,JLEV)
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PURL0(JROF,JLEV)&
       &-PDTS2*PRCORI(JROF)*PVRL0(JROF,JLEV)
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PVRL0(JROF,JLEV)&
       &+PDTS2*PRCORI(JROF)*PVRL0(JROF,JLEV)
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)-PDTS2*PURL0(JROF,JLEV)
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)-PDTS2*PVRL0(JROF,JLEV)
      IF(LVERTFE) THEN
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)&
         &+(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)*ZWRL0
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
         &+(PVETAH(JLEV)-PVETAH(JLEV-1))*PEVEL5(JROF,JLEV)*ZWRL0
      ELSE
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PRDELP5(JROF,JLEV)*&
         &_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0
        PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+PRDELP5(JROF,JLEV)*&
         &_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)+&
         &_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         &(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*ZWRL0
      ENDIF
    ENDDO
  ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZWRL0=PEDOTT9(JROF,JLEV)
      PEDOTT9(JROF,JLEV)=_ZERO_
      IF (KSTEP <= 0) THEN
        PURL0(JROF,JLEV)=PURL0(JROF,JLEV)+PURL(JROF,JLEV)
        PVRL0(JROF,JLEV)=PVRL0(JROF,JLEV)+PVRL(JROF,JLEV)
        PWRL0(JROF,JLEV)=PWRL0(JROF,JLEV)+PWRL(JROF,JLEV)
        PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PURL0(JROF,JLEV)
        PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PVRL0(JROF,JLEV)
        ZWRL0=ZWRL0+PWRL0(JROF,JLEV)
      ELSE
        IF(LDSETTLS) THEN
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PURL(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PVRL(JROF,JLEV)
          ZWRL0=ZWRL0+PWRL(JROF,JLEV)
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+_TWO_*PURL0(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+_TWO_*PVRL0(JROF,JLEV)
          PUT9(JROF,JLEV)=PUT9(JROF,JLEV)-PURL0(JROF,JLEV)
          PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-PVRL0(JROF,JLEV)
          ZWRL0=ZWRL0+_TWO_*PWRL0(JROF,JLEV)
          PEDOTT9(JROF,JLEV)=PEDOTT9(JROF,JLEV)-PWRL0(JROF,JLEV)
        ELSE
          PURL0(JROF,JLEV)=PURL0(JROF,JLEV)+PURL(JROF,JLEV)
          PVRL0(JROF,JLEV)=PVRL0(JROF,JLEV)+PVRL(JROF,JLEV)
          PWRL0(JROF,JLEV)=PWRL0(JROF,JLEV)+PWRL(JROF,JLEV)
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+1.5_JPRB*PURL0(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+1.5_JPRB*PVRL0(JROF,JLEV)
          PUT9(JROF,JLEV)=PUT9(JROF,JLEV)-_HALF_*PURL0(JROF,JLEV)
          PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-_HALF_*PVRL0(JROF,JLEV)
          ZWRL0=ZWRL0+1.5_JPRB*PWRL0(JROF,JLEV)
          PEDOTT9(JROF,JLEV)=PEDOTT9(JROF,JLEV)-_HALF_*PWRL0(JROF,JLEV)
        ENDIF
      ENDIF
      IF(LVERTFE) THEN
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)&
         &+(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)*ZWRL0
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
         &+(PVETAH(JLEV)-PVETAH(JLEV-1))*PEVEL5(JROF,JLEV)*ZWRL0
      ELSE
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PRDELP5(JROF,JLEV)*&
         &_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0
        PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+PRDELP5(JROF,JLEV)*&
         &_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)+&
         &_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         &(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*ZWRL0
      ENDIF
    ENDDO
  ENDDO

ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAVENTAD



