SUBROUTINE LAVENTTL(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,KSTEP,KTRSLTYPE,LDTWOTL,LD2TLFF1,LDSETTLS,LDELTRA &
                 &,PSGRTL,PSGRTM,PDTS2,PRCORI &
                 &,PVETAH,PRDELP,PEVEL &
                 &,PUT0,PVT0,PUT9,PVT9 &
                 &,PSGRT5L,PSGRT5M,PRDELP5,PEVEL5 &
                 &,PUT05,PVT05,PUT95,PVT95 &
                 &,PEDOTT9,PEDOTT95 &
                 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
                 &,PURL,PVRL,PWRL &
                 &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
                 &,PURL5,PVRL5,PWRL5)

#ifdef DOC
!**** *LAVENTTL* Semi-Lagrangian scheme.  (tangent-linear version)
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
!        *CALL* *LAVENTTL(..)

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
!          PRDELP  - 1/(delta p) on full layers.
!          PEVEL   - ETADOT dP/dETA at t.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
! --------------  trajectory variables -----------------------
!          PSGRT5L - zonal component of the pressure force
!          PSGRT5M - meridian component of the pressure force.
!          PRDELP5 - 1/(delta p) on full layers.
!          PEVEL5  - ETADOT dP/dETA at t.
!          PUT05   - U-component of the wind at t.
!          PVT05   - V-component of the wind at t.
!          PUT95   - U-component of the wind at t-dt.
!          PVT95   - V-component of the wind at t-dt.
! -----------------------------------------------------------

!        INPUT/OUTPUT:
!          PEDOTT9 - etadot at t-dt.
!          PEDOTT95- etadot at t-dt.  (trajectory)

!        OUTPUT:
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PWRL0   - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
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
! --------------  trajectory variables -----------------------
!          PURL05  - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL05  - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PWRL05  - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PURL95  - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL95  - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PURL5   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PVRL5   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PWRL5   - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
! -----------------------------------------------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYNTL.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/20
!        Modified 2000-11 by A. Untch: vertical finite element scheme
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
REAL_B :: PRDELP(KPROMA,KFLEV)
REAL_B :: PEVEL(KPROMA,0:KFLEV)
REAL_B :: PUT0(KPROMA,KFLEV)
REAL_B :: PVT0(KPROMA,KFLEV)
REAL_B :: PUT9(KPROMA,KFLEV)
REAL_B :: PVT9(KPROMA,KFLEV)
REAL_B :: PSGRT5L(KPROMA,KFLEV)
REAL_B :: PSGRT5M(KPROMA,KFLEV)
REAL_B :: PRDELP5(KPROMA,KFLEV)
REAL_B :: PEVEL5(KPROMA,0:KFLEV)
REAL_B :: PUT05(KPROMA,KFLEV)
REAL_B :: PVT05(KPROMA,KFLEV)
REAL_B :: PUT95(KPROMA,KFLEV)
REAL_B :: PVT95(KPROMA,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PEDOTT9(KPROMA,KFLEV)
REAL_B :: PEDOTT95(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: PURL0(KPROMA,KFLSA:KFLEN)
REAL_B :: PVRL0(KPROMA,KFLSA:KFLEN)
REAL_B :: PWRL0(KPROMA,KFLSA:KFLEN)
REAL_B :: PURL9(KPROMA,KFLSA:KFLEN)
REAL_B :: PVRL9(KPROMA,KFLSA:KFLEN)
REAL_B :: PURL(KPROMA,KFLEV)
REAL_B :: PVRL(KPROMA,KFLEV)
REAL_B :: PWRL(KPROMA,KFLEV)
REAL_B :: PURL05(KPROMA,KFLSA:KFLEN)
REAL_B :: PVRL05(KPROMA,KFLSA:KFLEN)
REAL_B :: PWRL05(KPROMA,KFLSA:KFLEN)
REAL_B :: PURL95(KPROMA,KFLSA:KFLEN)
REAL_B :: PVRL95(KPROMA,KFLSA:KFLEN)
REAL_B :: PURL5(KPROMA,KFLEV)
REAL_B :: PVRL5(KPROMA,KFLEV)
REAL_B :: PWRL5(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZWRL0, ZWRL05


!     ------------------------------------------------------------------

!     * Computation of wind components necessary to find the SL trajectory.

IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LAVENTTL CALLED WITH LTWOTL=.F.')
ENDIF

IF (KTRSLTYPE <= 1) THEN   !! Recomputing trajectory values !!

  IF (LDELTRA) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        IF(LVERTFE) THEN
          ZWRL05=PEVEL5(JROF,JLEV)&
           &*(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)
        ELSE
          ZWRL05=_HALF_*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
           &*(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)
        ENDIF
        PURL05(JROF,JLEV)=PUT05(JROF,JLEV)-PDTS2*&
         &(-PRCORI(JROF)*PVT05(JROF,JLEV)+PSGRT5L(JROF,JLEV))
        PVRL05(JROF,JLEV)=PVT05(JROF,JLEV)-PDTS2*&
         &(PRCORI(JROF)*PUT05(JROF,JLEV)+PSGRT5M(JROF,JLEV))
        PWRL05(JROF,JLEV)=ZWRL05
        PURL5(JROF,JLEV)=PURL05(JROF,JLEV)
        PVRL5(JROF,JLEV)=PVRL05(JROF,JLEV)
        PWRL5(JROF,JLEV)=PWRL05(JROF,JLEV)
      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        IF(LVERTFE) THEN
          ZWRL05=PEVEL5(JROF,JLEV)&
           &*(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)
        ELSE
          ZWRL05=_HALF_*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
           &*(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)
        ENDIF
        IF (KSTEP <= 0) THEN
          PURL05(JROF,JLEV)=PUT05(JROF,JLEV)
          PVRL05(JROF,JLEV)=PVT05(JROF,JLEV)
          PWRL05(JROF,JLEV)=ZWRL05
          PURL5(JROF,JLEV)=PURL05(JROF,JLEV)
          PVRL5(JROF,JLEV)=PVRL05(JROF,JLEV)
          PWRL5(JROF,JLEV)=PWRL05(JROF,JLEV)
        ELSE
          IF(LDSETTLS) THEN
            PURL05(JROF,JLEV)=_TWO_*PUT05(JROF,JLEV)-_ONE_*PUT95(JROF,JLEV)
            PVRL05(JROF,JLEV)=_TWO_*PVT05(JROF,JLEV)-_ONE_*PVT95(JROF,JLEV)
            PWRL05(JROF,JLEV)=_TWO_*ZWRL05-_ONE_*PEDOTT95(JROF,JLEV)
            PURL5(JROF,JLEV)=PUT05(JROF,JLEV)
            PVRL5(JROF,JLEV)=PVT05(JROF,JLEV)
            PWRL5(JROF,JLEV)=ZWRL05
          ELSE
            PURL05(JROF,JLEV)=&
             &1.5_JPRB*PUT05(JROF,JLEV)-_HALF_*PUT95(JROF,JLEV)
            PVRL05(JROF,JLEV)=&
             &1.5_JPRB*PVT05(JROF,JLEV)-_HALF_*PVT95(JROF,JLEV)
            PWRL05(JROF,JLEV)=&
             &1.5_JPRB*ZWRL05-_HALF_*PEDOTT95(JROF,JLEV)
            PURL5(JROF,JLEV)=PURL05(JROF,JLEV)
            PVRL5(JROF,JLEV)=PVRL05(JROF,JLEV)
            PWRL5(JROF,JLEV)=PWRL05(JROF,JLEV)
          ENDIF
        ENDIF
        PEDOTT95(JROF,JLEV)=ZWRL05
      ENDDO
    ENDDO

  ENDIF

  IF (LD2TLFF1) THEN
    PURL95(KSTART:KPROF,1:KFLEV)=PUT05(KSTART:KPROF,1:KFLEV)
    PVRL95(KSTART:KPROF,1:KFLEV)=PVT05(KSTART:KPROF,1:KFLEV)
  ENDIF

ENDIF

IF (LDELTRA) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      IF(LVERTFE) THEN
        ZWRL0=(PVETAH(JLEV)-PVETAH(JLEV-1))&
         &*( PEVEL (JROF,JLEV)*PRDELP5(JROF,JLEV)&
         &  +PEVEL5(JROF,JLEV)*PRDELP (JROF,JLEV) )
      ELSE
        ZWRL0=_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         &((PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))*PRDELP5(JROF,JLEV)+&
         &(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*PRDELP(JROF,JLEV))
      ENDIF
      PURL0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*&
       &(-PRCORI(JROF)*PVT0(JROF,JLEV)+PSGRTL(JROF,JLEV))
      PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)-PDTS2*&
       &(PRCORI(JROF)*PUT0(JROF,JLEV)+PSGRTM(JROF,JLEV))
      PWRL0(JROF,JLEV)=ZWRL0
      PURL(JROF,JLEV)=PURL0(JROF,JLEV)
      PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
      PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
    ENDDO
  ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      IF(LVERTFE) THEN
        ZWRL0=(PVETAH(JLEV)-PVETAH(JLEV-1))&
         &*( PEVEL (JROF,JLEV)*PRDELP5(JROF,JLEV)&
         &  +PEVEL5(JROF,JLEV)*PRDELP (JROF,JLEV) )
      ELSE
        ZWRL0=_HALF_*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         &((PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))*PRDELP5(JROF,JLEV)+&
         &(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*PRDELP(JROF,JLEV))
      ENDIF
      IF (KSTEP <= 0) THEN
        PURL0(JROF,JLEV)=PUT0(JROF,JLEV)
        PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)
        PWRL0(JROF,JLEV)=ZWRL0
        PURL(JROF,JLEV)=PURL0(JROF,JLEV)
        PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
        PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
      ELSE
        IF(LDSETTLS) THEN
          PURL0(JROF,JLEV)=_TWO_*PUT0(JROF,JLEV)-_ONE_*PUT9(JROF,JLEV)
          PVRL0(JROF,JLEV)=_TWO_*PVT0(JROF,JLEV)-_ONE_*PVT9(JROF,JLEV)
          PWRL0(JROF,JLEV)=_TWO_*ZWRL0-_ONE_*PEDOTT9(JROF,JLEV)
          PURL(JROF,JLEV)=PUT0(JROF,JLEV)
          PVRL(JROF,JLEV)=PVT0(JROF,JLEV)
          PWRL(JROF,JLEV)=ZWRL0
        ELSE
          PURL0(JROF,JLEV)=1.5_JPRB*PUT0(JROF,JLEV)-_HALF_*PUT9(JROF,JLEV)
          PVRL0(JROF,JLEV)=1.5_JPRB*PVT0(JROF,JLEV)-_HALF_*PVT9(JROF,JLEV)
          PWRL0(JROF,JLEV)=1.5_JPRB*ZWRL0-_HALF_*PEDOTT9(JROF,JLEV)
          PURL(JROF,JLEV)=PURL0(JROF,JLEV)
          PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
          PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
        ENDIF
      ENDIF
      PEDOTT9(JROF,JLEV)=ZWRL0
    ENDDO
  ENDDO

ENDIF

IF (LD2TLFF1) THEN
  PURL9(KSTART:KPROF,1:KFLEV)=PUT0(KSTART:KPROF,1:KFLEV)
  PVRL9(KSTART:KPROF,1:KFLEV)=PVT0(KSTART:KPROF,1:KFLEV)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAVENTTL
