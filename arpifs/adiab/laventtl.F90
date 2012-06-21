SUBROUTINE LAVENTTL(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & KSTEP,KTRSLTYPE,LDTWOTL,LD2TLFF1,LDSETTLS,LDELTRA,&
 & PSGRTL,PSGRTM,PDTS2,PRCORI,&
 & PVETAH,PRDELP,PEVEL,&
 & PUT0,PVT0,PUT9,PVT9,&
 & PUL9,PVL9,&
 & PSGRT5L,PSGRT5M,PRDELP5,PEVEL5,&
 & PUT05,PVT05,PUT95,PVT95,&
 & PEDOTT9,PEDOTT95,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PURL,PVRL,PWRL,&
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,&
 & PURL5,PVRL5,PWRL5)  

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
!          PUL9    - contains the not lagged physics for U-wind eqn.
!          PVL9    - contains the not lagged physics for V-wind eqn.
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Jan 2004): unlagged physics for leltra=true.
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVER  , ONLY : LVERTFE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRSLTYPE 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT05(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT05(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRL5(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZWRL0, ZWRL05
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENTTL',0,ZHOOK_HANDLE)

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
           & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)  
        ELSE
          ZWRL05=0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
           & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)  
        ENDIF
        ! * currently missing the unlagged physics (term 0.5*PUL95)
        PURL05(JROF,JLEV)=PUT05(JROF,JLEV)-PDTS2*&
         & (-PRCORI(JROF)*PVT05(JROF,JLEV)+PSGRT5L(JROF,JLEV))  
        ! * currently missing the unlagged physics (term 0.5*PVL95)
        PVRL05(JROF,JLEV)=PVT05(JROF,JLEV)-PDTS2*&
         & (PRCORI(JROF)*PUT05(JROF,JLEV)+PSGRT5M(JROF,JLEV))  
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
           & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)  
        ELSE
          ZWRL05=0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
           & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)  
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
            PURL05(JROF,JLEV)=2.0_JPRB*PUT05(JROF,JLEV)-1.0_JPRB*PUT95(JROF,JLEV)
            PVRL05(JROF,JLEV)=2.0_JPRB*PVT05(JROF,JLEV)-1.0_JPRB*PVT95(JROF,JLEV)
            PWRL05(JROF,JLEV)=2.0_JPRB*ZWRL05-1.0_JPRB*PEDOTT95(JROF,JLEV)
            PURL5(JROF,JLEV)=PUT05(JROF,JLEV)
            PVRL5(JROF,JLEV)=PVT05(JROF,JLEV)
            PWRL5(JROF,JLEV)=ZWRL05
          ELSE
            PURL05(JROF,JLEV)=&
             & 1.5_JPRB*PUT05(JROF,JLEV)-0.5_JPRB*PUT95(JROF,JLEV)  
            PVRL05(JROF,JLEV)=&
             & 1.5_JPRB*PVT05(JROF,JLEV)-0.5_JPRB*PVT95(JROF,JLEV)  
            PWRL05(JROF,JLEV)=&
             & 1.5_JPRB*ZWRL05-0.5_JPRB*PEDOTT95(JROF,JLEV)  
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
         & *( PEVEL (JROF,JLEV)*PRDELP5(JROF,JLEV)&
         & +PEVEL5(JROF,JLEV)*PRDELP (JROF,JLEV) )  
      ELSE
        ZWRL0=0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         & ((PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))*PRDELP5(JROF,JLEV)+&
         & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*PRDELP(JROF,JLEV))  
      ENDIF
      PURL0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*&
       & (-PRCORI(JROF)*PVT0(JROF,JLEV)+PSGRTL(JROF,JLEV)) &
       & + 0.5_JPRB*PUL9(JROF,JLEV)
      PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)-PDTS2*&
       & (PRCORI(JROF)*PUT0(JROF,JLEV)+PSGRTM(JROF,JLEV)) &
       & + 0.5_JPRB*PVL9(JROF,JLEV)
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
         & *( PEVEL (JROF,JLEV)*PRDELP5(JROF,JLEV)&
         & +PEVEL5(JROF,JLEV)*PRDELP (JROF,JLEV) )  
      ELSE
        ZWRL0=0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         & ((PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))*PRDELP5(JROF,JLEV)+&
         & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*PRDELP(JROF,JLEV))  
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
          PURL0(JROF,JLEV)=2.0_JPRB*PUT0(JROF,JLEV)-1.0_JPRB*PUT9(JROF,JLEV)
          PVRL0(JROF,JLEV)=2.0_JPRB*PVT0(JROF,JLEV)-1.0_JPRB*PVT9(JROF,JLEV)
          PWRL0(JROF,JLEV)=2.0_JPRB*ZWRL0-1.0_JPRB*PEDOTT9(JROF,JLEV)
          PURL(JROF,JLEV)=PUT0(JROF,JLEV)
          PVRL(JROF,JLEV)=PVT0(JROF,JLEV)
          PWRL(JROF,JLEV)=ZWRL0
        ELSE
          PURL0(JROF,JLEV)=1.5_JPRB*PUT0(JROF,JLEV)-0.5_JPRB*PUT9(JROF,JLEV)
          PVRL0(JROF,JLEV)=1.5_JPRB*PVT0(JROF,JLEV)-0.5_JPRB*PVT9(JROF,JLEV)
          PWRL0(JROF,JLEV)=1.5_JPRB*ZWRL0-0.5_JPRB*PEDOTT9(JROF,JLEV)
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

IF (LHOOK) CALL DR_HOOK('LAVENTTL',1,ZHOOK_HANDLE)
END SUBROUTINE LAVENTTL
