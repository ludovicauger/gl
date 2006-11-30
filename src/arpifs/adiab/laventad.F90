SUBROUTINE LAVENTAD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & KSTEP,KTRSLTYPE,LDTWOTL,LD2TLFF1,LDSETTLS,LDELTRA,&
 & PSGRTL,PSGRTM,PDTS2,PRCORI,&
 & PVETAH,PRDELP,PEVEL,&
 & PUT0,PVT0,PUT9,PVT9,&
 & PUL9,PVL9,&
 & PRDELP5,PEVEL5,PEDOTT9,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PURL,PVRL,PWRL )  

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
!          PUL9    - contains the not lagged physics for U-wind eqn.
!          PVL9    - contains the not lagged physics for V-wind eqn.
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
INTEGER(KIND=JPIM)               :: KTRSLTYPE ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZWRL0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENTAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     * Computation of wind components necessary to find the SL trajectory.

IF (.NOT.LDTWOTL) THEN
  CALL ABOR1(' LAVENTAD CALLED WITH LTWOTL=.F.')
ENDIF

IF (LD2TLFF1) THEN
  PUT0(KSTART:KPROF,1:KFLEV)=PUT0(KSTART:KPROF,1:KFLEV)&
   & +PURL9(KSTART:KPROF,1:KFLEV)  
  PVT0(KSTART:KPROF,1:KFLEV)=PVT0(KSTART:KPROF,1:KFLEV)&
   & +PVRL9(KSTART:KPROF,1:KFLEV)  
ENDIF

IF (LDELTRA) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PURL0(JROF,JLEV)=PURL0(JROF,JLEV)+PURL(JROF,JLEV)
      PVRL0(JROF,JLEV)=PVRL0(JROF,JLEV)+PVRL(JROF,JLEV)
      PWRL0(JROF,JLEV)=PWRL0(JROF,JLEV)+PWRL(JROF,JLEV)
      ZWRL0=PWRL0(JROF,JLEV)
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PURL0(JROF,JLEV)&
       & -PDTS2*PRCORI(JROF)*PVRL0(JROF,JLEV)  
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PVRL0(JROF,JLEV)&
       & +PDTS2*PRCORI(JROF)*PVRL0(JROF,JLEV)  
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)-PDTS2*PURL0(JROF,JLEV)
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)-PDTS2*PVRL0(JROF,JLEV)
      PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+0.5_JPRB*PURL0(JROF,JLEV)
      PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+0.5_JPRB*PVRL0(JROF,JLEV)
      IF(LVERTFE) THEN
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)&
         & +(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)*ZWRL0  
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
         & +(PVETAH(JLEV)-PVETAH(JLEV-1))*PEVEL5(JROF,JLEV)*ZWRL0  
      ELSE
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PRDELP5(JROF,JLEV)*&
         & 0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0  
        PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+PRDELP5(JROF,JLEV)*&
         & 0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0  
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)+&
         & 0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*ZWRL0  
      ENDIF
    ENDDO
  ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZWRL0=PEDOTT9(JROF,JLEV)
      PEDOTT9(JROF,JLEV)=0.0_JPRB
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
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+2.0_JPRB*PURL0(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+2.0_JPRB*PVRL0(JROF,JLEV)
          PUT9(JROF,JLEV)=PUT9(JROF,JLEV)-PURL0(JROF,JLEV)
          PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-PVRL0(JROF,JLEV)
          ZWRL0=ZWRL0+2.0_JPRB*PWRL0(JROF,JLEV)
          PEDOTT9(JROF,JLEV)=PEDOTT9(JROF,JLEV)-PWRL0(JROF,JLEV)
        ELSE
          PURL0(JROF,JLEV)=PURL0(JROF,JLEV)+PURL(JROF,JLEV)
          PVRL0(JROF,JLEV)=PVRL0(JROF,JLEV)+PVRL(JROF,JLEV)
          PWRL0(JROF,JLEV)=PWRL0(JROF,JLEV)+PWRL(JROF,JLEV)
          PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+1.5_JPRB*PURL0(JROF,JLEV)
          PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+1.5_JPRB*PVRL0(JROF,JLEV)
          PUT9(JROF,JLEV)=PUT9(JROF,JLEV)-0.5_JPRB*PURL0(JROF,JLEV)
          PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-0.5_JPRB*PVRL0(JROF,JLEV)
          ZWRL0=ZWRL0+1.5_JPRB*PWRL0(JROF,JLEV)
          PEDOTT9(JROF,JLEV)=PEDOTT9(JROF,JLEV)-0.5_JPRB*PWRL0(JROF,JLEV)
        ENDIF
      ENDIF
      IF(LVERTFE) THEN
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)&
         & +(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP5(JROF,JLEV)*ZWRL0  
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
         & +(PVETAH(JLEV)-PVETAH(JLEV-1))*PEVEL5(JROF,JLEV)*ZWRL0  
      ELSE
        PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PRDELP5(JROF,JLEV)*&
         & 0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0  
        PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+PRDELP5(JROF,JLEV)*&
         & 0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*ZWRL0  
        PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)+&
         & 0.5_JPRB*(PVETAH(JLEV)-PVETAH(JLEV-1))*&
         & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*ZWRL0  
      ENDIF
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENTAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAVENTAD

