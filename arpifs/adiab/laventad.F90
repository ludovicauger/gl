SUBROUTINE LAVENTAD(YDGEOMETRY,YDGMV,YDRIP,YDML_DYN,KST,KPROF,LD2TLFF1,PDTS2,&
 & PRDELP,PEVEL,PATND,KSETTLOFF,&
 & PWRL95,PGMV,PB1,PB2,PRDELP5,PEVEL5)

!**** *LAVENTAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of wind components necessary 
!                to find the SL trajectory.

!     Purpose.
!     --------
!          AD code of LAVENT; see comments in LAVENT.
!          The AD code does not match exactly the structure of routine LAVENT
!           because some direct code options have not been yet implemented
!           in the AD code.

!**   Interface.
!     ----------
!        *CALL* *LAVENTAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST     - first element of work.
!          KPROF   - depth of work.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          PDTS2   - 0.5*(time step) for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.

!        INPUT/OUTPUT:
!          PRDELP  - 1/(delta prehyd) at full levels.
!          PEVEL   - "etadot (d prehyd/d eta)" at t.
!          PATND   - adiabatic Lagrangian tendencies.
!          PGMV    - GMV variables at t-dt and t.
!          PB1     - "SLBUF1" buffer for interpolations.

!        INPUT:
!          PB2     - "SLBUF2" buffer.

!        TRAJECTORY INPUT:
!          PRDELP5 - trajectory version of PRDELP.
!          PEVEL5  - trajectory version of PEVEL.
!          PWRL95  - trajectory vertical velocity from t-dt

!        OUTPUT:
!          KSETTLOFF -  diagnostics quantity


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
!      C. Temperton (ECMWF)
!      Original : 99/10/04

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Jan 2004): unlagged physics for leltra=true.
!      K. Yessad Aug 2008: rationalisation of dummy argument interfaces
!        + loop optimisation and other cleanings.
!      K. Yessad Nov 2009: rm case (lsettlst,lpc_nesct)=(f,f) for sl2tl
!      K. Yessad (Nov 2011): use PATND for RHS of wind equation.
!      K. Yessad (July 2014): Rename some variables, move some variables.
!      M. Diamantakis & F. Vana (Feb 2014): code for LSETTLSVF=T
!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LTWOTL
USE YOMDYNA            , ONLY : LSETTLST, LSETTLSV, LNESCT, LNESCV, LELTRA
USE YOMCT3             , ONLY : NSTEP
USE YOMCVER            , ONLY : LVERTFE
USE YOMRIP             , ONLY : TRIP
USE INTDYN_MOD         , ONLY : YYTTND

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
TYPE(TRIP)        ,INTENT(IN)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG)
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB2%NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JLEV, JROF
LOGICAL :: LLSETTLST, LLNESCT, LLSETTLSV, LLNESCV

LOGICAL         :: LLMASK(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWRL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWRL05(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZMAGW05, ZMAGW95, ZWJUMP5, ZWAVMAG5

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENTAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, &
  & YDVFE=>YDGEOMETRY%YRVFE, YDDYN=>YDML_DYN%YRDYN,YDPTRSLB1=>YDML_DYN%YRPTRSLB1,YDPTRSLB2=>YDML_DYN%YRPTRSLB2)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & LSETFSTAT=>YDDYN%LSETFSTAT, LSETTLSVF=>YDDYN%LSETTLSVF, &
 & NFLEVSF=>YDDYN%NFLEVSF, REPSDYN=>YDDYN%REPSDYN, RSETTLF=>YDDYN%RSETTLF, &
 & NFOST=>YDRIP%NFOST, &
 & NDIMGMV=>YDGMV%NDIMGMV, YT0=>YDGMV%YT0, YT9=>YDGMV%YT9, &
 & MSLB1U9=>YDPTRSLB1%MSLB1U9, MSLB1UR0=>YDPTRSLB1%MSLB1UR0, &
 & MSLB1UR9=>YDPTRSLB1%MSLB1UR9, MSLB1V9=>YDPTRSLB1%MSLB1V9, &
 & MSLB1VR0=>YDPTRSLB1%MSLB1VR0, MSLB1VR9=>YDPTRSLB1%MSLB1VR9, &
 & MSLB1WR0=>YDPTRSLB1%MSLB1WR0, NFLDSLB1=>YDPTRSLB1%NFLDSLB1, &
 & MSLB2URL=>YDPTRSLB2%MSLB2URL, MSLB2VRL=>YDPTRSLB2%MSLB2VRL, &
 & MSLB2WRL=>YDPTRSLB2%MSLB2WRL, NFLDSLB2=>YDPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
LLNESCT=LNESCT
LLSETTLSV=LSETTLSV.AND.(.NOT.LELTRA)
LLNESCV=LNESCV

IF(LVERTFE) THEN
  ! PEVEL5 and PEVEL are at full levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZWRL05(JROF,JLEV)=PEVEL5(JROF,JLEV)&
       & *(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  ! PEVEL5 and PEVEL are at half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZWRL05(JROF,JLEV)= 0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
       & *(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * AD code of increments calculation.

IF (LD2TLFF1) THEN
  DO JLEV=1,NFLEVG
    PGMV(KST:KPROF,JLEV,YT0%MU)=PGMV(KST:KPROF,JLEV,YT0%MU)&
     & +PB1(KST:KPROF,MSLB1UR9+JLEV-NFLSA)  
    PGMV(KST:KPROF,JLEV,YT0%MV)=PGMV(KST:KPROF,JLEV,YT0%MV)&
     & +PB1(KST:KPROF,MSLB1VR9+JLEV-NFLSA)  
  ENDDO
ENDIF

IF (LTWOTL.AND.LELTRA) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PB1(JROF,MSLB1UR0+JLEV-NFLSA)=PB1(JROF,MSLB1UR0+JLEV-NFLSA)&
       & +PB2(JROF,MSLB2URL+JLEV-1)
      PB1(JROF,MSLB1VR0+JLEV-NFLSA)=PB1(JROF,MSLB1VR0+JLEV-NFLSA)&
       & +PB2(JROF,MSLB2VRL+JLEV-1)
      PB1(JROF,MSLB1WR0+JLEV-NFLSA)=PB1(JROF,MSLB1WR0+JLEV-NFLSA)&
       & +PB2(JROF,MSLB2WRL+JLEV-1)
      ZWRL0(JROF,JLEV)=PB1(JROF,MSLB1WR0+JLEV-NFLSA)
      PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)+PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)+PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      PATND(JROF,JLEV,YYTTND%M_TNDU)=PATND(JROF,JLEV,YYTTND%M_TNDU)+PDTS2*PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PATND(JROF,JLEV,YYTTND%M_TNDV)=PATND(JROF,JLEV,YYTTND%M_TNDV)+PDTS2*PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      PB1(JROF,MSLB1U9+JLEV-NFLSA)=PB1(JROF,MSLB1U9+JLEV-NFLSA)&
       & +0.5_JPRB*PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PB1(JROF,MSLB1V9+JLEV-NFLSA)=PB1(JROF,MSLB1V9+JLEV-NFLSA)&
       & +0.5_JPRB*PB1(JROF,MSLB1VR0+JLEV-NFLSA)
    ENDDO
  ENDDO

ELSEIF (LTWOTL.AND.(.NOT.LELTRA)) THEN

  ! -- horizontal displacement
  IF (NSTEP <= NFOST .OR. LLNESCT) THEN
    ! * non-extrapolating scheme X(t+dt) = X(t)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1UR0+JLEV-NFLSA)=PB1(JROF,MSLB1UR0+JLEV-NFLSA)&
         & +PB2(JROF,MSLB2URL+JLEV-1)
        PB1(JROF,MSLB1VR0+JLEV-NFLSA)=PB1(JROF,MSLB1VR0+JLEV-NFLSA)&
         & +PB2(JROF,MSLB2VRL+JLEV-1)
        PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)&
         & +PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)&
         & +PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ELSEIF(LLSETTLST) THEN
    ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)&
         & +PB2(JROF,MSLB2URL+JLEV-1)
        PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)&
         & +PB2(JROF,MSLB2VRL+JLEV-1)
        PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)&
         & +2.0_JPRB*PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)&
         & +2.0_JPRB*PB1(JROF,MSLB1VR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT9%MU)=PGMV(JROF,JLEV,YT9%MU)&
         & -PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT9%MV)=PGMV(JROF,JLEV,YT9%MV)&
         & -PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ENDIF

  ! -- vertical displacement
  ZWRL0(KST:KPROF,1:NFLEVG)=PGMV(KST:KPROF,1:NFLEVG,YT9%MEDOT)
  PGMV(KST:KPROF,1:NFLEVG,YT9%MEDOT)=0.0_JPRB
  IF (NSTEP <= NFOST .OR. LLNESCV) THEN
    ! * non-extrapolating scheme X(t+dt) = X(t)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1WR0+JLEV-NFLSA)=PB1(JROF,MSLB1WR0+JLEV-NFLSA)&
         & +PB2(JROF,MSLB2WRL+JLEV-1)
        ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV)+PB1(JROF,MSLB1WR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ELSEIF(LLSETTLSV) THEN
    ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
    ! NOTE: In order to increase accuracy, the following LLMASK trick
    !       is done in adjoint to do the relevant computation only once
    !       (i.e. without extra incrementation in the case of LSETTLSVF)
    LLMASK(KST:KPROF,1:NFLEVG)=.TRUE.
    IF (LSETTLSVF) THEN
    ! * If filter is on then do not extrapolate etadot at upper levels
      DO JLEV=1,NFLEVSF
        KSETTLOFF(JLEV)=0
        DO JROF=KST,KPROF
          ZMAGW05=ABS(ZWRL05(JROF,JLEV))
          ZMAGW95=ABS(PWRL95(JROF,JLEV))
          ZWAVMAG5=RSETTLF(JLEV)*(ZMAGW05+ZMAGW95)
          ZWJUMP5=ABS(PWRL95(JROF,JLEV)-ZWRL05(JROF,JLEV))
          IF (ZWJUMP5>ZWAVMAG5+REPSDYN) THEN
            IF (LSETFSTAT) KSETTLOFF(JLEV)=KSETTLOFF(JLEV)+1
            LLMASK(JROF,JLEV)=.FALSE.
          ENDIF
        ENDDO
      ENDDO
    ENDIF
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV)+PB2(JROF,MSLB2WRL+JLEV-1)
        IF (LLMASK(JROF,JLEV)) THEN
          ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV)&
           & +2.0_JPRB*PB1(JROF,MSLB1WR0+JLEV-NFLSA)
          PGMV(JROF,JLEV,YT9%MEDOT)=PGMV(JROF,JLEV,YT9%MEDOT)&
           & -PB1(JROF,MSLB1WR0+JLEV-NFLSA)
        ELSE
          ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV)&
           & +PB1(JROF,MSLB1WR0+JLEV-NFLSA)
        ENDIF
      ENDDO
    ENDDO
  ENDIF

ELSE

  !! SL3TL not coded.
  CALL ABOR1(' LAVENTAD CALLED WITH LTWOTL=.F.')

ENDIF

! * AD code of calculation of ZWRL0 at full levels.

IF(LVERTFE) THEN
  ! PEVEL5 and PEVEL are at full levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)&
       & +(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)*ZWRL0(JROF,JLEV)
      PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
       & +(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*PEVEL5(JROF,JLEV)*ZWRL0(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  ! PEVEL5 and PEVEL are at half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PRDELP5(JROF,JLEV)*&
       & 0.5_JPRB*(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*ZWRL0(JROF,JLEV)
      PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+PRDELP5(JROF,JLEV)*&
       & 0.5_JPRB*(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*ZWRL0(JROF,JLEV)
      PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)+&
       & 0.5_JPRB*(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))*&
       & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*ZWRL0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAVENTAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAVENTAD

