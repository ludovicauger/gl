SUBROUTINE LAVENTTL(YDGEOMETRY,YDGMV,KST,KPROF,LD2TLFF1,PDTS2, &
 & PRDELP,PEVEL,PATND,KSETTLOFF,&
 & PWRL95,PGMV,PB1,PB2,PRDELP5,PEVEL5)

!**** *LAVENTTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of wind components necessary 
!                to find the SL trajectory.

!     Purpose.
!     --------
!          TL code of LAVENT; see comments in LAVENT.
!          The TL code does not match exactly the structure of routine LAVENT
!           because some direct code options have not been yet implemented
!           in the TL code.

!**   Interface.
!     ----------
!        *CALL* *LAVENTTL(..)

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
!          PRDELP  - 1/(delta prehyd) at full levels.
!          PEVEL   - "etadot (d prehyd/d eta)" at t.
!          PATND   - adiabatic Lagrangian tendencies.

!        INPUT/OUTPUT:
!          PGMV    - GMV variables at t-dt and t.
!          PB1     - "SLBUF1" buffer for interpolations.

!        OUTPUT:
!          PB2     - "SLBUF2" buffer.

!        TRAJECTORY INPUT:
!          PRDELP5 - trajectory version of PRDELP.
!          PEVEL5  - trajectory version of PEVEL.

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
!      C. Temperton (ECMWF)
!      Original : 99/07/20

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Jan 2004): unlagged physics for leltra=true.
!      K. Yessad Aug 2008: rationalisation of dummy argument interfaces
!        + loop optimisation and other cleanings.
!      K.Yessad (Aug 2009): remove NTRSLTYPE/=2 cases
!      K. Yessad Nov 2009: rm case (lsettlst,lpc_nesct)=(f,f) for sl2tl
!      K. Yessad (Nov 2011): use PATND for RHS of wind equation.
!      K. Yessad (July 2014): Rename some variables, move some variables.
!      M. Diamantakis & F. Vana (Feb 2014): code for LSETTLSVF=T
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LTWOTL
USE YOMDYNA  , ONLY : LSETTLST, LSETTLSV, LNESCT, LNESCV, LELTRA
USE YOMCT3   , ONLY : NSTEP
USE YOMCVER  , ONLY : LVERTFE
USE YOMDYN   , ONLY : YRDYN
USE YOMVERT  , ONLY : YRVETA
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE INTDYN_MOD,ONLY : YYTTND

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG)
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JLEV, JROF
LOGICAL :: LLSETTLST, LLNESCT, LLSETTLSV, LLNESCV

REAL(KIND=JPRB) :: ZMAGW05, ZMAGW95, ZWJUMP5, ZWAVMAG5
REAL(KIND=JPRB) :: ZWRL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWRL05(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENTTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & LSETFSTAT=>YRDYN%LSETFSTAT, LSETTLSVF=>YRDYN%LSETTLSVF, &
 & NFLEVSF=>YRDYN%NFLEVSF, REPSDYN=>YRDYN%REPSDYN, RSETTLF=>YRDYN%RSETTLF, &
 & NDIMGMV=>YDGMV%NDIMGMV, YT0=>YDGMV%YT0, YT9=>YDGMV%YT9, &
 & MSLB1U9=>YRPTRSLB1%MSLB1U9, MSLB1UR0=>YRPTRSLB1%MSLB1UR0, &
 & MSLB1UR9=>YRPTRSLB1%MSLB1UR9, MSLB1V9=>YRPTRSLB1%MSLB1V9, &
 & MSLB1VR0=>YRPTRSLB1%MSLB1VR0, MSLB1VR9=>YRPTRSLB1%MSLB1VR9, &
 & MSLB1WR0=>YRPTRSLB1%MSLB1WR0, NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB2URL=>YRPTRSLB2%MSLB2URL, MSLB2VRL=>YRPTRSLB2%MSLB2VRL, &
 & MSLB2WRL=>YRPTRSLB2%MSLB2WRL, NFLDSLB2=>YRPTRSLB2%NFLDSLB2)

!     ------------------------------------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
LLNESCT=LNESCT
LLSETTLSV=LSETTLSV.AND.(.NOT.LELTRA)
LLNESCV=LNESCV

!     * INCREMENTS.

! * Compute ZWRL0 (increment of "etadot") at full levels.
IF(LVERTFE) THEN
  ! PEVEL5 and PEVEL are at full levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZWRL05(JROF,JLEV)=PEVEL5(JROF,JLEV) &
       & *(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)
      ZWRL0(JROF,JLEV)=(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))&
       & *( PEVEL (JROF,JLEV)*PRDELP5(JROF,JLEV)&
       & +PEVEL5(JROF,JLEV)*PRDELP (JROF,JLEV) )
    ENDDO
  ENDDO
ELSE
  ! PEVEL5 and PEVEL are at half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZWRL05(JROF,JLEV)= 0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))&
       & *(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)
      ZWRL0(JROF,JLEV)=0.5_JPRB*(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*&
       & ((PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))*PRDELP5(JROF,JLEV)+&
       & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*PRDELP(JROF,JLEV))
    ENDDO
  ENDDO
ENDIF

IF (LTWOTL.AND.LELTRA) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PB1(JROF,MSLB1UR0+JLEV-NFLSA)= &
       & PGMV(JROF,JLEV,YT0%MU)+0.5_JPRB*PB1(JROF,MSLB1U9+JLEV-NFLSA) &
       & +PDTS2*PATND(JROF,JLEV,YYTTND%M_TNDU)
      PB1(JROF,MSLB1VR0+JLEV-NFLSA)= &
       & PGMV(JROF,JLEV,YT0%MV)+0.5_JPRB*PB1(JROF,MSLB1V9+JLEV-NFLSA) &
       & +PDTS2*PATND(JROF,JLEV,YYTTND%M_TNDV)
      PB1(JROF,MSLB1WR0+JLEV-NFLSA)=ZWRL0(JROF,JLEV)
      PB2(JROF,MSLB2URL+JLEV-1)=PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PB2(JROF,MSLB2VRL+JLEV-1)=PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      PB2(JROF,MSLB2WRL+JLEV-1)=PB1(JROF,MSLB1WR0+JLEV-NFLSA)
    ENDDO
  ENDDO

ELSEIF (LTWOTL.AND.(.NOT.LELTRA)) THEN

  ! -- horizontal displacement
  IF (NSTEP <= 0 .OR. LLNESCT) THEN
    ! * non-extrapolating scheme X(t+dt) = X(t)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1UR0+JLEV-NFLSA)=PGMV(JROF,JLEV,YT0%MU)
        PB1(JROF,MSLB1VR0+JLEV-NFLSA)=PGMV(JROF,JLEV,YT0%MV)
        PB2(JROF,MSLB2URL+JLEV-1)=PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PB2(JROF,MSLB2VRL+JLEV-1)=PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ELSEIF(LLSETTLST) THEN
    ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1UR0+JLEV-NFLSA)= &
         & 2.0_JPRB*PGMV(JROF,JLEV,YT0%MU)-PGMV(JROF,JLEV,YT9%MU)
        PB1(JROF,MSLB1VR0+JLEV-NFLSA)= &
         & 2.0_JPRB*PGMV(JROF,JLEV,YT0%MV)-PGMV(JROF,JLEV,YT9%MV)
        PB2(JROF,MSLB2URL+JLEV-1)=PGMV(JROF,JLEV,YT0%MU)
        PB2(JROF,MSLB2VRL+JLEV-1)=PGMV(JROF,JLEV,YT0%MV)
      ENDDO
    ENDDO
  ENDIF

  ! -- vertical displacement
  IF (NSTEP <= 0 .OR. LLNESCV) THEN
    ! * non-extrapolating scheme X(t+dt) = X(t)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1WR0+JLEV-NFLSA)=ZWRL0(JROF,JLEV)
        PB2(JROF,MSLB2WRL+JLEV-1)=PB1(JROF,MSLB1WR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ELSEIF(LLSETTLSV) THEN
    ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1WR0+JLEV-NFLSA)= &
         & 2.0_JPRB*ZWRL0(JROF,JLEV)-PGMV(JROF,JLEV,YT9%MEDOT)
        PB2(JROF,MSLB2WRL+JLEV-1)=ZWRL0(JROF,JLEV)
      ENDDO
    ENDDO
    IF (LSETTLSVF) THEN
      DO JLEV=1,NFLEVSF
        KSETTLOFF(JLEV)=0
        DO JROF=KST,KPROF
          ZMAGW05=ABS(ZWRL05(JROF,JLEV))
          ZMAGW95=ABS(PWRL95(JROF,JLEV))
          ZWAVMAG5=RSETTLF(JLEV)*(ZMAGW05+ZMAGW95)
          ZWJUMP5=ABS(PWRL95(JROF,JLEV)-ZWRL05(JROF,JLEV))
          IF (ZWJUMP5>ZWAVMAG5+REPSDYN) THEN
            IF (LSETFSTAT) KSETTLOFF(JLEV)=KSETTLOFF(JLEV)+1
            PB1(JROF,MSLB1WR0+JLEV-NFLSA)=ZWRL0(JROF,JLEV)
          ENDIF
        ENDDO
      ENDDO
    ENDIF
  ENDIF
  PGMV(KST:KPROF,1:NFLEVG,YT9%MEDOT)=ZWRL0(KST:KPROF,1:NFLEVG)

ELSE

  !! SL3TL not coded.
  CALL ABOR1(' LAVENTTL CALLED WITH LTWOTL=.F.')

ENDIF

IF (LD2TLFF1) THEN
  DO JLEV=1,NFLEVG
    PB1(KST:KPROF,MSLB1UR9+JLEV-NFLSA)=PGMV(KST:KPROF,JLEV,YT0%MU)
    PB1(KST:KPROF,MSLB1VR9+JLEV-NFLSA)=PGMV(KST:KPROF,JLEV,YT0%MV)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAVENTTL',1,ZHOOK_HANDLE)
END SUBROUTINE LAVENTTL
