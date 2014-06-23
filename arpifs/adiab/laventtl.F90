SUBROUTINE LAVENTTL(KST,KPROF,LD2TLFF1,PDTS2, &
 & PRDELP,PEVEL,PATND,PGMV,PB1,PB2,PRDELP5,PEVEL5)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LTWOTL, LPC_NESCT, LPC_NESCV
USE YOMCT3   , ONLY : NSTEP
USE YOMCVER  , ONLY : LVERTFE
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYN   , ONLY : YRDYN
USE YOMVERT  , ONLY : YRVETA
USE YOMGMV   , ONLY : YRGMV
USE YOMSC2   , ONLY : NFLDSLB1, NFLDSLB2
USE PTRSLB1  , ONLY : MSLB1U9, MSLB1V9, MSLB1UR0, MSLB1VR0, MSLB1WR0, &
 & MSLB1UR9, MSLB1VR9
USE PTRSLB2  , ONLY : MSLB2URL, MSLB2VRL, MSLB2WRL
USE INTDYN_MOD,ONLY : YYTTND

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(YRDIM%NPROMA,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PATND(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YRDIM%NPROMA,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YRDIM%NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(YRDIM%NPROMA,0:YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
LOGICAL :: LLSETTLST, LLPC_NESCT, LLSETTLSV, LLPC_NESCV

REAL(KIND=JPRB) :: ZWRL0(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(YT0=>YRGMV%YT0, YT9=>YRGMV%YT9, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLSA=>YRDIMV%NFLSA, &
 & NPROMA=>YRDIM%NPROMA, &
 & LSETTLST=>YRDYN%LSETTLST, LSETTLSV=>YRDYN%LSETTLSV, LELTRA=>YRDYN%LELTRA)
IF (LHOOK) CALL DR_HOOK('LAVENTTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
LLPC_NESCT=LPC_NESCT
LLSETTLSV=LSETTLSV.AND.(.NOT.LELTRA)
LLPC_NESCV=LPC_NESCV

!     * INCREMENTS.

! * Compute ZWRL0 (increment of "etadot") at full levels.
IF(LVERTFE) THEN
  ! PEVEL5 and PEVEL are at full levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZWRL0(JROF,JLEV)=(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))&
       & *( PEVEL (JROF,JLEV)*PRDELP5(JROF,JLEV)&
       & +PEVEL5(JROF,JLEV)*PRDELP (JROF,JLEV) )
    ENDDO
  ENDDO
ELSE
  ! PEVEL5 and PEVEL are at half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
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
  IF (NSTEP <= 0 .OR. LLPC_NESCT) THEN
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
  IF (NSTEP <= 0 .OR. LLPC_NESCV) THEN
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

IF (LHOOK) CALL DR_HOOK('LAVENTTL',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE LAVENTTL
