SUBROUTINE LAVENTAD(KST,KPROF,LD2TLFF1,PDTS2,&
 & PRDELP,PEVEL,PATND,PGMV,PB1,PB2,PRDELP5,PEVEL5)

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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(YRDIM%NPROMA,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PATND(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YRDIM%NPROMA,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(YRDIM%NPROMA,NFLDSLB2)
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
IF (LHOOK) CALL DR_HOOK('LAVENTAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
LLPC_NESCT=LPC_NESCT
LLSETTLSV=LSETTLSV.AND.(.NOT.LELTRA)
LLPC_NESCV=LPC_NESCV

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
      PB1(JROF,MSLB1UR0+JLEV-NFLSA)=PB1(JROF,MSLB1UR0+JLEV-NFLSA) &
       & +PB2(JROF,MSLB2URL+JLEV-1)
      PB1(JROF,MSLB1VR0+JLEV-NFLSA)=PB1(JROF,MSLB1VR0+JLEV-NFLSA) &
       & +PB2(JROF,MSLB2VRL+JLEV-1)
      PB1(JROF,MSLB1WR0+JLEV-NFLSA)=PB1(JROF,MSLB1WR0+JLEV-NFLSA) &
       & +PB2(JROF,MSLB2WRL+JLEV-1)
      ZWRL0(JROF,JLEV)=PB1(JROF,MSLB1WR0+JLEV-NFLSA)
      PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)+PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)+PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      PATND(JROF,JLEV,YYTTND%M_TNDU)=PATND(JROF,JLEV,YYTTND%M_TNDU)+PDTS2*PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PATND(JROF,JLEV,YYTTND%M_TNDV)=PATND(JROF,JLEV,YYTTND%M_TNDV)+PDTS2*PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      PB1(JROF,MSLB1U9+JLEV-NFLSA)=PB1(JROF,MSLB1U9+JLEV-NFLSA) &
       & +0.5_JPRB*PB1(JROF,MSLB1UR0+JLEV-NFLSA)
      PB1(JROF,MSLB1V9+JLEV-NFLSA)=PB1(JROF,MSLB1V9+JLEV-NFLSA) &
       & +0.5_JPRB*PB1(JROF,MSLB1VR0+JLEV-NFLSA)
    ENDDO
  ENDDO

ELSEIF (LTWOTL.AND.(.NOT.LELTRA)) THEN

  ! -- horizontal displacement
  IF (NSTEP <= 0 .OR. LLPC_NESCT) THEN
    ! * non-extrapolating scheme X(t+dt) = X(t)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1UR0+JLEV-NFLSA)=PB1(JROF,MSLB1UR0+JLEV-NFLSA) &
         & +PB2(JROF,MSLB2URL+JLEV-1)
        PB1(JROF,MSLB1VR0+JLEV-NFLSA)=PB1(JROF,MSLB1VR0+JLEV-NFLSA) &
         & +PB2(JROF,MSLB2VRL+JLEV-1)
        PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU) &
         & +PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV) &
         & +PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ELSEIF(LLSETTLST) THEN
    ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU) &
         & +PB2(JROF,MSLB2URL+JLEV-1)
        PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV) &
         & +PB2(JROF,MSLB2VRL+JLEV-1)
        PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU) &
         & +2.0_JPRB*PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV) &
         & +2.0_JPRB*PB1(JROF,MSLB1VR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT9%MU)=PGMV(JROF,JLEV,YT9%MU) &
         & -PB1(JROF,MSLB1UR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT9%MV)=PGMV(JROF,JLEV,YT9%MV) &
         & -PB1(JROF,MSLB1VR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ENDIF

  ! -- vertical displacement
  ZWRL0(KST:KPROF,1:NFLEVG)=PGMV(KST:KPROF,1:NFLEVG,YT9%MEDOT)
  PGMV(KST:KPROF,1:NFLEVG,YT9%MEDOT)=0.0_JPRB
  IF (NSTEP <= 0 .OR. LLPC_NESCV) THEN
    ! * non-extrapolating scheme X(t+dt) = X(t)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1WR0+JLEV-NFLSA)=PB1(JROF,MSLB1WR0+JLEV-NFLSA) &
         & +PB2(JROF,MSLB2WRL+JLEV-1)
        ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV)+PB1(JROF,MSLB1WR0+JLEV-NFLSA)
      ENDDO
    ENDDO
  ELSEIF(LLSETTLSV) THEN
    ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV)+PB2(JROF,MSLB2WRL+JLEV-1)
        ZWRL0(JROF,JLEV)=ZWRL0(JROF,JLEV) &
         & +2.0_JPRB*PB1(JROF,MSLB1WR0+JLEV-NFLSA)
        PGMV(JROF,JLEV,YT9%MEDOT)=PGMV(JROF,JLEV,YT9%MEDOT) &
         & -PB1(JROF,MSLB1WR0+JLEV-NFLSA)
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
       & +(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*PRDELP5(JROF,JLEV)*ZWRL0(JROF,JLEV)
      PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
       & +(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*PEVEL5(JROF,JLEV)*ZWRL0(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  ! PEVEL5 and PEVEL are at half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PRDELP5(JROF,JLEV)*&
       & 0.5_JPRB*(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*ZWRL0(JROF,JLEV)
      PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+PRDELP5(JROF,JLEV)*&
       & 0.5_JPRB*(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*ZWRL0(JROF,JLEV)
      PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)+&
       & 0.5_JPRB*(YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))*&
       & (PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))*ZWRL0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENTAD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE LAVENTAD

