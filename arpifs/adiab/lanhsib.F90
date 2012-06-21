SUBROUTINE LANHSIB( &
 ! --- INPUT ------------------------------------------------------------------
 & KSTART,KPROF,&
 & PBT,PBDT,PXIDT,PESGP,&
 & PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0,PSDIV0,&
 & PNHXT0,PGMVNHXT9,& 
 ! --- OUTPUT -----------------------------------------------------------------
 & PUSI  ,PVSI  ,PTSI  ,PVWVSI, PSPDSI, PSPSI,&
 ! --- INPUT-TEST -------------------------------------------------------------
 & CDLOCK)  

!**** *LANHSIB*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 
!                Non hydrostatic scheme.

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme
!        for U,V (momentum) equation, T (temperature) equation,
!        ps or ln(ps) (continuity) equation, P-hat (rescaled pressure
!        departure) equation and d (rescaled "pseudo" vertical divergence)
!        equation.

!**   Interface.
!     ----------
!        *CALL* *LANHSIB(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          PBT      - PDTS2*BETADT (BETADT is in YOMDYN).
!          PBDT     - PBT if semi-implicit scheme with unreduced
!                        divergence, PBT*(c**2/GM**2) if semi-implicit
!                        scheme with reduced divergence.
!          PXIDT    - second order decentering factor
!          PESGP    - first  order decentering factor
!          PGAGT0L  - semi-implicit term at time t for U-wind equation.
!          PGAGT0M  - semi-implicit term at time t for V-wind equation.
!          PTOD0    - semi-implicit term at time t for temperature equation.
!          PSPDS0   - semi-implicit term at time t for "P-hat" equation.
!          PLPD0    - semi-implicit term at time t for "d-hat" equation.
!          PSDIV0   - semi-implicit term at time t for "ln(pi_s)" equation.
!          PNHXT0   - "Xterm" on layers at t.
!          PGMVNHXT9- "Xterm" on layers at t-dt (from GMV buffer).
!          P[X]SI   - Part of the t semi-implicit term evaluated
!                     at the final point 

!        OUTPUT:

!        INPUT-TEST:
!          CDLOCK   - contains the name of the current subroutine;
!                     is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        J. Vivoda (SHMI/LACE) 

!     Modifications.
!     --------------
!      Original : Feb 2005
!      N. Wedi and K. Yessad (Nov 2007): ND4SYS to improve NH model stability
!     ------------------------------------------------------------------

USE PARKIND1 ,ONLY : JPIM     ,JPRB
USE YOMHOOK  ,ONLY : LHOOK    ,DR_HOOK
USE YOMDYNA  ,ONLY : NVDVAR   ,ND4SYS
USE YOMDYN   ,ONLY : NCURRENT_ITER
USE YOMDIM   ,ONLY : NFLEVG   ,NPROMA  ,NPROMNH

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBDT(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXIDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDS0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLPD0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDIV0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVNHXT9(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDSI(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVWVSI(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSI(NPROMA) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LANHSIB',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LANHSIB') CALL ABOR1('LANHSIB: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!     SEMI-IMPLICIT LINEAR MODEL CORRECTED WITH TIME STEP AND
!     DECENTERING FACTORS
!     ------------------------------------------------------------------

! * multiplication by time step
DO JLEV = 1,NFLEVG
  DO JROF = KSTART,KPROF
    PUSI(JROF,JLEV)=PBT*PGAGT0L(JROF,JLEV)
    PVSI(JROF,JLEV)=PBT*PGAGT0M(JROF,JLEV)
    PTSI(JROF,JLEV)=PBDT(JROF)*PTOD0(JROF,JLEV)
    PSPDSI(JROF,JLEV)=PBDT(JROF)*PSPDS0(JROF,JLEV)
    PVWVSI(JROF,JLEV)=PBT*PLPD0(JROF,JLEV)
  ENDDO
ENDDO
DO JROF = KSTART,KPROF
  PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
ENDDO

! decentering factor
IF(PXIDT > 0.0_JPRB)THEN
  DO JROF = KSTART,KPROF
    PSPSI(JROF)=(1.0_JPRB+PXIDT)*PSPSI(JROF)
  ENDDO
ELSE
  DO JROF = KSTART,KPROF
    PSPSI(JROF)=PESGP*PSPSI(JROF)
  ENDDO
ENDIF

! * decentering correction
IF(PXIDT > 0.0_JPRB)THEN

  DO JLEV=1,NFLEVG
    DO JROF = KSTART,KPROF
      PUSI(JROF,JLEV)=(1.0_JPRB+PXIDT)*PUSI(JROF,JLEV)
      PVSI(JROF,JLEV)=(1.0_JPRB+PXIDT)*PVSI(JROF,JLEV)
      PTSI(JROF,JLEV)=(1.0_JPRB+PXIDT)*PTSI(JROF,JLEV)
      PSPDSI(JROF,JLEV)=(1.0_JPRB+PXIDT)*PSPDSI(JROF,JLEV)
      PVWVSI(JROF,JLEV)=(1.0_JPRB+PXIDT)*PVWVSI(JROF,JLEV)
    ENDDO
  ENDDO

ELSE

  DO JLEV=1,NFLEVG
    DO JROF = KSTART,KPROF
      PUSI(JROF,JLEV)=PESGP*PUSI(JROF,JLEV)
      PVSI(JROF,JLEV)=PESGP*PVSI(JROF,JLEV)
      PTSI(JROF,JLEV)=PESGP*PTSI(JROF,JLEV)
      PSPDSI(JROF,JLEV)=PESGP*PSPDSI(JROF,JLEV)
      PVWVSI(JROF,JLEV)=PESGP*PVWVSI(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

! * add x-term to the equation for 
IF( NVDVAR == 4 )THEN

  IF (ND4SYS==1 .OR. (ND4SYS==2 .AND. NCURRENT_ITER==0)) THEN
    DO JLEV=1,NFLEVG
      DO JROF = KSTART,KPROF
        PVWVSI(JROF,JLEV)=PVWVSI(JROF,JLEV)+PESGP*PNHXT0(JROF,JLEV)
      ENDDO
    ENDDO
  ELSEIF (ND4SYS==2 .AND. NCURRENT_ITER>0) THEN
    DO JLEV=1,NFLEVG
      DO JROF = KSTART,KPROF
        PVWVSI(JROF,JLEV)=PVWVSI(JROF,JLEV)+PESGP*PGMVNHXT9(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LANHSIB',1,ZHOOK_HANDLE)
END SUBROUTINE LANHSIB

