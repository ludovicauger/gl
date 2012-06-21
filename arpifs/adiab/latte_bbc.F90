SUBROUTINE LATTE_BBC( &
 ! --- INPUT --------------------------------------------------
 & KPROMNH,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & PDTS2,PXI,KSTEP,PESGP,PESGM,&
 & PDBBC,PDPHI,PGWS,PGWST9,&
 ! --- INPUT/OUTPUT -------------------------------------------
 & PDBBCT9,PDPHIT9,PCDBBCT9,PCDPHIT9,&
 ! --- OUTPUT -------------------------------------------------
 & PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1,&
 ! --- INPUT-TEST ---------------------------------------------
 & CDLOCK)  

#ifdef DOC
!------------------------------------------------------------------------------
!**** *LATTE_BBC*   Semi-Lagrangian scheme for NH model.
!                   Computation of the t and t-dt useful quantities
!                   at grid-points.
!                   Additional variables required in the NH
!                   vertical divergence variable when LRDBBC=T.

!                   --- Caution !!! ---------------------------------------
!                   Case LGWADV=T not yet coded.
!                   -------------------------------------------------------

! Purpose
! -------

! Interface
! ---------
!   INPUT:
!     KPROMNH     - horizontal dimension of some NH working arrays.
!     KSTART      - first element of work.
!     KPROF       - depth of work.
!     KFLEV       - number of layers.
!     KFLSA       - lower number of layer for arrays with extra-layers.
!     KFLEN       - upper number of layer for arrays with extra-layers.
!     PDTS2       - 0.5*time step for the first time-integration step of
!                   a leap-frog scheme or all time-integration steps of
!                   a two-time level scheme; time step for the following
!                   time-integration steps of a leap-frog scheme.
!     PXI         - coeff. for "alternative averaging" in 2TL scheme.
!     KSTEP       - Number of the current time-step.
!     PESGP       - (1 + uncentering factor).
!     PESGM       - (1 - uncentering factor).
!     PDBBC       - (dgw_s/dt) at t.
!     PDPHI       - (p/mRT) at t.
!     PGWS        - (gw_s) at t (for predictor).
!     PGWST9      - (gw_s) at t (for corrector 2TL).

!   INPUT/OUTPUT:
!     PDBBCT9     - (dgw_s/dt) on layers at t-dt, or t (corrector PC).
!     PDPHIT9     - (p/mRT) at t-dt, or t (corrector PC).
!     PCDBBCT9    - ((dgw_s/dt)/pressure depth) extrapolated at t+dt/2.
!     PCDPHIT9    - (p/mRT) extrapolated at t+dt/2.

!   OUTPUT:
!     PDBBCL9     - ((dgw_s/dt)/pressure depth) to be interpolated at O.
!     PDPHIL9     - (p/mRT) to be interpolated at O.
!     PGWSL9      - (gw_S) to be interpolated at O(L).
!     PDBBCT1     - ((dgw_s/dt)/(pressure depth)_L) at F.
!     PDPHIT1     - (p/mRT)_L at F.

!   INPUT-TEST:
!     CDLOCK      - contains the name of the current subroutine;
!                   is used to check the number of dummy arguments.

! Externals
! ---------
!   none
!   Called by LACDYN.

! Method
! ------

! Reference
! ---------
!   Arpege documentation about semi-Lagrangian scheme.

! Author
! ------
!      Aug-2003 P. SMOLIKOVA, K. YESSAD

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
! End Modifications
!------------------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL ,LPC_NESC
USE YOMDYN   , ONLY : LSETTLS  ,NCURRENT_ITER
USE YOMDYNA  , ONLY : LGWADV
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHI(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWS(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWST9(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDBBCT9(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPHIT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDBBCT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDPHIT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSL9(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCT1(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIT1(KPROMNH) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     -------------------------------------------------------

REAL(KIND=JPRB) , ALLOCATABLE ::  ZDBBCT9(:,:)

INTEGER(KIND=JPIM) :: JLEV,JROF

LOGICAL :: LLCT,LLPR

!     -------------------------------------------------------
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGP=1+xidt
!       - other timesteps: ZXIGP=1+xidt
REAL(KIND=JPRB) :: ZXIGP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTE_BBC',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTE_BBC') CALL ABOR1('LATTE_BBC: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.   Preliminary initializations and allocations.

LLCT = LPC_FULL .AND. NCURRENT_ITER > 0  ! corrector step
LLPR = LPC_FULL .AND. NCURRENT_ITER == 0 ! predictor step

IF (KSTEP <= 0) THEN
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

! * Allocate aux.array for diagnostic BBC in NH:
IF(LTWOTL) THEN
  ALLOCATE( ZDBBCT9(KPROMNH,KFLEV) )
ENDIF

!     ------------------------------------------------------------------

!*       2.   Anhydrostatic variables equations: "d-hat".

IF (.NOT.LGWADV) THEN

!*       2.1  Diagnostic BBC in NH

  IF (LTWOTL) THEN

    ! * SL2TL:

    ! * Compute the intermediate quantity ZDBBCT9:
    IF (.NOT.LLCT.AND.(KSTEP <= 0)) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZDBBCT9(JROF,JLEV)=PDTS2*PDBBC(JROF)*PDPHI(JROF,JLEV)
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZDBBCT9(JROF,JLEV)=PDTS2*PDBBCT9(JROF)*PDPHIT9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    ! * Save extrapolated part for corrector if needed (PCDPHIT9 and PCDBBCT9).
    IF (LLPR.AND.(PXI > 0)) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PCDPHIT9(JROF,JLEV)= &
           & 1.5_JPRB * PDPHI(JROF,JLEV)-0.5_JPRB * PDPHIT9(JROF,JLEV)
          PCDBBCT9(JROF,JLEV)= &
           & 1.5_JPRB * (PDTS2*PDBBC(JROF)*PDPHI(JROF,JLEV)) &
           & -0.5_JPRB * ZDBBCT9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    ! * Calculation of PDPHIT1 and PDBBCT1:
    IF (.NOT.LLCT) THEN
      IF (LSETTLS.OR.(LPC_FULL.AND.LPC_NESC).OR.(KSTEP<=0)) THEN
        DO JROF=KSTART,KPROF
          PDPHIT1(JROF)=PESGP*PDPHI(JROF,KFLEV)
          PDBBCT1(JROF)=PESGP*(PDTS2*PDBBC(JROF)*PDPHI(JROF,KFLEV))
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PDPHIT1(JROF)=PESGP* &
           & (1.5_JPRB * PDPHI(JROF,KFLEV) &
           & -0.5_JPRB * PDPHIT9(JROF,KFLEV))
          PDBBCT1(JROF)=PESGP* &
           & (1.5_JPRB * (PDTS2*PDBBC(JROF)*PDPHI(JROF,KFLEV)) &
           & -0.5_JPRB * ZDBBCT9(JROF,KFLEV))
        ENDDO
      ENDIF
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        DO JROF=KSTART,KPROF
          PDPHIT1(JROF)=ZXIGP*PDPHI(JROF,KFLEV)-PXI*PCDPHIT9(JROF,KFLEV)
          PDBBCT1(JROF)=&
           & ZXIGP*(PDTS2*PDBBC(JROF)*PDPHI(JROF,KFLEV)) &
           & - PXI * PCDBBCT9(JROF,KFLEV)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PDPHIT1(JROF)=PESGP*PDPHI(JROF,KFLEV)
          PDBBCT1(JROF)=PESGP*(PDTS2*PDBBC(JROF)*PDPHI(JROF,KFLEV))
        ENDDO
      ENDIF
    ENDIF

    ! * Calculation of PDPHIL9 and PDBBCL9:
    IF (.NOT.LLCT.AND.(KSTEP <= 0)) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PDPHIL9(JROF,JLEV)=PESGM*PDPHI(JROF,JLEV)
          PDBBCL9(JROF,JLEV)=PESGM*ZDBBCT9(JROF,JLEV)
        ENDDO
      ENDDO
    ELSEIF (.NOT.LLCT.AND.(KSTEP > 0)) THEN
      ! nonlinear residual time t+dt/2
      IF (LSETTLS) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PDPHIL9(JROF,JLEV)=(1.0_JPRB+PESGM)*PDPHI(JROF,JLEV)&
             & -PDPHIT9(JROF,JLEV)
            PDBBCL9(JROF,JLEV)=(1.0_JPRB+PESGM)&
             & *(PDTS2*PDBBC(JROF)*PDPHI(JROF,JLEV))-ZDBBCT9(JROF,JLEV)
          ENDDO
        ENDDO
      ELSEIF ((.NOT.LSETTLS).AND.LPC_FULL.AND.LPC_NESC) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PDPHIL9(JROF,JLEV)=PESGM*PDPHI(JROF,JLEV)
            PDBBCL9(JROF,JLEV)=PESGM*(PDTS2*PDBBC(JROF)*PDPHI(JROF,JLEV))
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PDPHIL9(JROF,JLEV)=PESGM* &
             & (1.5_JPRB*PDPHI(JROF,JLEV)&
             & -0.5_JPRB*PDPHIT9(JROF,JLEV))
            PDBBCL9(JROF,JLEV)=PESGM* &
             & (1.5_JPRB*(PDTS2*PDBBC(JROF)*PDPHI(JROF,JLEV))&
             & -0.5_JPRB*ZDBBCT9(JROF,JLEV))
          ENDDO
        ENDDO
      ENDIF
    ELSE
      IF (PXI > 0) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PDPHIL9(JROF,JLEV)=ZXIGP*PDPHIT9(JROF,JLEV)-PXI*PCDPHIT9(JROF,JLEV)
            PDBBCL9(JROF,JLEV)=ZXIGP*ZDBBCT9(JROF,JLEV)-PXI*PCDBBCT9(JROF,JLEV)
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PDPHIL9(JROF,JLEV)=PESGM*PDPHIT9(JROF,JLEV)
            PDBBCL9(JROF,JLEV)=PESGM*ZDBBCT9(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    ! * Calculation of PGWSL9:
    IF (LLCT) THEN
      DO JROF=KSTART,KPROF
        PGWSL9(JROF)=PGWST9(JROF)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        PGWSL9(JROF)=PGWS(JROF)
      ENDDO
    ENDIF

    ! * Update t-dt arrays for next time step and corrector
    !   (PDBBCT9 and PDPHIT9).
    IF (.NOT.LLCT) THEN
      DO JROF=KSTART,KPROF
        PDBBCT9(JROF)=PDBBC(JROF)
      ENDDO
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PDPHIT9(JROF,JLEV)=PDPHI(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ELSE

    ! * SL3TL:
    ! * Remark: the case LLCT is not yet coded.

    ! * Calculation of PDPHIT1 and PDBBCT1:
    DO JROF=KSTART,KPROF
      PDPHIT1(JROF)=PESGP*PDPHI(JROF,KFLEV)
      PDBBCT1(JROF)=PESGP*(PDTS2*PDBBC(JROF)*PDPHI(JROF,KFLEV))
    ENDDO

    ! * Calculation of PDPHIL9 and PDBBCL9:
    IF (.NOT.LLCT) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PDPHIL9(JROF,JLEV)=PESGM*PDPHI(JROF,JLEV)
          PDBBCL9(JROF,JLEV)=PESGM*(PDTS2*PDBBC(JROF)*PDPHI(JROF,JLEV))
        ENDDO
      ENDDO
    ENDIF

    ! * Calculation of PGWSL9:
    IF (.NOT.LLCT) THEN
      DO JROF=KSTART,KPROF
        PGWSL9(JROF)=PGWS(JROF)
      ENDDO
    ENDIF

  ENDIF

  ! * Fill the jlev=kflev+1 and jlev=0 parts of PDPHIL9 and PDBBCL9 with zeros
  !   (as it is done for the other variables of "SLBUF1" in routine LAVABO).
  DO JROF=KSTART,KPROF
    PDPHIL9(JROF,0)=0.0_JPRB
    PDPHIL9(JROF,KFLEV+1)=0.0_JPRB
    PDBBCL9(JROF,0)=0.0_JPRB
    PDBBCL9(JROF,KFLEV+1)=0.0_JPRB
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       3.   Deallocate arrays.

! * Deallocate aux.array for diagnostic BBC in NH:
IF( ALLOCATED( ZDBBCT9 ) ) DEALLOCATE( ZDBBCT9 )

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTE_BBC',1,ZHOOK_HANDLE)
END SUBROUTINE LATTE_BBC

